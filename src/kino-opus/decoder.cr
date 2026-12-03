module Kino::Opus
  # Pure-Crystal RFC 6716 / RFC 7845 streaming Ogg Opus decoder operating on any `IO`.
  # Supports CELT-only, SILK-only (NB/MB/WB), and Hybrid (SWB/FB) Opus frames,
  # gapless `pre_skip` and EOS `granule_position` trimming, output gain scaling,
  # and RFC 7845 80 ms pre-roll seeking on seekable `IO`s.
  class Decoder
    PRE_ROLL_SAMPLES = 3_840_i64 # 80 ms at 48 kHz (RFC 7845 Section 4.6)

    getter sample_rate : Int32 = SAMPLE_RATE
    getter channels : Int32 = 0
    getter head : OpusHead
    getter tags : OpusTags
    getter total_frames : Int64? = nil
    getter current_frame : Int64 = 0_i64

    @io : IO
    @ogg : Kino::Ogg::Reader
    @serial : UInt32
    @audio_start_offset : Int64? = nil
    @celt : CeltDecoder
    @silk : SilkDecoder
    @gain : Float64
    @prev_mode : Mode? = nil
    @prev_redundancy : Bool = false

    @pcm_buf : Slice(Float32)
    @pcm_frames : Int32 = 0
    @pcm_cursor : Int32 = 0
    @pre_skip_remaining : Int64 = 0_i64
    @raw_decoded_samples : Int64 = 0_i64
    @eof : Bool = false

    def initialize(@io : IO)
      @ogg = Kino::Ogg::Reader.new(@io)

      head_pkt = @ogg.read_packet || raise Error.new("Unexpected EOF before OpusHead packet")
      @serial = head_pkt.serial_number
      @head = OpusHead.parse(head_pkt.data)
      raise Error.new("Only channel mapping family 0 (mono/stereo) is supported") unless @head.channel_mapping_family == 0_u8

      tags_pkt = read_stream_packet || raise Error.new("Unexpected EOF before OpusTags packet")
      @tags = OpusTags.parse(tags_pkt.data)

      @channels = @head.channels
      @gain = @head.output_gain_linear
      @pre_skip_remaining = @head.pre_skip.to_i64
      @celt = CeltDecoder.new(@channels)
      @silk = SilkDecoder.new(@channels)
      @pcm_buf = Slice(Float32).new(5760 * @channels, 0.0_f32)

      # Record seekable start offset and total frames if IO supports seeking
      begin
        @audio_start_offset = @io.pos.to_i64
        if last_gp = @ogg.last_granule_position(@serial)
          total = last_gp - @head.pre_skip.to_i64
          @total_frames = total > 0_i64 ? total : 0_i64
        end
      rescue IO::Error
        @audio_start_offset = nil
        @total_frames = nil
      end
    end

    # Decodes up to `buffer.size // channels` interleaved Float32 PCM frames into *buffer*.
    # Returns the number of frames written (`0` at EOF).
    def read(buffer : Slice(Float32)) : Int32
      raise ArgumentError.new("Output buffer size must be a multiple of channels (#{@channels})") unless buffer.size % @channels == 0
      requested = buffer.size // @channels
      written = 0

      while written < requested
        if @pcm_cursor >= @pcm_frames
          break unless decode_next_packet!
        end

        avail = @pcm_frames - @pcm_cursor
        to_copy = Math.min(avail, requested - written)
        if to_copy > 0
          src_off = @pcm_cursor * @channels
          dst_off = written * @channels
          buffer[dst_off, to_copy * @channels].copy_from(@pcm_buf[src_off, to_copy * @channels])
          @pcm_cursor += to_copy
          written += to_copy
          @current_frame += to_copy
        end
      end

      written
    end

    # Seeks to zero-based PCM frame *frame* (48 kHz) with RFC 7845 80 ms pre-roll.
    def seek(frame : Int64) : Nil
      raise ArgumentError.new("Opus seek frame must be non-negative") if frame < 0
      audio_start = @audio_start_offset || raise Error.new("Cannot seek non-seekable Opus stream")

      target = if tf = @total_frames
                 Math.min(frame, tf)
               else
                 frame
               end

      # Reset codec state
      @celt.reset
      @silk.reset
      @prev_mode = nil
      @prev_redundancy = false
      @pcm_frames = 0
      @pcm_cursor = 0
      @eof = false

      target_gp = target + @head.pre_skip.to_i64
      preroll_gp = Math.max(0_i64, target_gp - PRE_ROLL_SAMPLES)

      # Seek Ogg reader to a page at or before preroll_gp; if near start, restart at audio_start.
      if preroll_gp <= @head.pre_skip.to_i64 || !@ogg.seek_to_granule(preroll_gp, @serial)
        @io.seek(audio_start)
        @ogg = Kino::Ogg::Reader.new(@io, serial_number: @serial)
        @pre_skip_remaining = @head.pre_skip.to_i64
        @raw_decoded_samples = 0_i64
        @current_frame = 0_i64
        discard_frames(target)
        return
      end

      # After seek_to_granule(preroll_gp), the reader is positioned at the page whose
      # granule_position >= preroll_gp. Read pages/packets until we know our exact granule
      # position, warming up codec state through pre-roll, then align exactly to target_gp.
      @pre_skip_remaining = 0_i64
      @raw_decoded_samples = 0_i64

      # Decode packets from the seek landing page until we hit a packet with a valid granule_position
      # or pass target_gp. If the landing page is header/BOS, skip header packets.
      buffered_packets = [] of {Slice(Float32), Int32, Int64, Bool}
      loop do
        pkt = read_stream_packet
        unless pkt
          @eof = true
          @current_frame = target
          return
        end
        next if header_packet?(pkt.data)

        pcm, nframes = decode_opus_packet(pkt.data)
        gp = pkt.granule_position
        buffered_packets << {pcm.dup, nframes, gp, pkt.eos?}

        if gp >= 0
          # Total samples in this page batch
          batch_total = 0_i64
          buffered_packets.each { |entry| batch_total += entry[1] }
          page_start_gp = gp - batch_total

          if page_start_gp <= target_gp && gp > target_gp
            # Target lies inside this batch!
            cur_gp = page_start_gp
            buffered_packets.each do |samples, count, p_gp, is_eos|
              eff_count = count
              if is_eos && p_gp >= 0 && cur_gp + eff_count > p_gp
                eff_count = Math.max(0_i64, p_gp - cur_gp).to_i32
              end
              if cur_gp + eff_count > target_gp
                skip = (target_gp - cur_gp).to_i32
                rem = eff_count - skip
                if rem > 0
                  @pcm_buf[0, rem * @channels].copy_from(samples[skip * @channels, rem * @channels])
                  @pcm_frames = rem
                  @pcm_cursor = 0
                end
                @raw_decoded_samples = cur_gp + eff_count
                @current_frame = target
                @eof = is_eos && @pcm_cursor >= @pcm_frames
                return
              end
              cur_gp += eff_count
            end
          elsif gp <= target_gp
            # Continue decoding forward from gp
            @raw_decoded_samples = gp
            @current_frame = Math.max(0_i64, gp - @head.pre_skip.to_i64)
            discard_frames(target - @current_frame)
            return
          else
            # Overshot (granule started past target_gp): fall back to decoding from audio_start
            @io.seek(audio_start)
            @ogg = Kino::Ogg::Reader.new(@io, serial_number: @serial)
            @celt.reset
            @silk.reset
            @prev_mode = nil
            @prev_redundancy = false
            @pre_skip_remaining = @head.pre_skip.to_i64
            @raw_decoded_samples = 0_i64
            @current_frame = 0_i64
            discard_frames(target)
            return
          end
        end
      end
    end

    private def discard_frames(count : Int64) : Nil
      return if count <= 0
      tmp = Slice(Float32).new(Math.min(count, 4096_i64).to_i32 * @channels, 0.0_f32)
      rem = count
      while rem > 0
        want = Math.min(rem, 4096_i64).to_i32
        got = read(tmp[0, want * @channels])
        break if got == 0
        rem -= got
      end
    end

    private def header_packet?(data : Bytes) : Bool
      (data.size >= 8 && (data[0, 8] == OpusHead::MAGIC || data[0, 8] == OpusTags::MAGIC))
    end

    private def read_stream_packet : Kino::Ogg::Packet?
      while pkt = @ogg.read_packet
        return pkt if pkt.serial_number == @serial
      end
      nil
    end

    private def decode_next_packet! : Bool
      return false if @eof

      loop do
        pkt = read_stream_packet
        unless pkt
          @eof = true
          return false
        end
        next if header_packet?(pkt.data)

        _, nframes = decode_opus_packet(pkt.data)
        prev_raw = @raw_decoded_samples
        @raw_decoded_samples += nframes

        # Trim EOS padding using RFC 7845 granule_position
        valid_frames = nframes
        if pkt.eos?
          @eof = true
          if pkt.granule_position >= 0
            allowed = pkt.granule_position - prev_raw
            if allowed < valid_frames
              valid_frames = Math.max(0_i64, allowed).to_i32
            end
          end
        end

        # Trim leading pre_skip samples
        start_frame = 0
        if @pre_skip_remaining > 0
          skip = Math.min(@pre_skip_remaining, valid_frames.to_i64).to_i32
          start_frame = skip
          @pre_skip_remaining -= skip
        end

        @pcm_cursor = start_frame
        @pcm_frames = valid_frames
        return true if @pcm_cursor < @pcm_frames
        return false if @eof
      end
    end

    private def decode_opus_packet(data : Bytes) : {Slice(Float32), Int32}
      parsed = PacketParser.parse(data)
      toc = parsed.toc
      total_frames = 0

      parsed.frames.each do |frame_bytes|
        out_slice = @pcm_buf[total_frames * @channels, toc.frame_size * @channels]
        decode_opus_frame(frame_bytes, toc, out_slice)
        total_frames += toc.frame_size
      end

      if @gain != 1.0
        g = @gain.to_f32
        (total_frames * @channels).times { |i| @pcm_buf[i] *= g }
      end

      {@pcm_buf, total_frames}
    end

    private def decode_opus_frame(frame_bytes : Bytes, toc : TOC, out_slice : Slice(Float32)) : Nil
      mode = toc.mode
      bw = toc.bandwidth
      frame_size = toc.frame_size
      stream_channels = toc.stereo? ? 2 : 1
      len = frame_bytes.size

      if len == 0
        out_slice.fill(0.0_f32)
        return
      end

      dec = RangeDecoder.new(frame_bytes)
      pcm_silk = Slice(Int16).empty

      # 1. SILK decoding (for SILK-only and Hybrid modes)
      if mode != Mode::CELT
        @silk.reset if @prev_mode == Mode::CELT
        pcm_silk = Slice(Int16).new(frame_size * @channels, 0_i16)
        @silk.decode_frame(dec, mode, bw, frame_size, stream_channels, pcm_silk)
      end

      # 2. Check for 5 ms redundant CELT frame (RFC 6716 Section 4.2.5)
      redundancy = 0
      celt_to_silk = 0
      redundancy_bytes = 0
      if mode != Mode::CELT && dec.tell + 17 + (mode == Mode::Hybrid ? 20 : 0) <= 8 * len
        redundancy = mode == Mode::Hybrid ? dec.decode_bit_logp(12) : 1
        if redundancy != 0
          celt_to_silk = dec.decode_bit_logp(1)
          redundancy_bytes = if mode == Mode::Hybrid
                               dec.decode_uint(256_u32).to_i32 + 2
                             else
                               len - ((dec.tell + 7) >> 3)
                             end
          len -= redundancy_bytes
          if len * 8 < dec.tell
            len = 0
            redundancy_bytes = 0
            redundancy = 0
          else
            dec.shrink(redundancy_bytes)
          end
        end
      end

      # 3. Redundant 5 ms CELT frame for CELT -> SILK transition
      redundant_audio = Slice(Float32).empty
      if redundancy != 0 && celt_to_silk != 0
        redundant_audio = Slice(Float32).new(240 * @channels, 0.0_f32)
        @celt.decode_frame(frame_bytes[len, redundancy_bytes], 240, stream_channels, 0, toc.celt_end_band, redundant_audio)
      end

      # 4. Main CELT decoding (CELT-only or Hybrid bands 17..end)
      start_band = mode != Mode::CELT ? 17 : 0
      if mode != Mode::SILK
        @celt.reset if (pm = @prev_mode) && pm != mode && !@prev_redundancy
        celt_len = len
        # Note: if redundancy shrunk len, pass slice of reduced length so RangeDecoder knows remaining bits
        @celt.decode_frame(
          frame_bytes[0, celt_len],
          Math.min(960, frame_size),
          stream_channels,
          start_band,
          toc.celt_end_band,
          out_slice,
          dec: mode == Mode::Hybrid ? dec : nil,
        )
      else
        out_slice.fill(0.0_f32)
        if @prev_mode == Mode::Hybrid && !(redundancy != 0 && celt_to_silk != 0 && @prev_redundancy)
          silence_frame = Bytes[0xFF_u8, 0xFF_u8]
          @celt.decode_frame(silence_frame, 120, stream_channels, 0, toc.celt_end_band, out_slice[0, 120 * @channels])
        end
      end

      # 5. Sum SILK and CELT PCM
      if mode != Mode::CELT
        inv_scale = (1.0 / 32_768.0).to_f32
        (frame_size * @channels).times do |i|
          out_slice[i] += pcm_silk[i].to_f32 * inv_scale
        end
      end

      # 6. Apply redundancy crossfade
      if redundancy != 0 && celt_to_silk == 0
        @celt.reset
        redundant_audio = Slice(Float32).new(240 * @channels, 0.0_f32)
        @celt.decode_frame(frame_bytes[len, redundancy_bytes], 240, stream_channels, 0, toc.celt_end_band, redundant_audio)
        smooth_fade(out_slice, (frame_size - 120) * @channels, redundant_audio, 120 * @channels, 120)
      elsif redundancy != 0 && celt_to_silk != 0
        (120 * @channels).times { |i| out_slice[i] = redundant_audio[i] }
        smooth_fade(redundant_audio, 120 * @channels, out_slice, 120 * @channels, 120, dst_in_second: true)
      end

      @prev_mode = mode
      @prev_redundancy = redundancy != 0 && celt_to_silk == 0
    end

    private def smooth_fade(
      in1 : Slice(Float32),
      off1 : Int32,
      in2 : Slice(Float32),
      off2 : Int32,
      overlap : Int32,
      dst_in_second : Bool = false,
    ) : Nil
      window = CeltTables::WINDOW120
      dst = dst_in_second ? in2 : in1
      dst_off = dst_in_second ? off2 : off1
      overlap.times do |i|
        w = (window[i] * window[i]).to_f32
        mw = 1.0_f32 - w
        @channels.times do |c|
          dst[dst_off + i * @channels + c] = mw * in1[off1 + i * @channels + c] + w * in2[off2 + i * @channels + c]
        end
      end
    end
  end

  # Decodes an entire Ogg Opus `IO` stream into interleaved 48 kHz `Float32` PCM.
  def self.decode(io : IO, *, max_frames : Int32? = nil) : Decoded
    dec = Decoder.new(io)
    if (limit = max_frames) && (tf = dec.total_frames)
      raise Error.new("Opus exceeds max_frames limit (#{tf} > #{limit})") if tf > limit
    end
    samples = [] of Float32
    chunk = Slice(Float32).new(4096 * dec.channels)
    total = 0_i64
    while (frames = dec.read(chunk)) > 0
      total += frames
      if (limit = max_frames) && total > limit
        raise Error.new("Opus exceeds max_frames limit (#{total} > #{limit})")
      end
      samples.concat(chunk[0, frames * dec.channels])
    end
    slice = Slice(Float32).new(samples.size)
    slice.copy_from(samples.to_unsafe, samples.size) unless samples.empty?
    Decoded.new(slice, dec.sample_rate, dec.channels)
  end

  def self.decode(bytes : Bytes, *, max_frames : Int32? = nil) : Decoded
    decode(IO::Memory.new(bytes, writeable: false), max_frames: max_frames)
  end
end

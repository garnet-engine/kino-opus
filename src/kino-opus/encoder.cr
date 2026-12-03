module Kino::Opus
  # Pure-Crystal RFC 6716 / RFC 7845 streaming Ogg Opus encoder operating on any `IO`.
  # Encodes 48 kHz mono or stereo interleaved Float32 PCM into 20 ms CELT-only FB Ogg Opus packets
  # with standard `pre_skip = 312` and exact gapless EOS granule positioning.
  class Encoder
    FRAME_SIZE       = 960
    PRE_SKIP         = 312
    LEADING_ZERO_PAD = PRE_SKIP - CeltTables::OVERLAP # 192 samples so total pipeline delay == 312

    getter sample_rate : Int32
    getter channels : Int32
    getter bitrate : Int32
    getter frames_written : Int64 = 0_i64
    getter? finished : Bool = false

    @io : IO
    @ogg : Kino::Ogg::Writer
    @celt : CeltEncoder
    @pending : Slice(Float32)
    @pending_frames : Int32 = 0
    @granule_pos : Int64 = 0_i64
    @pending_packet : Bytes? = nil
    @pending_packet_gp : Int64 = 0_i64

    def initialize(
      @io : IO,
      *,
      @sample_rate : Int32 = SAMPLE_RATE,
      @channels : Int32 = 2,
      @bitrate : Int32 = 128_000,
      serial_number : UInt32 = 1_u32,
      vendor : String = OpusTags::DEFAULT_VENDOR,
      comments : Array(String) = [] of String,
    )
      raise ArgumentError.new("Opus encoder requires 48000 Hz sample rate, got #{@sample_rate}") unless @sample_rate == SAMPLE_RATE
      raise ArgumentError.new("Opus channels must be 1 or 2, got #{@channels}") unless @channels == 1 || @channels == 2
      raise ArgumentError.new("Opus bitrate must be in 6000..510000, got #{@bitrate}") unless (6_000..510_000).includes?(@bitrate)

      @ogg = Kino::Ogg::Writer.new(@io, serial_number)
      @celt = CeltEncoder.new(@channels, @bitrate)
      @pending = Slice(Float32).new(FRAME_SIZE * @channels, 0.0_f32)

      # Prepend LEADING_ZERO_PAD zeros so total encoder delay matches OpusHead pre_skip = 312
      @pending_frames = LEADING_ZERO_PAD

      # Write RFC 7845 identification and comment headers on their own Ogg pages
      head = OpusHead.new(channels: @channels, pre_skip: PRE_SKIP.to_u16, input_sample_rate: @sample_rate.to_u32)
      @ogg.write_packet(head.to_bytes, 0_i64, bos: true, eos: false, flush: true)

      tags = OpusTags.new(vendor, comments)
      @ogg.write_packet(tags.to_bytes, 0_i64, bos: false, eos: false, flush: true)
    end

    # Feeds interleaved 48 kHz Float32 PCM samples in `[-1.0, 1.0]`.
    def write_interleaved(samples : Slice(Float32)) : Nil
      raise Error.new("Opus encoder is already finished") if @finished
      raise ArgumentError.new("Interleaved sample count must be a multiple of channels (#{@channels})") unless samples.size % @channels == 0
      return if samples.empty?

      total_in = samples.size // @channels
      offset = 0
      while offset < total_in
        space = FRAME_SIZE - @pending_frames
        take = Math.min(space, total_in - offset)
        @pending[@pending_frames * @channels, take * @channels].copy_from(
          samples[offset * @channels, take * @channels]
        )
        @pending_frames += take
        offset += take
        @frames_written += take

        if @pending_frames == FRAME_SIZE
          emit_frame
        end
      end
    end

    # Flushes encoder pipeline delay (`pre_skip`), writes final EOS Ogg page with exact
    # gapless `granule_position = pre_skip + frames_written`, and flushes *io*.
    def finish : Nil
      return if @finished

      target_gp = PRE_SKIP.to_i64 + @frames_written

      # Push enough trailing zeros so that encoded granule_pos >= target_gp
      # (We need to flush the remaining pending samples + 120 MDCT overlap delay)
      pad_needed = CeltTables::OVERLAP
      zeros = Slice(Float32).new(FRAME_SIZE * @channels, 0.0_f32)
      while @granule_pos < target_gp || @pending_frames > 0
        if @pending_frames > 0 || @granule_pos < target_gp
          space = FRAME_SIZE - @pending_frames
          @pending[@pending_frames * @channels, space * @channels].copy_from(zeros[0, space * @channels])
          @pending_frames = FRAME_SIZE
          emit_frame
          break if @granule_pos >= target_gp && pad_needed <= 0
          pad_needed -= space
        end
      end

      if pkt = @pending_packet
        # Final EOS packet carries exact RFC 7845 trimmed granule position
        @ogg.write_packet(pkt, target_gp, bos: false, eos: true, flush: true)
        @pending_packet = nil
      else
        @ogg.flush_page(target_gp, eos: true)
      end

      @io.flush
      @finished = true
    end

    private def emit_frame : Nil
      # Flush previous buffered packet as a non-EOS packet before encoding the next one
      if prev = @pending_packet
        @ogg.write_packet(prev, @pending_packet_gp, bos: false, eos: false, flush: true)
      end

      @pending_packet = @celt.encode_frame(@pending)
      @granule_pos += FRAME_SIZE
      @pending_packet_gp = @granule_pos
      @pending_frames = 0
    end
  end

  # Encodes interleaved 48 kHz Float32 PCM samples into *io* as an Ogg Opus stream.
  def self.encode(
    io : IO,
    samples : Slice(Float32),
    *,
    sample_rate : Int32 = SAMPLE_RATE,
    channels : Int32 = 2,
    bitrate : Int32 = 128_000,
  ) : Nil
    enc = Encoder.new(io, sample_rate: sample_rate, channels: channels, bitrate: bitrate)
    enc.write_interleaved(samples)
    enc.finish
  end

  def self.encode(
    samples : Slice(Float32),
    *,
    sample_rate : Int32 = SAMPLE_RATE,
    channels : Int32 = 2,
    bitrate : Int32 = 128_000,
  ) : Bytes
    io = IO::Memory.new
    encode(io, samples, sample_rate: sample_rate, channels: channels, bitrate: bitrate)
    io.to_slice
  end
end

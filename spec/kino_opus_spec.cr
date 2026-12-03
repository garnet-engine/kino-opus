require "./spec_helper"

private class NonSeekableIO < IO
  def initialize(@inner : IO)
  end

  def read(slice : Bytes) : Int32
    @inner.read(slice)
  end

  def write(slice : Bytes) : Nil
    @inner.write(slice)
  end
end

private def generate_test_pcm(frames : Int32, channels : Int32, *, speech_like : Bool = false) : Slice(Float32)
  result = Slice(Float32).new(frames * channels, 0.0_f32)
  sr = 48_000.0
  frames.times do |i|
    t = i.to_f64 / sr
    if speech_like
      # Formant-rich harmonic signal with smooth envelope (triggers SILK / Hybrid in libopus)
      env = 0.5 + 0.5 * Math.sin(2.0 * Math::PI * 3.0 * t)
      f0 = 150.0 + 25.0 * Math.sin(2.0 * Math::PI * 2.0 * t)
      phase = 2.0 * Math::PI * f0 * t
      sig = env * (0.45 * Math.sin(phase) + 0.25 * Math.sin(2.0 * phase) + 0.15 * Math.sin(3.0 * phase) + 0.08 * Math.sin(5.0 * phase))
      channels.times do |chan|
        sample = chan == 0 ? sig : sig * 0.9 + 0.05 * Math.sin(2.0 * Math::PI * 440.0 * t)
        result[i * channels + chan] = (sample * 0.7).to_f32
      end
    else
      # Multi-tone musical signal
      l = 0.35 * Math.sin(2.0 * Math::PI * 440.0 * t) +
          0.22 * Math.sin(2.0 * Math::PI * 659.25 * t) +
          0.15 * Math.sin(2.0 * Math::PI * 1318.5 * t)
      r = 0.35 * Math.sin(2.0 * Math::PI * 523.25 * t) +
          0.22 * Math.sin(2.0 * Math::PI * 783.99 * t) +
          0.12 * Math.sin(2.0 * Math::PI * 1567.98 * t)
      if channels == 1
        result[i] = ((l + r) * 0.5).to_f32
      else
        result[i * 2] = l.to_f32
        result[i * 2 + 1] = r.to_f32
      end
    end
  end
  result
end

private def pearson_correlation(a : Slice(Float32), b : Slice(Float32), skip : Int32 = 0) : Float64
  len = Math.min(a.size, b.size)
  start = Math.min(skip, len)
  n = len - start
  return 0.0 if n <= 0

  sum_ab = 0.0
  sum_a2 = 0.0
  sum_b2 = 0.0
  (start...len).each do |i|
    av = a[i].to_f64
    bv = b[i].to_f64
    sum_ab += av * bv
    sum_a2 += av * av
    sum_b2 += bv * bv
  end
  denom = Math.sqrt(sum_a2 * sum_b2)
  denom > 1e-12 ? sum_ab / denom : 0.0
end

private def best_lag_correlation(a : Slice(Float32), b : Slice(Float32), channels : Int32, max_lag : Int32 = 4) : Float64
  best = -1.0
  (-max_lag..max_lag).each do |lag|
    offset_a = lag >= 0 ? lag * channels : 0
    offset_b = lag < 0 ? (-lag) * channels : 0
    len = Math.min(a.size - offset_a, b.size - offset_b)
    next if len <= channels * 100
    corr = pearson_correlation(a[offset_a, len], b[offset_b, len])
    best = corr if corr > best
  end
  best
end

private def write_f32le(path : String, samples : Slice(Float32)) : Nil
  File.open(path, "wb") do |file|
    samples.each { |sample| IO::ByteFormat::LittleEndian.encode(sample, file) }
  end
end

private def read_f32le(path : String) : Slice(Float32)
  raw = File.read(path).to_slice
  count = raw.size // 4
  Slice(Float32).new(count) { |i| IO::ByteFormat::LittleEndian.decode(Float32, raw[i * 4, 4]) }
end

private def run_ffmpeg(args : Array(String)) : {Int32, String}
  err = IO::Memory.new
  status = Process.run("ffmpeg", args, output: Process::Redirect::Close, error: err)
  {status.exit_code, err.to_s}
end

private def run_ffprobe(args : Array(String)) : {Int32, String}
  stdout_io = IO::Memory.new
  err = IO::Memory.new
  status = Process.run("ffprobe", args, output: stdout_io, error: err)
  {status.exit_code, stdout_io.to_s + err.to_s}
end

describe Kino::Opus do
  describe "RFC 6716 Range Coder" do
    it "round-trips icdf, uint, bit_logp, raw bits, and Laplace values bit-exact" do
      enc = Kino::Opus::RangeEncoder.new(256)
      icdf = StaticArray[126_u8, 124_u8, 119_u8, 109_u8, 87_u8, 41_u8, 19_u8, 9_u8, 4_u8, 2_u8, 0_u8]

      enc.ec_enc_bit_logp(1, 3)
      enc.ec_enc_bit_logp(0, 1)
      enc.ec_enc_bit_logp(1, 15)
      enc.ec_enc_icdf(5, icdf, 7)
      enc.ec_enc_icdf(0, icdf, 7)
      enc.ec_enc_icdf(10, icdf, 7)
      enc.ec_enc_uint(42_u32, 100_u32)
      enc.ec_enc_uint(123_456_u32, 500_000_u32)
      enc.ec_enc_bits(0b10110_u32, 5)
      enc.ec_enc_bits(0xABC_u32, 12)
      lap1 = enc.ec_laplace_encode(-7, 42_u32 << 7, 121 << 6)
      lap2 = enc.ec_laplace_encode(0, 96_u32 << 7, 66 << 6)
      lap3 = enc.ec_laplace_encode(13, 22_u32 << 7, 178 << 6)

      enc_tell = enc.ec_tell
      enc_tell_frac = enc.ec_tell_frac
      bytes = enc.finish

      dec = Kino::Opus::RangeDecoder.new(bytes)
      dec.ec_dec_bit_logp(3).should eq(1)
      dec.ec_dec_bit_logp(1).should eq(0)
      dec.ec_dec_bit_logp(15).should eq(1)
      dec.ec_dec_icdf(icdf, 7).should eq(5)
      dec.ec_dec_icdf(icdf, 7).should eq(0)
      dec.ec_dec_icdf(icdf, 7).should eq(10)
      dec.ec_dec_uint(100_u32).should eq(42_u32)
      dec.ec_dec_uint(500_000_u32).should eq(123_456_u32)
      dec.ec_dec_bits(5).should eq(0b10110_u32)
      dec.ec_dec_bits(12).should eq(0xABC_u32)
      dec.ec_laplace_decode(42_u32 << 7, 121 << 6).should eq(lap1)
      dec.ec_laplace_decode(96_u32 << 7, 66 << 6).should eq(lap2)
      dec.ec_laplace_decode(22_u32 << 7, 178 << 6).should eq(lap3)

      dec.ec_tell.should eq(enc_tell)
      dec.ec_tell_frac.should eq(enc_tell_frac)
      dec.error.should eq(0)
    end
  end

  describe "CELT MDCT/IMDCT" do
    it "reconstructs signals with unity gain across all block sizes (120, 240, 480, 960)" do
      [0, 1, 2, 3].each do |shift|
        n2 = 960 >> shift
        overlap = Kino::Opus::CeltTables::OVERLAP
        total = n2 * 6
        sig = Slice(Float64).new(total) { |i| Math.sin(2.0 * Math::PI * 440.0 * i / 48_000.0) }
        reconstructed = Slice(Float64).new(total + overlap, 0.0)
        in_buf = Slice(Float64).new(n2 + overlap, 0.0)
        freq = Slice(Float64).new(n2, 0.0)

        5.times do |blk|
          in_buf[0, overlap].copy_from(blk == 0 ? Slice(Float64).new(overlap, 0.0) : sig[blk * n2 - overlap, overlap])
          in_buf[overlap, n2].copy_from(sig[blk * n2, n2])
          Kino::Opus::CeltMDCT.forward(in_buf, freq, 0, shift, 1)
          Kino::Opus::CeltMDCT.backward(freq, 0, reconstructed, blk * n2, shift, 1)
        end

        # Compare interior blocks (accounting for 120-sample MDCT overlap delay)
        max_err = 0.0
        (n2...(4 * n2)).each do |i|
          err = (reconstructed[i + overlap] - sig[i]).abs
          max_err = err if err > max_err
        end
        max_err.should be < 1e-6
      end
    end
  end

  describe "RFC 7845 headers and RFC 6716 TOC/packets" do
    it "round-trips OpusHead and OpusTags" do
      head = Kino::Opus::OpusHead.new(channels: 2, pre_skip: 312_u16, input_sample_rate: 48_000_u32, output_gain_q8: 256_i16)
      parsed = Kino::Opus::OpusHead.parse(head.to_bytes)
      parsed.channels.should eq(2)
      parsed.pre_skip.should eq(312_u16)
      parsed.input_sample_rate.should eq(48_000_u32)
      parsed.output_gain_q8.should eq(256_i16)
      parsed.output_gain_linear.should be_close(10.0 ** (1.0 / 20.0), 1e-9)

      tags = Kino::Opus::OpusTags.new("kino-opus", ["TITLE=Test", "ARTIST=Garnet"])
      parsed_tags = Kino::Opus::OpusTags.parse(tags.to_bytes)
      parsed_tags.vendor.should eq("kino-opus")
      parsed_tags.comments.should eq(["TITLE=Test", "ARTIST=Garnet"])
    end

    it "parses packet codes 0, 1, 2, and 3 (CBR and VBR with padding)" do
      # Code 0
      p0 = Kino::Opus::PacketParser.parse(Bytes[Kino::Opus::TOC.encode(31, true, 0), 1, 2, 3])
      p0.toc.mode.should eq(Kino::Opus::Mode::CELT)
      p0.toc.frame_size.should eq(960)
      p0.frames.size.should eq(1)

      # Code 1 (2 equal frames)
      p1 = Kino::Opus::PacketParser.parse(Bytes[Kino::Opus::TOC.encode(31, false, 1), 10, 20, 30, 40])
      p1.frames.size.should eq(2)
      p1.frames[0].should eq(Bytes[10, 20])
      p1.frames[1].should eq(Bytes[30, 40])

      # Code 2 (2 unequal frames)
      p2 = Kino::Opus::PacketParser.parse(Bytes[Kino::Opus::TOC.encode(9, false, 2), 2, 0xAA, 0xBB, 0xCC, 0xDD, 0xEE])
      p2.toc.mode.should eq(Kino::Opus::Mode::SILK)
      p2.frames.size.should eq(2)
      p2.frames[0].should eq(Bytes[0xAA, 0xBB])
      p2.frames[1].should eq(Bytes[0xCC, 0xDD, 0xEE])

      # Code 3 VBR + padding (2 frames: len 2, len 3, pad 2)
      p3 = Kino::Opus::PacketParser.parse(Bytes[Kino::Opus::TOC.encode(15, true, 3), 0xC2, 2, 2, 1, 2, 3, 4, 5, 0, 0])
      p3.toc.mode.should eq(Kino::Opus::Mode::Hybrid)
      p3.frames.size.should eq(2)
      p3.frames[0].should eq(Bytes[1, 2])
      p3.frames[1].should eq(Bytes[3, 4, 5])
    end
  end

  describe "Kino::Opus encode & decode round-trip" do
    it "round-trips 48 kHz mono PCM with >0.97 waveform correlation" do
      pcm = generate_test_pcm(48_000, 1)
      opus_bytes = Kino::Opus.encode(pcm, sample_rate: 48_000, channels: 1, bitrate: 96_000)
      decoded = Kino::Opus.decode(opus_bytes)

      decoded.sample_rate.should eq(48_000)
      decoded.channels.should eq(1)
      decoded.frames.should eq(48_000)

      corr = pearson_correlation(pcm, decoded.samples, skip: 960)
      corr.should be > 0.97
    end

    it "round-trips 48 kHz stereo PCM with >0.97 waveform correlation" do
      pcm = generate_test_pcm(48_000, 2)
      opus_bytes = Kino::Opus.encode(pcm, sample_rate: 48_000, channels: 2, bitrate: 128_000)
      decoded = Kino::Opus.decode(opus_bytes)

      decoded.sample_rate.should eq(48_000)
      decoded.channels.should eq(2)
      decoded.frames.should eq(48_000)

      corr = pearson_correlation(pcm, decoded.samples, skip: 960 * 2)
      corr.should be > 0.97
    end

    it "streams encoding and decoding over NonSeekableIO" do
      pcm = generate_test_pcm(24_000, 2)
      buf = IO::Memory.new
      enc = Kino::Opus::Encoder.new(NonSeekableIO.new(buf), sample_rate: 48_000, channels: 2, bitrate: 128_000)
      enc.write_interleaved(pcm)
      enc.finish

      buf.rewind
      dec = Kino::Opus::Decoder.new(NonSeekableIO.new(buf))
      dec.total_frames.should be_nil
      expect_raises(Kino::Opus::Error) { dec.seek(100_i64) }

      collected = [] of Float32
      chunk = Slice(Float32).new(1024 * 2)
      while (got = dec.read(chunk)) > 0
        collected.concat(chunk[0, got * 2])
      end
      decoded_slice = Slice(Float32).new(collected.size) { |i| collected[i] }
      (decoded_slice.size // 2).should eq(24_000)
      pearson_correlation(pcm, decoded_slice, skip: 960 * 2).should be > 0.97
    end
  end

  describe "FFmpeg / libopus interoperability" do
    it "encodes Ogg Opus streams that ffprobe validates and ffmpeg decodes with zero errors and >0.97 correlation" do
      [1, 2].each do |channels|
        pcm = generate_test_pcm(48_000, channels)
        opus_bytes = Kino::Opus.encode(pcm, sample_rate: 48_000, channels: channels, bitrate: 128_000)

        opus_tmp = File.tempfile("kino_opus_enc_#{channels}", ".opus")
        pcm_tmp = File.tempfile("kino_opus_dec_#{channels}", ".f32")
        begin
          File.write(opus_tmp.path, opus_bytes)

          probe_code, probe_out = run_ffprobe([
            "-v", "error", "-show_entries", "stream=codec_name,channels,sample_rate",
            "-of", "default=noprint_wrappers=1", opus_tmp.path,
          ])
          probe_code.should eq(0)
          probe_out.should contain("codec_name=opus")
          probe_out.should contain("channels=#{channels}")

          code, err = run_ffmpeg([
            "-y", "-v", "error", "-i", opus_tmp.path,
            "-f", "f32le", "-acodec", "pcm_f32le", "-ar", "48000", "-ac", channels.to_s, pcm_tmp.path,
          ])
          code.should eq(0)
          err.should eq("")

          ref_pcm = read_f32le(pcm_tmp.path)
          (ref_pcm.size // channels).should eq(48_000)
          corr = pearson_correlation(pcm, ref_pcm, skip: 960 * channels)
          corr.should be > 0.97
        ensure
          opus_tmp.delete
          pcm_tmp.delete
        end
      end
    end

    it "decodes real ffmpeg libopus CELT music stereo 48 kHz with >0.98 correlation" do
      pcm = generate_test_pcm(48_000, 2)
      in_tmp = File.tempfile("kino_opus_in_celt", ".f32")
      opus_tmp = File.tempfile("kino_opus_ref_celt", ".opus")
      ref_tmp = File.tempfile("kino_opus_out_celt", ".f32")
      begin
        write_f32le(in_tmp.path, pcm)
        code, err = run_ffmpeg([
          "-y", "-v", "error", "-f", "f32le", "-ar", "48000", "-ac", "2", "-i", in_tmp.path,
          "-c:a", "libopus", "-application", "audio", "-b:a", "128k", opus_tmp.path,
        ])
        code.should eq(0), "ffmpeg encode failed: #{err}"

        code2, err2 = run_ffmpeg([
          "-y", "-v", "error", "-i", opus_tmp.path,
          "-f", "f32le", "-acodec", "pcm_f32le", "-ar", "48000", "-ac", "2", ref_tmp.path,
        ])
        code2.should eq(0), "ffmpeg decode failed: #{err2}"

        ref_pcm = read_f32le(ref_tmp.path)
        decoded = File.open(opus_tmp.path, "rb") { |file| Kino::Opus.decode(file) }
        decoded.sample_rate.should eq(48_000)
        decoded.channels.should eq(2)
        decoded.frames.should eq(ref_pcm.size // 2)

        corr = pearson_correlation(ref_pcm, decoded.samples)
        corr.should be > 0.98
      ensure
        in_tmp.delete
        opus_tmp.delete
        ref_tmp.delete
      end
    end

    it "decodes real ffmpeg libopus CELT across all frame sizes (2.5/5/10/20 ms) and transients with >0.99 correlation" do
      durations = ["2.5", "5", "10", "20"]
      durations.each do |dur|
        pcm = generate_test_pcm(24_000, 2)
        in_tmp = File.tempfile("kino_opus_dur_#{dur}", ".f32")
        opus_tmp = File.tempfile("kino_opus_dur_#{dur}", ".opus")
        ref_tmp = File.tempfile("kino_opus_dur_ref_#{dur}", ".f32")
        begin
          write_f32le(in_tmp.path, pcm)
          code, err = run_ffmpeg([
            "-y", "-v", "error", "-f", "f32le", "-ar", "48000", "-ac", "2", "-i", in_tmp.path,
            "-c:a", "libopus", "-application", "audio", "-b:a", "128k", "-frame_duration", dur, opus_tmp.path,
          ])
          code.should eq(0), "ffmpeg encode (#{dur}ms) failed: #{err}"

          code2, err2 = run_ffmpeg([
            "-y", "-v", "error", "-i", opus_tmp.path,
            "-f", "f32le", "-acodec", "pcm_f32le", "-ar", "48000", "-ac", "2", ref_tmp.path,
          ])
          code2.should eq(0), "ffmpeg decode failed: #{err2}"

          ref_pcm = read_f32le(ref_tmp.path)
          decoded = File.open(opus_tmp.path, "rb") { |file| Kino::Opus.decode(file) }
          decoded.frames.should eq(ref_pcm.size // 2)
          pearson_correlation(ref_pcm, decoded.samples).should be > 0.99
        ensure
          in_tmp.delete
          opus_tmp.delete
          ref_tmp.delete
        end
      end

      # Transient percussive signal (exercises short blocks & anti-collapse)
      trans_pcm = Slice(Float32).new(48_000 * 2, 0.0_f32)
      48_000.times do |i|
        t = i.to_f64 / 48_000.0
        click = ((i % 4800) < 24) ? 0.85 * Math.exp(-((i % 4800).to_f64) / 6.0) * Math.sin(2.0 * Math::PI * 3000.0 * t) : 0.0
        v = (0.25 * Math.sin(2.0 * Math::PI * 330.0 * t) + click).to_f32
        trans_pcm[i * 2] = v
        trans_pcm[i * 2 + 1] = (v * 0.85_f32)
      end
      in_tmp = File.tempfile("kino_opus_trans", ".f32")
      opus_tmp = File.tempfile("kino_opus_trans", ".opus")
      ref_tmp = File.tempfile("kino_opus_trans_ref", ".f32")
      begin
        write_f32le(in_tmp.path, trans_pcm)
        code, err = run_ffmpeg([
          "-y", "-v", "error", "-f", "f32le", "-ar", "48000", "-ac", "2", "-i", in_tmp.path,
          "-c:a", "libopus", "-application", "audio", "-b:a", "96k", opus_tmp.path,
        ])
        code.should eq(0), "ffmpeg transient encode failed: #{err}"
        code2, err2 = run_ffmpeg([
          "-y", "-v", "error", "-i", opus_tmp.path,
          "-f", "f32le", "-acodec", "pcm_f32le", "-ar", "48000", "-ac", "2", ref_tmp.path,
        ])
        code2.should eq(0), "ffmpeg transient decode failed: #{err2}"

        ref_pcm = read_f32le(ref_tmp.path)
        decoded = File.open(opus_tmp.path, "rb") { |file| Kino::Opus.decode(file) }
        decoded.frames.should eq(ref_pcm.size // 2)
        pearson_correlation(ref_pcm, decoded.samples).should be > 0.99
      ensure
        in_tmp.delete
        opus_tmp.delete
        ref_tmp.delete
      end
    end

    it "decodes real ffmpeg libopus voice/SILK & Hybrid streams (mono & stereo) with >0.95 correlation" do
      cases = [
        {1, "6k", "voip", "20", true},    # SILK Narrowband 8 kHz mono
        {1, "12k", "voip", "20", true},   # SILK Wideband 16 kHz mono
        {1, "12k", "voip", "40", true},   # Multi-frame 40 ms SILK/Hybrid mono
        {2, "24k", "voip", "60", true},   # Multi-frame 60 ms stereo
        {2, "32k", "voip", "20", true},   # SILK / Hybrid stereo
        {2, "64k", "audio", "20", false}, # Default / auto stereo
      ]

      cases.each do |channels, bitrate, app, dur, speech|
        pcm = generate_test_pcm(48_000, channels, speech_like: speech)
        in_tmp = File.tempfile("kino_opus_in_#{channels}_#{bitrate}_#{dur}", ".f32")
        opus_tmp = File.tempfile("kino_opus_ref_#{channels}_#{bitrate}_#{dur}", ".opus")
        ref_tmp = File.tempfile("kino_opus_out_#{channels}_#{bitrate}_#{dur}", ".f32")
        begin
          write_f32le(in_tmp.path, pcm)
          code, err = run_ffmpeg([
            "-y", "-v", "error", "-f", "f32le", "-ar", "48000", "-ac", channels.to_s, "-i", in_tmp.path,
            "-c:a", "libopus", "-application", app, "-b:a", bitrate, "-frame_duration", dur, opus_tmp.path,
          ])
          code.should eq(0), "ffmpeg encode (#{channels}ch #{bitrate} #{app} #{dur}ms) failed: #{err}"

          code2, err2 = run_ffmpeg([
            "-y", "-v", "error", "-i", opus_tmp.path,
            "-f", "f32le", "-acodec", "pcm_f32le", "-ar", "48000", "-ac", channels.to_s, ref_tmp.path,
          ])
          code2.should eq(0), "ffmpeg decode failed: #{err2}"

          ref_pcm = read_f32le(ref_tmp.path)
          decoded = File.open(opus_tmp.path, "rb") { |file| Kino::Opus.decode(file) }
          decoded.channels.should eq(channels)
          decoded.frames.should eq(ref_pcm.size // channels)

          corr = best_lag_correlation(ref_pcm, decoded.samples, channels)
          corr.should be > 0.95
        ensure
          in_tmp.delete
          opus_tmp.delete
          ref_tmp.delete
        end
      end
    end

    it "supports accurate seeking with 80 ms pre-roll on real libopus streams" do
      pcm = generate_test_pcm(96_000, 2)
      in_tmp = File.tempfile("kino_opus_seek_in", ".f32")
      opus_tmp = File.tempfile("kino_opus_seek", ".opus")
      begin
        write_f32le(in_tmp.path, pcm)
        code, err = run_ffmpeg([
          "-y", "-v", "error", "-f", "f32le", "-ar", "48000", "-ac", "2", "-i", in_tmp.path,
          "-c:a", "libopus", "-application", "audio", "-b:a", "128k", opus_tmp.path,
        ])
        code.should eq(0), "ffmpeg encode failed: #{err}"

        full = File.open(opus_tmp.path, "rb") { |file| Kino::Opus.decode(file) }
        File.open(opus_tmp.path, "rb") do |file|
          dec = Kino::Opus::Decoder.new(file)
          dec.total_frames.should eq(96_000_i64)

          target = 48_000_i64
          dec.seek(target)
          dec.current_frame.should eq(target)

          buf = Slice(Float32).new(8_192 * 2)
          got = dec.read(buf)
          got.should eq(8_192)

          expected = full.samples[target.to_i32 * 2, got * 2]
          corr = pearson_correlation(expected, buf)
          corr.should be > 0.99
        end
      ensure
        in_tmp.delete
        opus_tmp.delete
      end
    end
  end
end

# kino-opus

Pure-Crystal RFC 6716 / RFC 7845 Ogg Opus streaming audio encoder and decoder over `IO` streams.

Zero C/FFmpeg runtime dependencies — depends only on [`kino-ogg`](https://github.com/garnet-engine/kino-ogg).

## Features

- **Streaming `IO`-first API** — works on both seekable and non-seekable `IO`s.
- **RFC 7845 Ogg Opus encapsulation** — `OpusHead` (version 1, `pre_skip`, output gain, channel mapping family 0) and `OpusTags`, gapless `pre_skip` and EOS `granule_position` trimming, and 80 ms pre-roll seeking.
- **RFC 6716 Range Coder** — bit-exact arithmetic range encoder/decoder (`icdf`, `uint`, raw trailing bits, Laplace).
- **Full CELT Decoder (RFC 6716 §4.3)** — 48 kHz, 2.5/5/10/20 ms frames, mono & stereo, comb postfilter, transients/short blocks, coarse/fine/finalise energy, PVQ/CWRS, folding, and anti-collapse.
- **SILK Decoder (RFC 6716 §4.2)** — NB (8 kHz), MB (12 kHz), WB (16 kHz) mono & mid-side stereo, 10/20/40/60 ms frames, and exact 48 kHz IIR+FIR resampling for SILK-only and Hybrid Opus streams.
- **CELT Encoder** — encodes 48 kHz mono/stereo `Float32` PCM into RFC 6716 / RFC 7845 compliant 20 ms Fullband CELT Ogg Opus streams.

## Usage

```crystal
require "kino-opus"

# Encode interleaved 48 kHz Float32 PCM to Ogg Opus
opus_bytes = Kino::Opus.encode(samples, sample_rate: 48_000, channels: 2, bitrate: 128_000)

# Decode Ogg Opus from Bytes or any IO
decoded = Kino::Opus.decode(opus_bytes)
decoded.sample_rate # => 48000
decoded.channels    # => 2
decoded.frames      # => frame count

# Streaming decode with seeking
File.open("track.opus", "rb") do |file|
  decoder = Kino::Opus::Decoder.new(file)
  decoder.seek(48_000_i64)
  buffer = Slice(Float32).new(4096 * decoder.channels)
  while (frames = decoder.read(buffer)) > 0
    # process buffer[0, frames * decoder.channels]
  end
end
```

## License

MIT

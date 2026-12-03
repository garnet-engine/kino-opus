module Kino::Opus
  enum Mode
    SILK
    Hybrid
    CELT
  end

  enum Bandwidth
    Narrowband
    Mediumband
    Wideband
    Superwideband
    Fullband
  end

  # RFC 6716 Section 3.1 TOC byte and Section 3.2 frame packing parser.
  struct TOC
    getter raw : UInt8
    getter config : Int32
    getter? stereo : Bool
    getter frame_code : Int32
    getter mode : Mode
    getter bandwidth : Bandwidth
    getter frame_size : Int32 # samples at 48 kHz

    def initialize(@raw : UInt8)
      @config = ((@raw >> 3) & 0x1F_u8).to_i32
      @stereo = ((@raw >> 2) & 0x01_u8) != 0_u8
      @frame_code = (@raw & 0x03_u8).to_i32
      @mode, @bandwidth, @frame_size = TOC.decode_config(@config)
    end

    def self.encode(config : Int32, stereo : Bool, frame_code : Int32 = 0) : UInt8
      ((config & 0x1F) << 3 | (stereo ? 0x04 : 0x00) | (frame_code & 0x03)).to_u8
    end

    def self.decode_config(config : Int32) : {Mode, Bandwidth, Int32}
      case config
      when  0 then {Mode::SILK, Bandwidth::Narrowband, 480}
      when  1 then {Mode::SILK, Bandwidth::Narrowband, 960}
      when  2 then {Mode::SILK, Bandwidth::Narrowband, 1920}
      when  3 then {Mode::SILK, Bandwidth::Narrowband, 2880}
      when  4 then {Mode::SILK, Bandwidth::Mediumband, 480}
      when  5 then {Mode::SILK, Bandwidth::Mediumband, 960}
      when  6 then {Mode::SILK, Bandwidth::Mediumband, 1920}
      when  7 then {Mode::SILK, Bandwidth::Mediumband, 2880}
      when  8 then {Mode::SILK, Bandwidth::Wideband, 480}
      when  9 then {Mode::SILK, Bandwidth::Wideband, 960}
      when 10 then {Mode::SILK, Bandwidth::Wideband, 1920}
      when 11 then {Mode::SILK, Bandwidth::Wideband, 2880}
      when 12 then {Mode::Hybrid, Bandwidth::Superwideband, 480}
      when 13 then {Mode::Hybrid, Bandwidth::Superwideband, 960}
      when 14 then {Mode::Hybrid, Bandwidth::Fullband, 480}
      when 15 then {Mode::Hybrid, Bandwidth::Fullband, 960}
      when 16 then {Mode::CELT, Bandwidth::Narrowband, 120}
      when 17 then {Mode::CELT, Bandwidth::Narrowband, 240}
      when 18 then {Mode::CELT, Bandwidth::Narrowband, 480}
      when 19 then {Mode::CELT, Bandwidth::Narrowband, 960}
      when 20 then {Mode::CELT, Bandwidth::Wideband, 120}
      when 21 then {Mode::CELT, Bandwidth::Wideband, 240}
      when 22 then {Mode::CELT, Bandwidth::Wideband, 480}
      when 23 then {Mode::CELT, Bandwidth::Wideband, 960}
      when 24 then {Mode::CELT, Bandwidth::Superwideband, 120}
      when 25 then {Mode::CELT, Bandwidth::Superwideband, 240}
      when 26 then {Mode::CELT, Bandwidth::Superwideband, 480}
      when 27 then {Mode::CELT, Bandwidth::Superwideband, 960}
      when 28 then {Mode::CELT, Bandwidth::Fullband, 120}
      when 29 then {Mode::CELT, Bandwidth::Fullband, 240}
      when 30 then {Mode::CELT, Bandwidth::Fullband, 480}
      when 31 then {Mode::CELT, Bandwidth::Fullband, 960}
      else         raise Error.new("Invalid Opus TOC config: #{config}")
      end
    end

    def celt_end_band : Int32
      case @bandwidth
      when Bandwidth::Narrowband    then 13
      when Bandwidth::Mediumband    then 17
      when Bandwidth::Wideband      then 17
      when Bandwidth::Superwideband then 19
      when Bandwidth::Fullband      then 21
      else                               21
      end
    end
  end

  struct ParsedPacket
    getter toc : TOC
    getter frames : Array(Bytes)

    def initialize(@toc : TOC, @frames : Array(Bytes))
    end

    def total_samples : Int32
      @toc.frame_size * @frames.size
    end
  end

  module PacketParser
    MAX_FRAME_SIZE = 1275

    def self.parse(data : Bytes) : ParsedPacket
      raise Error.new("Empty Opus packet") if data.empty?
      toc = TOC.new(data[0])
      pos = 1
      rem = data.size - 1

      frames = case toc.frame_code
               when 0
                 [data[pos, rem]]
               when 1
                 raise Error.new("Code 1 packet payload must have even length") if (rem & 1) != 0
                 half = rem >> 1
                 [data[pos, half], data[pos + half, half]]
               when 2
                 len1, consumed = read_frame_length(data, pos)
                 pos += consumed
                 rem -= consumed
                 raise Error.new("Code 2 frame length exceeds packet size") if len1 > rem
                 [data[pos, len1], data[pos + len1, rem - len1]]
               else
                 parse_code3(data, pos, rem, toc)
               end

      ParsedPacket.new(toc, frames)
    end

    private def self.read_frame_length(data : Bytes, pos : Int32) : {Int32, Int32}
      raise Error.new("Truncated Opus frame length") if pos >= data.size
      b0 = data[pos].to_i32
      if b0 < 252
        {b0, 1}
      else
        raise Error.new("Truncated 2-byte Opus frame length") if pos + 1 >= data.size
        b1 = data[pos + 1].to_i32
        {b1 * 4 + b0, 2}
      end
    end

    private def self.parse_code3(data : Bytes, pos : Int32, rem : Int32, toc : TOC) : Array(Bytes)
      raise Error.new("Truncated code 3 Opus packet") if rem < 1
      header = data[pos]
      pos += 1
      rem -= 1

      vbr = (header & 0x80_u8) != 0_u8
      has_padding = (header & 0x40_u8) != 0_u8
      count = (header & 0x3F_u8).to_i32
      raise Error.new("Invalid code 3 frame count: 0") if count <= 0
      raise Error.new("Opus packet exceeds 120 ms max duration") if count * toc.frame_size > 5760

      padding = 0
      if has_padding
        loop do
          raise Error.new("Truncated Opus padding header") if rem < 1
          p = data[pos].to_i32
          pos += 1
          rem -= 1
          pad = p == 255 ? 254 : p
          padding += pad
          rem -= pad
          raise Error.new("Opus padding exceeds packet size") if rem < 0
          break if p < 255
        end
      end

      frames = Array(Bytes).new(count)
      if vbr
        sizes = Array(Int32).new(count, 0)
        total = 0
        (count - 1).times do |i|
          len, consumed = read_frame_length(data, pos)
          pos += consumed
          rem -= consumed
          raise Error.new("Code 3 VBR frame length exceeds packet size") if len > rem
          sizes[i] = len
          total += len
        end
        last_len = rem - total
        raise Error.new("Code 3 VBR last frame invalid length") if last_len < 0 || last_len > MAX_FRAME_SIZE
        sizes[count - 1] = last_len
        sizes.each do |len|
          frames << data[pos, len]
          pos += len
        end
      else
        raise Error.new("Code 3 CBR packet length not divisible by frame count") if rem % count != 0
        frame_len = rem // count
        raise Error.new("Code 3 CBR frame length exceeds limit") if frame_len > MAX_FRAME_SIZE
        count.times do
          frames << data[pos, frame_len]
          pos += frame_len
        end
      end
      frames
    end
  end
end

module Kino::Opus
  # RFC 7845 Section 5.1 Identification Header (`OpusHead`).
  struct OpusHead
    MAGIC              = "OpusHead".to_slice
    DEFAULT_PRE_SKIP   =    312_u16
    DEFAULT_INPUT_RATE = 48_000_u32

    getter version : UInt8
    getter channels : Int32
    getter pre_skip : UInt16
    getter input_sample_rate : UInt32
    getter output_gain_q8 : Int16
    getter channel_mapping_family : UInt8
    getter stream_count : UInt8
    getter coupled_count : UInt8
    getter channel_mapping : Bytes

    def initialize(
      @channels : Int32,
      @pre_skip : UInt16 = DEFAULT_PRE_SKIP,
      @input_sample_rate : UInt32 = DEFAULT_INPUT_RATE,
      @output_gain_q8 : Int16 = 0_i16,
      @channel_mapping_family : UInt8 = 0_u8,
      @version : UInt8 = 1_u8,
      @stream_count : UInt8 = 1_u8,
      @coupled_count : UInt8 = 0_u8,
      @channel_mapping : Bytes = Bytes.empty,
    )
    end

    # Linear output gain factor: 10^(gain / (20 * 256)).
    def output_gain_linear : Float64
      return 1.0 if @output_gain_q8 == 0
      10.0 ** (@output_gain_q8.to_f64 / (20.0 * 256.0))
    end

    def self.parse(data : Bytes) : OpusHead
      raise Error.new("OpusHead packet too short (#{data.size} bytes)") if data.size < 19
      unless data[0, 8] == MAGIC
        raise Error.new("Invalid OpusHead magic signature")
      end

      version = data[8]
      if (version & 0xF0_u8) != 0_u8
        raise Error.new("Unsupported OpusHead major version: #{version}")
      end

      channels = data[9].to_i32
      raise Error.new("Invalid Opus channel count: #{channels}") if channels < 1

      pre_skip = IO::ByteFormat::LittleEndian.decode(UInt16, data[10, 2])
      input_sample_rate = IO::ByteFormat::LittleEndian.decode(UInt32, data[12, 4])
      output_gain_q8 = IO::ByteFormat::LittleEndian.decode(Int16, data[16, 2])
      mapping_family = data[18]

      if mapping_family == 0_u8
        raise Error.new("OpusHead channel mapping family 0 requires 1 or 2 channels, got #{channels}") if channels > 2
        OpusHead.new(
          channels: channels,
          pre_skip: pre_skip,
          input_sample_rate: input_sample_rate,
          output_gain_q8: output_gain_q8,
          channel_mapping_family: mapping_family,
          version: version,
          stream_count: 1_u8,
          coupled_count: channels == 2 ? 1_u8 : 0_u8,
        )
      else
        raise Error.new("OpusHead channel mapping table truncated") if data.size < 21 + channels
        stream_count = data[19]
        coupled_count = data[20]
        mapping = data[21, channels].dup
        OpusHead.new(
          channels: channels,
          pre_skip: pre_skip,
          input_sample_rate: input_sample_rate,
          output_gain_q8: output_gain_q8,
          channel_mapping_family: mapping_family,
          version: version,
          stream_count: stream_count,
          coupled_count: coupled_count,
          channel_mapping: mapping,
        )
      end
    end

    def to_bytes : Bytes
      size = @channel_mapping_family == 0_u8 ? 19 : 21 + @channels
      buf = Bytes.new(size)
      buf[0, 8].copy_from(MAGIC)
      buf[8] = @version
      buf[9] = @channels.to_u8
      IO::ByteFormat::LittleEndian.encode(@pre_skip, buf[10, 2])
      IO::ByteFormat::LittleEndian.encode(@input_sample_rate, buf[12, 4])
      IO::ByteFormat::LittleEndian.encode(@output_gain_q8, buf[16, 2])
      buf[18] = @channel_mapping_family
      if @channel_mapping_family != 0_u8
        buf[19] = @stream_count
        buf[20] = @coupled_count
        buf[21, @channel_mapping.size].copy_from(@channel_mapping)
      end
      buf
    end
  end

  # RFC 7845 Section 5.2 Comment Header (`OpusTags`).
  struct OpusTags
    MAGIC          = "OpusTags".to_slice
    DEFAULT_VENDOR = "kino-opus"

    getter vendor : String
    getter comments : Array(String)

    def initialize(@vendor : String = DEFAULT_VENDOR, @comments : Array(String) = [] of String)
    end

    def self.parse(data : Bytes) : OpusTags
      raise Error.new("OpusTags packet too short (#{data.size} bytes)") if data.size < 16
      unless data[0, 8] == MAGIC
        raise Error.new("Invalid OpusTags magic signature")
      end

      offset = 8
      vendor_len = IO::ByteFormat::LittleEndian.decode(UInt32, data[offset, 4]).to_i64
      offset += 4
      raise Error.new("OpusTags vendor string truncated") if vendor_len < 0 || offset + vendor_len > data.size
      vendor = String.new(data[offset, vendor_len.to_i32])
      offset += vendor_len.to_i32

      raise Error.new("OpusTags comment list count missing") if offset + 4 > data.size
      comment_count = IO::ByteFormat::LittleEndian.decode(UInt32, data[offset, 4]).to_i64
      offset += 4

      comments = Array(String).new(Math.min(comment_count, 64_i64).to_i32)
      comment_count.times do
        raise Error.new("OpusTags comment length missing") if offset + 4 > data.size
        len = IO::ByteFormat::LittleEndian.decode(UInt32, data[offset, 4]).to_i64
        offset += 4
        raise Error.new("OpusTags comment string truncated") if len < 0 || offset + len > data.size
        comments << String.new(data[offset, len.to_i32])
        offset += len.to_i32
      end

      OpusTags.new(vendor, comments)
    end

    def to_bytes : Bytes
      io = IO::Memory.new
      io.write(MAGIC)
      vendor_bytes = @vendor.to_slice
      IO::ByteFormat::LittleEndian.encode(vendor_bytes.size.to_u32, io)
      io.write(vendor_bytes)
      IO::ByteFormat::LittleEndian.encode(@comments.size.to_u32, io)
      @comments.each do |comment|
        cbytes = comment.to_slice
        IO::ByteFormat::LittleEndian.encode(cbytes.size.to_u32, io)
        io.write(cbytes)
      end
      io.to_slice
    end
  end
end

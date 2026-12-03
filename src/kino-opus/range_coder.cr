module Kino::Opus
  # Bit-exact RFC 6716 Section 4.1 arithmetic range coder utilities.
  module RangeCoder
    EC_SYM_BITS    =        8
    EC_SYM_MAX     = 0xFF_u32
    EC_CODE_BITS   =       32
    EC_CODE_TOP    = 1_u32 << 31
    EC_CODE_BOT    = EC_CODE_TOP >> EC_SYM_BITS
    EC_CODE_SHIFT  = EC_CODE_BITS - EC_SYM_BITS - 1       # 23
    EC_CODE_EXTRA  = (EC_CODE_BITS - 2) % EC_SYM_BITS + 1 # 7
    EC_WINDOW_SIZE = 32
    EC_UINT_BITS   =  8
    BITRES         =  3

    LAPLACE_LOG_MINP = 0
    LAPLACE_MINP     = 1_u32 << LAPLACE_LOG_MINP
    LAPLACE_NMIN     = 16_u32

    TELL_FRAC_CORRECTION = StaticArray[
      35_733_u32, 38_967_u32, 42_495_u32, 46_340_u32,
      50_535_u32, 55_109_u32, 60_097_u32, 65_535_u32,
    ]

    @[AlwaysInline]
    def self.ilog(v : UInt32) : Int32
      v == 0_u32 ? 0 : (32 - v.leading_zeros_count).to_i32
    end

    @[AlwaysInline]
    def self.laplace_get_freq1(fs0 : UInt32, decay : Int32) : UInt32
      ft = 32_768_u32 &- LAPLACE_MINP &* (2_u32 * LAPLACE_NMIN) &- fs0
      ((ft.to_u64 * (16_384 - decay).to_u64) >> 15).to_u32
    end
  end

  # RFC 6716 Section 4.1 Range Decoder (class, mutable state).
  class RangeDecoder
    getter storage : UInt32
    getter error : Int32 = 0
    getter rng : UInt32 = 0_u32
    getter val : UInt32 = 0_u32
    getter nbits_total : Int32 = 0

    @buf : Bytes
    @offs : UInt32 = 0_u32
    @end_offs : UInt32 = 0_u32
    @end_window : UInt32 = 0_u32
    @nend_bits : Int32 = 0
    @ext : UInt32 = 0_u32
    @rem : Int32 = 0

    def initialize(@buf : Bytes)
      @storage = @buf.size.to_u32
      @end_offs = 0_u32
      @end_window = 0_u32
      @nend_bits = 0
      @nbits_total = RangeCoder::EC_CODE_BITS + 1 -
                     ((RangeCoder::EC_CODE_BITS - RangeCoder::EC_CODE_EXTRA) // RangeCoder::EC_SYM_BITS) *
                     RangeCoder::EC_SYM_BITS
      @offs = 0_u32
      @rng = 1_u32 << RangeCoder::EC_CODE_EXTRA
      @rem = read_byte
      @val = @rng &- 1_u32 &- (@rem.to_u32 >> (RangeCoder::EC_SYM_BITS - RangeCoder::EC_CODE_EXTRA))
      @error = 0
      normalize
    end

    def range_bytes : UInt32
      @offs
    end

    def shrink(bytes : Int32) : Nil
      b = bytes.to_u32
      @storage = @storage > b ? (@storage &- b) : 0_u32
    end

    def tell : Int32
      @nbits_total - RangeCoder.ilog(@rng)
    end

    def tell_frac : UInt32
      nbits = (@nbits_total << RangeCoder::BITRES).to_u32
      l = RangeCoder.ilog(@rng)
      r = @rng >> (l - 16)
      b = (r >> 12) &- 8_u32
      b &+= r > RangeCoder::TELL_FRAC_CORRECTION[b] ? 1_u32 : 0_u32
      l_scaled = ((l << 3).to_u32 &+ b)
      nbits &- l_scaled
    end

    def decode(ft : UInt32) : UInt32
      @ext = @rng // ft
      s = @val // @ext
      m = s &+ 1_u32
      ft &- (m < ft ? m : ft)
    end

    def decode_bin(bits : Int32) : UInt32
      @ext = @rng >> bits
      s = @val // @ext
      total = 1_u32 << bits
      m = s &+ 1_u32
      total &- (m < total ? m : total)
    end

    def update(fl : UInt32, fh : UInt32, ft : UInt32) : Nil
      s = @ext &* (ft &- fh)
      @val &-= s
      @rng = fl > 0_u32 ? (@ext &* (fh &- fl)) : (@rng &- s)
      normalize
    end

    def decode_bit_logp(logp : Int32) : Int32
      r = @rng
      d = @val
      s = r >> logp
      ret = d < s ? 1 : 0
      @val = d &- s if ret == 0
      @rng = ret != 0 ? s : (r &- s)
      normalize
      ret
    end

    def decode_icdf(icdf : Indexable(UInt8), ftb : Int32, offset : Int32 = 0) : Int32
      s = @rng
      d = @val
      r = s >> ftb
      ret = -1
      t = s
      loop do
        t = s
        ret += 1
        s = r &* icdf[offset + ret].to_u32
        break unless d < s
      end
      @val = d &- s
      @rng = t &- s
      normalize
      ret
    end

    def decode_icdf16(icdf : Indexable(UInt16), ftb : Int32, offset : Int32 = 0) : Int32
      s = @rng
      d = @val
      r = s >> ftb
      ret = -1
      t = s
      loop do
        t = s
        ret += 1
        s = r &* icdf[offset + ret].to_u32
        break unless d < s
      end
      @val = d &- s
      @rng = t &- s
      normalize
      ret
    end

    def decode_uint(ft : UInt32) : UInt32
      return 0_u32 if ft <= 1_u32
      ft_m1 = ft &- 1_u32
      ftb = RangeCoder.ilog(ft_m1)
      if ftb > RangeCoder::EC_UINT_BITS
        ftb -= RangeCoder::EC_UINT_BITS
        ft_hi = (ft_m1 >> ftb) &+ 1_u32
        s = decode(ft_hi)
        update(s, s &+ 1_u32, ft_hi)
        t = (s << ftb) | decode_bits(ftb)
        return t if t <= ft_m1
        @error = 1
        ft_m1
      else
        s = decode(ft)
        update(s, s &+ 1_u32, ft)
        s
      end
    end

    def decode_bits(bits : Int32) : UInt32
      return 0_u32 if bits <= 0
      window = @end_window
      available = @nend_bits
      if available < bits
        loop do
          window |= read_byte_from_end.to_u32 << available
          available += RangeCoder::EC_SYM_BITS
          break unless available <= RangeCoder::EC_WINDOW_SIZE - RangeCoder::EC_SYM_BITS
        end
      end
      mask = bits >= 32 ? 0xFFFF_FFFF_u32 : ((1_u32 << bits) &- 1_u32)
      ret = window & mask
      window = bits >= 32 ? 0_u32 : (window >> bits)
      available -= bits
      @end_window = window
      @nend_bits = available
      @nbits_total += bits
      ret
    end

    def laplace_decode(fs : UInt32, decay : Int32) : Int32
      val = 0
      fm = decode_bin(15)
      fl = 0_u32
      if fm >= fs
        val += 1
        fl = fs
        fs = RangeCoder.laplace_get_freq1(fs, decay) &+ RangeCoder::LAPLACE_MINP
        while fs > RangeCoder::LAPLACE_MINP && fm >= fl &+ 2_u32 &* fs
          fs &*= 2_u32
          fl &+= fs
          fs = (((fs &- 2_u32 &* RangeCoder::LAPLACE_MINP).to_u64 * decay.to_u64) >> 15).to_u32
          fs &+= RangeCoder::LAPLACE_MINP
          val += 1
        end
        if fs <= RangeCoder::LAPLACE_MINP
          di = ((fm &- fl) >> (RangeCoder::LAPLACE_LOG_MINP + 1)).to_i32
          val += di
          fl &+= (2 * di).to_u32 &* RangeCoder::LAPLACE_MINP
        end
        if fm < fl &+ fs
          val = -val
        else
          fl &+= fs
        end
      end
      fh = fl &+ fs
      update(fl, fh < 32_768_u32 ? fh : 32_768_u32, 32_768_u32)
      val
    end

    # Aliases matching RFC 6716 naming
    def ec_dec_bit_logp(logp : Int32) : Int32
      decode_bit_logp(logp)
    end

    def ec_dec_icdf(icdf : Indexable(UInt8), ftb : Int32, offset : Int32 = 0) : Int32
      decode_icdf(icdf, ftb, offset)
    end

    def ec_dec_uint(ft : UInt32) : UInt32
      decode_uint(ft)
    end

    def ec_dec_bits(bits : Int32) : UInt32
      decode_bits(bits)
    end

    def ec_laplace_decode(fs : UInt32, decay : Int32) : Int32
      laplace_decode(fs, decay)
    end

    def ec_tell : Int32
      tell
    end

    def ec_tell_frac : UInt32
      tell_frac
    end

    @[AlwaysInline]
    private def read_byte : Int32
      if @offs < @storage
        b = @buf[@offs].to_i32
        @offs &+= 1_u32
        b
      else
        0
      end
    end

    @[AlwaysInline]
    private def read_byte_from_end : Int32
      if @end_offs < @storage
        @end_offs &+= 1_u32
        @buf[@storage &- @end_offs].to_i32
      else
        0
      end
    end

    private def normalize : Nil
      while @rng <= RangeCoder::EC_CODE_BOT
        @nbits_total += RangeCoder::EC_SYM_BITS
        @rng <<= RangeCoder::EC_SYM_BITS
        sym = @rem
        @rem = read_byte
        sym = ((sym << RangeCoder::EC_SYM_BITS) | @rem) >> (RangeCoder::EC_SYM_BITS - RangeCoder::EC_CODE_EXTRA)
        @val = ((@val << RangeCoder::EC_SYM_BITS) &+ (RangeCoder::EC_SYM_MAX & ~sym.to_u32)) & (RangeCoder::EC_CODE_TOP &- 1_u32)
      end
    end
  end

  # RFC 6716 Section 4.1 Range Encoder (class, mutable state).
  class RangeEncoder
    getter storage : UInt32
    getter error : Int32 = 0
    getter rng : UInt32 = RangeCoder::EC_CODE_TOP
    getter val : UInt32 = 0_u32
    getter nbits_total : Int32 = RangeCoder::EC_CODE_BITS + 1

    @buf : Bytes
    @offs : UInt32 = 0_u32
    @end_offs : UInt32 = 0_u32
    @end_window : UInt32 = 0_u32
    @nend_bits : Int32 = 0
    @ext : UInt32 = 0_u32
    @rem : Int32 = -1

    def initialize(size : Int32)
      @buf = Bytes.new(size, 0_u8)
      @storage = size.to_u32
    end

    def initialize(@buf : Bytes)
      @storage = @buf.size.to_u32
    end

    def buffer : Bytes
      @buf[0, @storage.to_i32]
    end

    def range_bytes : UInt32
      @offs
    end

    def tell : Int32
      @nbits_total - RangeCoder.ilog(@rng)
    end

    def tell_frac : UInt32
      nbits = (@nbits_total << RangeCoder::BITRES).to_u32
      l = RangeCoder.ilog(@rng)
      r = @rng >> (l - 16)
      b = (r >> 12) &- 8_u32
      b &+= r > RangeCoder::TELL_FRAC_CORRECTION[b] ? 1_u32 : 0_u32
      l_scaled = ((l << 3).to_u32 &+ b)
      nbits &- l_scaled
    end

    def encode(fl : UInt32, fh : UInt32, ft : UInt32) : Nil
      r = @rng // ft
      if fl > 0_u32
        @val &+= @rng &- (r &* (ft &- fl))
        @rng = r &* (fh &- fl)
      else
        @rng &-= r &* (ft &- fh)
      end
      normalize
    end

    def encode_bin(fl : UInt32, fh : UInt32, bits : Int32) : Nil
      r = @rng >> bits
      total = 1_u32 << bits
      if fl > 0_u32
        @val &+= @rng &- (r &* (total &- fl))
        @rng = r &* (fh &- fl)
      else
        @rng &-= r &* (total &- fh)
      end
      normalize
    end

    def encode_bit_logp(val : Int32, logp : Int32) : Nil
      r = @rng
      l = @val
      s = r >> logp
      r &-= s
      @val = l &+ r if val != 0
      @rng = val != 0 ? s : r
      normalize
    end

    def encode_icdf(s : Int32, icdf : Indexable(UInt8), ftb : Int32, offset : Int32 = 0) : Nil
      r = @rng >> ftb
      if s > 0
        @val &+= @rng &- (r &* icdf[offset + s - 1].to_u32)
        @rng = r &* (icdf[offset + s - 1].to_u32 &- icdf[offset + s].to_u32)
      else
        @rng &-= r &* icdf[offset + s].to_u32
      end
      normalize
    end

    def encode_uint(fl : UInt32, ft : UInt32) : Nil
      return if ft <= 1_u32
      ft_m1 = ft &- 1_u32
      ftb = RangeCoder.ilog(ft_m1)
      if ftb > RangeCoder::EC_UINT_BITS
        ftb -= RangeCoder::EC_UINT_BITS
        ft_hi = (ft_m1 >> ftb) &+ 1_u32
        fl_hi = fl >> ftb
        encode(fl_hi, fl_hi &+ 1_u32, ft_hi)
        encode_bits(fl & ((1_u32 << ftb) &- 1_u32), ftb)
      else
        encode(fl, fl &+ 1_u32, ft)
      end
    end

    def encode_bits(fl : UInt32, bits : Int32) : Nil
      return if bits <= 0
      window = @end_window
      used = @nend_bits
      if used + bits > RangeCoder::EC_WINDOW_SIZE
        loop do
          @error |= write_byte_at_end(window & RangeCoder::EC_SYM_MAX)
          window >>= RangeCoder::EC_SYM_BITS
          used -= RangeCoder::EC_SYM_BITS
          break unless used >= RangeCoder::EC_SYM_BITS
        end
      end
      window |= fl << used
      used += bits
      @end_window = window
      @nend_bits = used
      @nbits_total += bits
    end

    # Encodes a Laplace-distributed integer and returns the (possibly clamped) value encoded.
    def laplace_encode(value : Int32, fs : UInt32, decay : Int32) : Int32
      fl = 0_u32
      val = value
      out_val = value
      if val != 0
        s = val < 0 ? -1 : 0
        val = (val + s) ^ s
        fl = fs
        fs = RangeCoder.laplace_get_freq1(fs, decay)
        i = 1
        while fs > 0_u32 && i < val
          fs &*= 2_u32
          fl &+= fs &+ 2_u32 &* RangeCoder::LAPLACE_MINP
          fs = ((fs.to_u64 * decay.to_u64) >> 15).to_u32
          i += 1
        end
        if fs == 0_u32
          ndi_max = ((32_768_u32 &- fl &+ RangeCoder::LAPLACE_MINP &- 1_u32) >> RangeCoder::LAPLACE_LOG_MINP).to_i32
          ndi_max = (ndi_max - s) >> 1
          di = Math.min(val - i, ndi_max - 1)
          fl &+= (2 * di + 1 + s).to_u32 &* RangeCoder::LAPLACE_MINP
          rem = 32_768_u32 &- fl
          fs = RangeCoder::LAPLACE_MINP < rem ? RangeCoder::LAPLACE_MINP : rem
          out_val = (i + di + s) ^ s
        else
          fs &+= RangeCoder::LAPLACE_MINP
          fl &+= fs if s == 0
        end
      end
      encode_bin(fl, fl &+ fs, 15)
      out_val
    end

    def shrink(size : Int32) : Nil
      new_size = size.to_u32
      return if new_size >= @storage
      raise Error.new("RangeEncoder shrink target too small") if @offs &+ @end_offs > new_size
      if @end_offs > 0_u32
        src_start = (@storage &- @end_offs).to_i32
        dst_start = (new_size &- @end_offs).to_i32
        (@buf + dst_start).move_from((@buf + src_start).to_unsafe, @end_offs.to_i32)
      end
      @storage = new_size
    end

    def finish : Bytes
      l = RangeCoder::EC_CODE_BITS - RangeCoder.ilog(@rng)
      msk = (RangeCoder::EC_CODE_TOP &- 1_u32) >> l
      end_val = (@val &+ msk) & ~msk
      if (end_val | msk) >= (@val &+ @rng)
        l += 1
        msk >>= 1
        end_val = (@val &+ msk) & ~msk
      end
      while l > 0
        carry_out((end_val >> RangeCoder::EC_CODE_SHIFT).to_i32)
        end_val = (end_val << RangeCoder::EC_SYM_BITS) & (RangeCoder::EC_CODE_TOP &- 1_u32)
        l -= RangeCoder::EC_SYM_BITS
      end
      carry_out(0) if @rem >= 0 || @ext > 0_u32

      window = @end_window
      used = @nend_bits
      while used >= RangeCoder::EC_SYM_BITS
        @error |= write_byte_at_end(window & RangeCoder::EC_SYM_MAX)
        window >>= RangeCoder::EC_SYM_BITS
        used -= RangeCoder::EC_SYM_BITS
      end

      if @error == 0
        clear_len = (@storage &- @offs &- @end_offs).to_i32
        @buf[@offs.to_i32, clear_len].fill(0_u8) if clear_len > 0
        if used > 0
          if @end_offs >= @storage
            @error = -1
          else
            l_neg = -l
            if @offs &+ @end_offs >= @storage && l_neg < used
              window &= (1_u32 << l_neg) &- 1_u32
              @error = -1
            end
            idx = (@storage &- @end_offs &- 1_u32).to_i32
            @buf[idx] |= window.to_u8
          end
        end
      end

      @buf[0, @storage.to_i32]
    end

    # Aliases matching RFC 6716 naming
    def ec_enc_bit_logp(val : Int32, logp : Int32) : Nil
      encode_bit_logp(val, logp)
    end

    def ec_enc_icdf(s : Int32, icdf : Indexable(UInt8), ftb : Int32, offset : Int32 = 0) : Nil
      encode_icdf(s, icdf, ftb, offset)
    end

    def ec_enc_uint(fl : UInt32, ft : UInt32) : Nil
      encode_uint(fl, ft)
    end

    def ec_enc_bits(fl : UInt32, bits : Int32) : Nil
      encode_bits(fl, bits)
    end

    def ec_laplace_encode(value : Int32, fs : UInt32, decay : Int32) : Int32
      laplace_encode(value, fs, decay)
    end

    def ec_tell : Int32
      tell
    end

    def ec_tell_frac : UInt32
      tell_frac
    end

    private def write_byte(value : UInt32) : Int32
      return -1 if @offs &+ @end_offs >= @storage
      @buf[@offs] = value.to_u8
      @offs &+= 1_u32
      0
    end

    private def write_byte_at_end(value : UInt32) : Int32
      return -1 if @offs &+ @end_offs >= @storage
      @end_offs &+= 1_u32
      @buf[@storage &- @end_offs] = value.to_u8
      0
    end

    private def carry_out(c : Int32) : Nil
      if c != RangeCoder::EC_SYM_MAX.to_i32
        carry = c >> RangeCoder::EC_SYM_BITS
        @error |= write_byte((@rem + carry).to_u32) if @rem >= 0
        if @ext > 0_u32
          sym = (RangeCoder::EC_SYM_MAX &+ carry.to_u32) & RangeCoder::EC_SYM_MAX
          while @ext > 0_u32
            @error |= write_byte(sym)
            @ext &-= 1_u32
          end
        end
        @rem = c & RangeCoder::EC_SYM_MAX.to_i32
      else
        @ext &+= 1_u32
      end
    end

    private def normalize : Nil
      while @rng <= RangeCoder::EC_CODE_BOT
        carry_out((@val >> RangeCoder::EC_CODE_SHIFT).to_i32)
        @val = (@val << RangeCoder::EC_SYM_BITS) & (RangeCoder::EC_CODE_TOP &- 1_u32)
        @rng <<= RangeCoder::EC_SYM_BITS
        @nbits_total += RangeCoder::EC_SYM_BITS
      end
    end
  end
end

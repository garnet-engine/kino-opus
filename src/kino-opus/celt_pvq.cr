module Kino::Opus
  # Exact RFC 6716 Section 4.3.3 & 4.3.4 CELT bit allocation, CWRS, PVQ,
  # stereo splitting/merging, Hadamard time-frequency transforms, and anti-collapse.
  module CeltPVQ
    EPSILON     =                  1e-15
    SQRT_HALF   = 0.70710678118654752440
    INV_32768   = 1.0 / 32768.0
    TWO_OVER_PI = 0.63661977236758134308

    @[AlwaysInline]
    def self.celt_lcg_rand(seed : UInt32) : UInt32
      1_664_525_u32 &* seed &+ 1_013_904_223_u32
    end

    @[AlwaysInline]
    def self.frac_mul16(a : Int32, b : Int32) : Int32
      (16_384 + a.to_i16.to_i32 * b.to_i16.to_i32) >> 15
    end

    def self.bitexact_cos(x : Int32) : Int32
      tmp = (4096 + x * x) >> 13
      x2 = tmp
      x2 = (32_767 - x2) + frac_mul16(x2, -7651 + frac_mul16(x2, 8277 + frac_mul16(-626, x2)))
      1 + x2
    end

    def self.bitexact_log2tan(isin : Int32, icos : Int32) : Int32
      lc = RangeCoder.ilog(icos.to_u32)
      ls = RangeCoder.ilog(isin.to_u32)
      icos_s = icos << (15 - lc)
      isin_s = isin << (15 - ls)
      ((ls - lc) << 11) +
        frac_mul16(isin_s, frac_mul16(isin_s, -2597) + 7932) -
        frac_mul16(icos_s, frac_mul16(icos_s, -2597) + 7932)
    end

    def self.isqrt32(val : UInt32) : UInt32
      return 0_u32 if val == 0_u32
      g = 0_u32
      bshift = (RangeCoder.ilog(val) - 1) >> 1
      b = 1_u32 << bshift
      loop do
        t = (((g << 1) &+ b) << bshift)
        if t <= val
          g &+= b
          val &-= t
        end
        b >>= 1
        bshift -= 1
        break if bshift < 0
      end
      g
    end

    @[AlwaysInline]
    def self.get_pulses(i : Int32) : Int32
      i < 8 ? i : ((8 + (i & 7)) << ((i >> 3) - 1))
    end

    def self.bits2pulses(band : Int32, lm : Int32, bits : Int32) : Int32
      cache_idx = CeltTables::CACHE_INDEX50[(lm + 1) * CeltTables::NB_EBANDS + band]
      lo = 0
      hi = CeltTables::CACHE_BITS50[cache_idx].to_i32
      target = bits - 1
      CeltTables::LOG_MAX_PSEUDO.times do
        mid = (lo + hi + 1) >> 1
        if CeltTables::CACHE_BITS50[cache_idx + mid].to_i32 >= target
          hi = mid
        else
          lo = mid
        end
      end
      lo_val = lo == 0 ? -1 : CeltTables::CACHE_BITS50[cache_idx + lo].to_i32
      hi_val = CeltTables::CACHE_BITS50[cache_idx + hi].to_i32
      (target - lo_val <= hi_val - target) ? lo : hi
    end

    @[AlwaysInline]
    def self.pulses2bits(band : Int32, lm : Int32, pulses : Int32) : Int32
      return 0 if pulses == 0
      cache_idx = CeltTables::CACHE_INDEX50[(lm + 1) * CeltTables::NB_EBANDS + band]
      CeltTables::CACHE_BITS50[cache_idx + pulses].to_i32 + 1
    end

    def self.init_caps(cap : Slice(Int32), lm : Int32, channels : Int32) : Nil
      nb = CeltTables::NB_EBANDS
      ebands = CeltTables::EBAND5MS
      caps_base = nb * (2 * lm + channels - 1)
      nb.times do |i|
        n = (ebands[i + 1] - ebands[i]) << lm
        cap[i] = ((CeltTables::CACHE_CAPS50[caps_base + i] + 64) * channels * n) >> 2
      end
    end

    # RFC 6716 Section 4.3.3 `compute_allocation` (works for both decode and encode).
    # Returns `{coded_bands, balance, intensity, dual_stereo}`.
    def self.compute_allocation(
      start_band : Int32,
      end_band : Int32,
      offsets : Slice(Int32),
      cap : Slice(Int32),
      alloc_trim : Int32,
      intensity : Int32,
      dual_stereo : Int32,
      total : Int32,
      pulses : Slice(Int32),
      ebits : Slice(Int32),
      fine_priority : Slice(Int32),
      channels : Int32,
      lm : Int32,
      dec : RangeDecoder?,
      enc : RangeEncoder?,
      prev : Int32 = 0,
      signal_bandwidth : Int32 = 20,
    ) : {Int32, Int32, Int32, Int32}
      nb = CeltTables::NB_EBANDS
      ebands = CeltTables::EBAND5MS
      bitres = CeltTables::BITRES
      total = Math.max(total, 0)
      skip_start = start_band

      skip_rsv = total >= (1 << bitres) ? (1 << bitres) : 0
      total -= skip_rsv

      intensity_rsv = 0
      dual_stereo_rsv = 0
      if channels == 2
        intensity_rsv = CeltTables::LOG2_FRAC_TABLE[end_band - start_band]
        if intensity_rsv > total
          intensity_rsv = 0
        else
          total -= intensity_rsv
          dual_stereo_rsv = total >= (1 << bitres) ? (1 << bitres) : 0
          total -= dual_stereo_rsv
        end
      end

      bits1 = StaticArray(Int32, 21).new(0)
      bits2 = StaticArray(Int32, 21).new(0)
      thresh = StaticArray(Int32, 21).new(0)
      trim_offset = StaticArray(Int32, 21).new(0)

      (start_band...end_band).each do |j|
        width = ebands[j + 1] - ebands[j]
        thresh[j] = Math.max(channels << bitres, (3 * width << lm << bitres) >> 4)
        trim_offset[j] = (channels * width * (alloc_trim - 5 - lm) * (end_band - j - 1) * (1 << (lm + bitres))) >> 6
        if (width << lm) == 1
          trim_offset[j] -= channels << bitres
        end
      end

      lo = 1
      hi = CeltTables::NB_ALLOC_VECTORS - 1
      while lo <= hi
        done = false
        psum = 0
        mid = (lo + hi) >> 1
        j = end_band - 1
        while j >= start_band
          n = ebands[j + 1] - ebands[j]
          bitsj = (channels * n * CeltTables::BAND_ALLOCATION[mid * nb + j] << lm) >> 2
          bitsj = Math.max(0, bitsj + trim_offset[j]) if bitsj > 0
          bitsj += offsets[j]
          if bitsj >= thresh[j] || done
            done = true
            psum += Math.min(bitsj, cap[j])
          elsif bitsj >= (channels << bitres)
            psum += channels << bitres
          end
          j -= 1
        end
        if psum > total
          hi = mid - 1
        else
          lo = mid + 1
        end
      end
      hi = lo
      lo -= 1

      (start_band...end_band).each do |band_idx|
        n = ebands[band_idx + 1] - ebands[band_idx]
        bits1j = (channels * n * CeltTables::BAND_ALLOCATION[lo * nb + band_idx] << lm) >> 2
        bits2j = hi >= CeltTables::NB_ALLOC_VECTORS ? cap[band_idx] : ((channels * n * CeltTables::BAND_ALLOCATION[hi * nb + band_idx] << lm) >> 2)
        bits1j = Math.max(0, bits1j + trim_offset[band_idx]) if bits1j > 0
        bits2j = Math.max(0, bits2j + trim_offset[band_idx]) if bits2j > 0
        bits1j += offsets[band_idx] if lo > 0
        bits2j += offsets[band_idx]
        skip_start = band_idx if offsets[band_idx] > 0
        bits2j = Math.max(0, bits2j - bits1j)
        bits1[band_idx] = bits1j
        bits2[band_idx] = bits2j
      end

      interp_bits2pulses(
        start_band, end_band, skip_start,
        bits1.to_slice, bits2.to_slice, thresh.to_slice, cap,
        total, skip_rsv, intensity, intensity_rsv, dual_stereo, dual_stereo_rsv,
        pulses, ebits, fine_priority, channels, lm, dec, enc, prev, signal_bandwidth,
      )
    end

    private def self.interp_bits2pulses(
      start_band : Int32,
      end_band : Int32,
      skip_start : Int32,
      bits1 : Slice(Int32),
      bits2 : Slice(Int32),
      thresh : Slice(Int32),
      cap : Slice(Int32),
      total : Int32,
      skip_rsv : Int32,
      intensity : Int32,
      intensity_rsv : Int32,
      dual_stereo : Int32,
      dual_stereo_rsv : Int32,
      bits : Slice(Int32),
      ebits : Slice(Int32),
      fine_priority : Slice(Int32),
      channels : Int32,
      lm : Int32,
      dec : RangeDecoder?,
      enc : RangeEncoder?,
      prev : Int32,
      signal_bandwidth : Int32,
    ) : {Int32, Int32, Int32, Int32}
      ebands = CeltTables::EBAND5MS
      bitres = CeltTables::BITRES
      alloc_floor = channels << bitres
      stereo = channels > 1 ? 1 : 0
      log_m = lm << bitres

      lo = 0
      hi = 1 << CeltTables::ALLOC_STEPS
      CeltTables::ALLOC_STEPS.times do
        mid = (lo + hi) >> 1
        psum = 0
        done = false
        j = end_band - 1
        while j >= start_band
          tmp = bits1[j] + ((mid * bits2[j]) >> CeltTables::ALLOC_STEPS)
          if tmp >= thresh[j] || done
            done = true
            psum += Math.min(tmp, cap[j])
          elsif tmp >= alloc_floor
            psum += alloc_floor
          end
          j -= 1
        end
        if psum > total
          hi = mid
        else
          lo = mid
        end
      end

      psum = 0
      done = false
      j = end_band - 1
      while j >= start_band
        tmp = bits1[j] + ((lo * bits2[j]) >> CeltTables::ALLOC_STEPS)
        if tmp < thresh[j] && !done
          tmp = tmp >= alloc_floor ? alloc_floor : 0
        else
          done = true
        end
        tmp = Math.min(tmp, cap[j])
        bits[j] = tmp
        psum += tmp
        j -= 1
      end

      coded_bands = end_band
      loop do
        j = coded_bands - 1
        if j <= skip_start
          total += skip_rsv
          break
        end
        left = total - psum
        percoeff = left.tdiv(ebands[coded_bands] - ebands[start_band])
        left -= (ebands[coded_bands] - ebands[start_band]) * percoeff
        rem = Math.max(left - (ebands[j] - ebands[start_band]), 0)
        band_width = ebands[coded_bands] - ebands[j]
        band_bits = bits[j] + percoeff * band_width + rem

        if band_bits >= Math.max(thresh[j], alloc_floor + (1 << bitres))
          if enc
            depth_threshold = coded_bands > 17 ? (j < prev ? 7 : 9) : 0
            if coded_bands <= start_band + 2 ||
               (band_bits > ((depth_threshold * band_width << lm << bitres) >> 4) && j <= signal_bandwidth)
              enc.encode_bit_logp(1, 1)
              break
            end
            enc.encode_bit_logp(0, 1)
          elsif dec
            break if dec.decode_bit_logp(1) != 0
          end
          psum += 1 << bitres
          band_bits -= 1 << bitres
        end

        psum -= bits[j] + intensity_rsv
        intensity_rsv = CeltTables::LOG2_FRAC_TABLE[j - start_band] if intensity_rsv > 0
        psum += intensity_rsv
        if band_bits >= alloc_floor
          psum += alloc_floor
          bits[j] = alloc_floor
        else
          bits[j] = 0
        end
        coded_bands -= 1
      end

      if intensity_rsv > 0
        if enc
          intensity = Math.min(intensity, coded_bands)
          enc.encode_uint((intensity - start_band).to_u32, (coded_bands + 1 - start_band).to_u32)
        elsif dec
          intensity = start_band + dec.decode_uint((coded_bands + 1 - start_band).to_u32).to_i32
        end
      else
        intensity = 0
      end

      if intensity <= start_band
        total += dual_stereo_rsv
        dual_stereo_rsv = 0
      end

      if dual_stereo_rsv > 0
        if enc
          enc.encode_bit_logp(dual_stereo, 1)
        elsif dec
          dual_stereo = dec.decode_bit_logp(1)
        end
      else
        dual_stereo = 0
      end

      left = total - psum
      percoeff = left.tdiv(ebands[coded_bands] - ebands[start_band])
      left -= (ebands[coded_bands] - ebands[start_band]) * percoeff
      (start_band...coded_bands).each do |band_idx|
        bits[band_idx] += percoeff * (ebands[band_idx + 1] - ebands[band_idx])
      end
      (start_band...coded_bands).each do |band_idx|
        tmp = Math.min(left, ebands[band_idx + 1] - ebands[band_idx])
        bits[band_idx] += tmp
        left -= tmp
      end

      balance = 0
      (start_band...coded_bands).each do |band_idx|
        n0 = ebands[band_idx + 1] - ebands[band_idx]
        n = n0 << lm
        bit = bits[band_idx] + balance

        if n > 1
          excess = Math.max(bit - cap[band_idx], 0)
          bits[band_idx] = bit - excess

          extra_dof = (channels == 2 && n > 2 && dual_stereo == 0 && band_idx < intensity) ? 1 : 0
          den = channels * n + extra_dof
          nc_log_n = den * (CeltTables::LOGN400[band_idx] + log_m)
          offset = (nc_log_n >> 1) - den * CeltTables::FINE_OFFSET
          offset += (den << bitres) >> 2 if n == 2

          if bits[band_idx] + offset < (den * 2 << bitres)
            offset += nc_log_n >> 2
          elsif bits[band_idx] + offset < (den * 3 << bitres)
            offset += nc_log_n >> 3
          end

          eb = Math.max(0, bits[band_idx] + offset + (den << (bitres - 1)))
          eb = eb.tdiv(den) >> bitres
          if channels * eb > (bits[band_idx] >> bitres)
            eb = bits[band_idx] >> stereo >> bitres
          end
          eb = Math.min(eb, CeltTables::MAX_FINE_BITS)
          ebits[band_idx] = eb
          fine_priority[band_idx] = (eb * (den << bitres) >= bits[band_idx] + offset) ? 1 : 0
          bits[band_idx] -= (channels * eb) << bitres
        else
          excess = Math.max(0, bit - (channels << bitres))
          bits[band_idx] = bit - excess
          ebits[band_idx] = 0
          fine_priority[band_idx] = 1
        end

        if excess > 0
          extra_fine = Math.min(excess >> (stereo + bitres), CeltTables::MAX_FINE_BITS - ebits[band_idx])
          ebits[band_idx] += extra_fine
          extra_bits = (extra_fine * channels) << bitres
          fine_priority[band_idx] = (extra_bits >= excess - balance) ? 1 : 0
          excess -= extra_bits
        end
        balance = excess
      end

      (coded_bands...end_band).each do |band_idx|
        ebits[band_idx] = bits[band_idx] >> stereo >> bitres
        bits[band_idx] = 0
        fine_priority[band_idx] = ebits[band_idx] < 1 ? 1 : 0
      end

      {coded_bands, balance, intensity, dual_stereo}
    end

    # --- CWRS Combinatorial Pulse Coding (RFC 6716 Section 4.3.4.2) ---

    @[AlwaysInline]
    private def self.unext(u : Slice(UInt32), len : Int32, ui0 : UInt32) : Nil
      j = 1
      while j < len
        ui1 = u[j] &+ u[j - 1] &+ ui0
        u[j - 1] = ui0
        ui0 = ui1
        j += 1
      end
      u[j - 1] = ui0
    end

    @[AlwaysInline]
    private def self.uprev(u : Slice(UInt32), n : Int32, ui0 : UInt32) : Nil
      j = 1
      while j < n
        ui1 = u[j] &- u[j - 1] &- ui0
        u[j - 1] = ui0
        ui0 = ui1
        j += 1
      end
      u[j - 1] = ui0
    end

    def self.ncwrs_urow(n : Int32, k : Int32, u : Slice(UInt32)) : UInt32
      len = k + 2
      u[0] = 0_u32
      u[1] = 1_u32
      idx = 2
      while idx < len
        u[idx] = ((idx << 1) - 1).to_u32
        idx += 1
      end
      row = 2
      while row < n
        unext(u + 1, k + 1, 1_u32)
        row += 1
      end
      u[k] &+ u[k + 1]
    end

    def self.decode_pulses(iy : Slice(Int32), n : Int32, k : Int32, dec : RangeDecoder) : Int32
      u = Slice(UInt32).new(k + 2, 0_u32)
      nc = ncwrs_urow(n, k, u)
      idx = dec.decode_uint(nc)
      yy = 0
      kk = k
      n.times do |j|
        p = u[kk + 1]
        s = idx >= p ? -1 : 0
        idx &-= (p & s.to_u32!)
        yj = kk
        p = u[kk]
        while p > idx
          kk -= 1
          p = u[kk]
        end
        idx &-= p
        yj -= kk
        val = (yj + s) ^ s
        iy[j] = val
        yy += val * val
        uprev(u, kk + 2, 0_u32)
      end
      yy
    end

    def self.encode_pulses(iy : Slice(Int32), n : Int32, k : Int32, enc : RangeEncoder) : Nil
      u = Slice(UInt32).new(k + 2, 0_u32)
      u[0] = 0_u32
      (1..(k + 1)).each { |m| u[m] = ((m << 1) - 1).to_u32 }

      last = iy[n - 1]
      kk = last.abs
      idx = last < 0 ? 1_u32 : 0_u32

      j = n - 2
      idx &+= u[kk]
      kk += iy[j].abs
      idx &+= u[kk + 1] if iy[j] < 0

      while j > 0
        j -= 1
        unext(u, k + 2, 0_u32)
        idx &+= u[kk]
        kk += iy[j].abs
        idx &+= u[kk + 1] if iy[j] < 0
      end
      nc = u[kk] &+ u[kk + 1]
      enc.encode_uint(idx, nc)
    end

    # --- PVQ Spreading Rotation & Normalization ---

    def self.exp_rotation1(x : Slice(Float64), offset : Int32, len : Int32, stride : Int32, c : Float64, s : Float64) : Nil
      ms = -s
      i = 0
      limit = len - stride
      while i < limit
        x1 = x[offset + i]
        x2 = x[offset + i + stride]
        x[offset + i + stride] = c * x2 + s * x1
        x[offset + i] = c * x1 + ms * x2
        i += 1
      end
      i = len - 2 * stride - 1
      while i >= 0
        x1 = x[offset + i]
        x2 = x[offset + i + stride]
        x[offset + i + stride] = c * x2 + s * x1
        x[offset + i] = c * x1 + ms * x2
        i -= 1
      end
    end

    def self.exp_rotation(x : Slice(Float64), offset : Int32, len : Int32, dir : Int32, stride : Int32, k : Int32, spread : Int32) : Nil
      return if 2 * k >= len || spread == CeltTables::SPREAD_NONE
      factor = CeltTables::SPREAD_FACTOR[spread - 1]
      gain = len.to_f64 / (len + factor * k).to_f64
      theta = 0.5 * gain * gain
      c = Math.cos(0.5 * Math::PI * theta)
      s = Math.cos(0.5 * Math::PI * (1.0 - theta))

      stride2 = 0
      if len >= 8 * stride
        stride2 = 1
        while (stride2 * stride2 + stride2) * stride + (stride >> 2) < len
          stride2 += 1
        end
      end

      sub_len = len.tdiv(stride)
      stride.times do |i|
        sub_off = offset + i * sub_len
        if dir < 0
          exp_rotation1(x, sub_off, sub_len, stride2, s, c) if stride2 > 0
          exp_rotation1(x, sub_off, sub_len, 1, c, s)
        else
          exp_rotation1(x, sub_off, sub_len, 1, c, -s)
          exp_rotation1(x, sub_off, sub_len, stride2, s, -c) if stride2 > 0
        end
      end
    end

    def self.normalise_residual(iy : Slice(Int32), x : Slice(Float64), offset : Int32, n : Int32, ryy : Int32, gain : Float64) : Nil
      g = gain / Math.sqrt(ryy.to_f64)
      n.times { |i| x[offset + i] = g * iy[i].to_f64 }
    end

    def self.renormalise_vector(x : Slice(Float64), offset : Int32, n : Int32, gain : Float64) : Nil
      e = EPSILON
      n.times do |i|
        v = x[offset + i]
        e += v * v
      end
      g = gain / Math.sqrt(e)
      n.times { |i| x[offset + i] *= g }
    end

    def self.extract_collapse_mask(iy : Slice(Int32), n : Int32, b_blocks : Int32) : UInt32
      return 1_u32 if b_blocks <= 1
      n0 = n.tdiv(b_blocks)
      mask = 0_u32
      b_blocks.times do |i|
        tmp = 0
        n0.times { |j| tmp |= iy[i * n0 + j] }
        mask |= (1_u32 << i) if tmp != 0
      end
      mask
    end

    def self.alg_unquant(
      x : Slice(Float64),
      offset : Int32,
      n : Int32,
      k : Int32,
      spread : Int32,
      b_blocks : Int32,
      dec : RangeDecoder,
      gain : Float64,
    ) : UInt32
      iy = Slice(Int32).new(n, 0)
      ryy = decode_pulses(iy, n, k, dec)
      normalise_residual(iy, x, offset, n, ryy, gain)
      exp_rotation(x, offset, n, -1, b_blocks, k, spread)
      extract_collapse_mask(iy, n, b_blocks)
    end

    def self.pvq_search(x : Slice(Float64), offset : Int32, iy : Slice(Int32), k : Int32, n : Int32) : Int32
      y = Slice(Float64).new(n, 0.0)
      signx = Slice(Int32).new(n, 0)
      ax = Slice(Float64).new(n, 0.0)

      n.times do |j|
        v = x[offset + j]
        signx[j] = v < 0.0 ? 1 : 0
        ax[j] = v.abs
        iy[j] = 0
      end

      xy = 0.0
      yy = 0.0
      pulses_left = k

      if k > (n >> 1)
        sum = 0.0
        n.times { |j| sum += ax[j] }
        unless sum > EPSILON && sum < 64.0
          ax.fill(0.0)
          ax[0] = 1.0
          sum = 1.0
        end
        rcp = (k.to_f64 + 0.8) / sum
        n.times do |j|
          p = (rcp * ax[j]).floor.to_i32
          iy[j] = p
          yp = p.to_f64
          yy += yp * yp
          xy += ax[j] * yp
          y[j] = yp * 2.0
          pulses_left -= p
        end
      end

      if pulses_left > n + 3
        tmp = pulses_left.to_f64
        yy += tmp * tmp + tmp * y[0]
        iy[0] += pulses_left
        pulses_left = 0
      end

      pulses_left.times do
        best_id = 0
        yy += 1.0
        rxy0 = xy + ax[0]
        rxy0 = rxy0 * rxy0
        best_den = yy + y[0]
        best_num = rxy0

        (1...n).each do |j|
          rxy = xy + ax[j]
          rxy = rxy * rxy
          ryy = yy + y[j]
          if best_den * rxy > ryy * best_num
            best_den = ryy
            best_num = rxy
            best_id = j
          end
        end

        xy += ax[best_id]
        yy += y[best_id]
        y[best_id] += 2.0
        iy[best_id] += 1
      end

      ryy_int = 0
      n.times do |j|
        val = signx[j] != 0 ? -iy[j] : iy[j]
        iy[j] = val
        ryy_int += val * val
      end
      ryy_int
    end

    def self.alg_quant(
      x : Slice(Float64),
      offset : Int32,
      n : Int32,
      k : Int32,
      spread : Int32,
      b_blocks : Int32,
      enc : RangeEncoder,
      gain : Float64,
      resynth : Bool = true,
    ) : UInt32
      iy = Slice(Int32).new(n, 0)
      exp_rotation(x, offset, n, 1, b_blocks, k, spread)
      ryy = pvq_search(x, offset, iy, k, n)
      encode_pulses(iy, n, k, enc)
      if resynth
        normalise_residual(iy, x, offset, n, ryy, gain)
        exp_rotation(x, offset, n, -1, b_blocks, k, spread)
      end
      extract_collapse_mask(iy, n, b_blocks)
    end

    # --- Stereo & Time-Frequency Transforms ---

    def self.stereo_itheta(x : Slice(Float64), x_off : Int32, y : Slice(Float64), y_off : Int32, stereo : Bool, n : Int32) : Int32
      emid = EPSILON
      eside = EPSILON
      if stereo
        n.times do |i|
          xv = x[x_off + i]
          yv = y[y_off + i]
          m = xv + yv
          s = xv - yv
          emid += m * m
          eside += s * s
        end
      else
        n.times do |i|
          xv = x[x_off + i]
          yv = y[y_off + i]
          emid += xv * xv
          eside += yv * yv
        end
      end
      mid = Math.sqrt(emid)
      side = Math.sqrt(eside)
      (0.5 + 16_384.0 * TWO_OVER_PI * Math.atan2(side, mid)).floor.to_i32
    end

    def self.intensity_stereo(
      x : Slice(Float64),
      x_off : Int32,
      y : Slice(Float64),
      y_off : Int32,
      band_e : Slice(Float64),
      band_id : Int32,
      n : Int32,
    ) : Nil
      left = band_e[band_id]
      right = band_e[band_id + CeltTables::NB_EBANDS]
      norm = EPSILON + Math.sqrt(EPSILON + left * left + right * right)
      a1 = left / norm
      a2 = right / norm
      n.times do |j|
        x[x_off + j] = a1 * x[x_off + j] + a2 * y[y_off + j]
      end
    end

    def self.stereo_split(x : Slice(Float64), x_off : Int32, y : Slice(Float64), y_off : Int32, n : Int32) : Nil
      n.times do |j|
        l = SQRT_HALF * x[x_off + j]
        r = SQRT_HALF * y[y_off + j]
        x[x_off + j] = l + r
        y[y_off + j] = r - l
      end
    end

    def self.stereo_merge(x : Slice(Float64), x_off : Int32, y : Slice(Float64), y_off : Int32, mid : Float64, n : Int32) : Nil
      xp = 0.0
      side = 0.0
      n.times do |j|
        xv = x[x_off + j]
        yv = y[y_off + j]
        xp += yv * xv
        side += yv * yv
      end
      xp *= mid
      mid2 = mid * mid
      el = mid2 + side - 2.0 * xp
      er = mid2 + side + 2.0 * xp
      if er < 6e-4 || el < 6e-4
        n.times { |j| y[y_off + j] = x[x_off + j] }
        return
      end
      lgain = 1.0 / Math.sqrt(el)
      rgain = 1.0 / Math.sqrt(er)
      n.times do |j|
        l = mid * x[x_off + j]
        r = y[y_off + j]
        x[x_off + j] = lgain * (l - r)
        y[y_off + j] = rgain * (l + r)
      end
    end

    def self.haar1(x : Slice(Float64), offset : Int32, n0 : Int32, stride : Int32) : Nil
      half = n0 >> 1
      stride.times do |i|
        half.times do |j|
          idx1 = offset + stride * 2 * j + i
          idx2 = offset + stride * (2 * j + 1) + i
          t1 = SQRT_HALF * x[idx1]
          t2 = SQRT_HALF * x[idx2]
          x[idx1] = t1 + t2
          x[idx2] = t1 - t2
        end
      end
    end

    def self.deinterleave_hadamard(x : Slice(Float64), offset : Int32, n0 : Int32, stride : Int32, hadamard : Bool) : Nil
      n = n0 * stride
      tmp = Slice(Float64).new(n, 0.0)
      if hadamard
        ord_base = stride - 2
        stride.times do |i|
          ord = CeltTables::ORDERY_TABLE[ord_base + i]
          n0.times { |j| tmp[ord * n0 + j] = x[offset + j * stride + i] }
        end
      else
        stride.times do |i|
          n0.times { |j| tmp[i * n0 + j] = x[offset + j * stride + i] }
        end
      end
      n.times { |k| x[offset + k] = tmp[k] }
    end

    def self.interleave_hadamard(x : Slice(Float64), offset : Int32, n0 : Int32, stride : Int32, hadamard : Bool) : Nil
      n = n0 * stride
      tmp = Slice(Float64).new(n, 0.0)
      if hadamard
        ord_base = stride - 2
        stride.times do |i|
          ord = CeltTables::ORDERY_TABLE[ord_base + i]
          n0.times { |j| tmp[j * stride + i] = x[offset + ord * n0 + j] }
        end
      else
        stride.times do |i|
          n0.times { |j| tmp[j * stride + i] = x[offset + i * n0 + j] }
        end
      end
      n.times { |k| x[offset + k] = tmp[k] }
    end

    # --- Band Context and Recursive Quantization/Dequantization ---

    class BandCtx
      property? encode : Bool
      property? resynth : Bool
      property band : Int32 = 0
      property intensity : Int32
      property spread : Int32
      property tf_change : Int32 = 0
      property dec : RangeDecoder?
      property enc : RangeEncoder?
      property remaining_bits : Int32 = 0
      property band_e : Slice(Float64)?
      property seed : UInt32
      property? disable_inv : Bool
      property? avoid_split_noise : Bool

      def initialize(
        @encode : Bool,
        @resynth : Bool,
        @intensity : Int32,
        @spread : Int32,
        @dec : RangeDecoder?,
        @enc : RangeEncoder?,
        @band_e : Slice(Float64)?,
        @seed : UInt32,
        @disable_inv : Bool,
        @avoid_split_noise : Bool,
      )
      end

      def tell_frac : Int32
        if e = @enc
          e.tell_frac.to_i32
        elsif d = @dec
          d.tell_frac.to_i32
        else
          0
        end
      end
    end

    struct SplitCtx
      getter inv : Int32
      getter imid : Int32
      getter iside : Int32
      getter delta : Int32
      getter itheta : Int32
      getter qalloc : Int32

      def initialize(@inv, @imid, @iside, @delta, @itheta, @qalloc)
      end
    end

    def self.compute_qn(n : Int32, b : Int32, offset : Int32, pulse_cap : Int32, stereo : Bool) : Int32
      bitres = CeltTables::BITRES
      n2 = 2 * n - 1
      n2 -= 1 if stereo && n == 2
      qb = (b + n2 * offset).tdiv(n2)
      qb = Math.min(b - pulse_cap - (4 << bitres), qb)
      qb = Math.min(8 << bitres, qb)
      if qb < (1 << (bitres - 1))
        1
      else
        qn = CeltTables::EXP2_TABLE8[qb & 0x7] >> (14 - (qb >> bitres))
        ((qn + 1) >> 1) << 1
      end
    end

    def self.compute_theta(
      ctx : BandCtx,
      x : Slice(Float64),
      x_off : Int32,
      y : Slice(Float64),
      y_off : Int32,
      n : Int32,
      b : Int32,
      b_blocks : Int32,
      b0 : Int32,
      lm : Int32,
      stereo : Bool,
      fill : Int32,
    ) : {SplitCtx, Int32, Int32}
      bitres = CeltTables::BITRES
      i = ctx.band
      pulse_cap = CeltTables::LOGN400[i] + (lm << bitres)
      offset = (pulse_cap >> 1) - ((stereo && n == 2) ? CeltTables::QTHETA_OFFSET_2PHASE : CeltTables::QTHETA_OFFSET)
      qn = compute_qn(n, b, offset, pulse_cap, stereo)
      qn = 1 if stereo && i >= ctx.intensity

      itheta = ctx.encode? ? stereo_itheta(x, x_off, y, y_off, stereo, n) : 0
      tell = ctx.tell_frac
      inv = 0

      if qn != 1
        if ctx.encode?
          itheta = (itheta * qn + 8192) >> 14
          if !stereo && ctx.avoid_split_noise? && itheta > 0 && itheta < qn
            unq = (itheta * 16_384).tdiv(qn)
            im = bitexact_cos(unq)
            is = bitexact_cos(16_384 - unq)
            d = frac_mul16((n - 1) << 7, bitexact_log2tan(is, im))
            if d > b
              itheta = qn
            elsif d < -b
              itheta = 0
            end
          end
        end

        if stereo && n > 2
          p0 = 3
          x0 = qn >> 1
          ft = (p0 * (x0 + 1) + x0).to_u32
          if enc = ctx.enc
            xv = itheta
            fl = xv <= x0 ? p0 * xv : (xv - 1 - x0) + (x0 + 1) * p0
            fh = xv <= x0 ? p0 * (xv + 1) : (xv - x0) + (x0 + 1) * p0
            enc.encode(fl.to_u32, fh.to_u32, ft)
          elsif dec = ctx.dec
            fs = dec.decode(ft).to_i32
            xv = fs < (x0 + 1) * p0 ? fs.tdiv(p0) : x0 + 1 + (fs - (x0 + 1) * p0)
            fl = xv <= x0 ? p0 * xv : (xv - 1 - x0) + (x0 + 1) * p0
            fh = xv <= x0 ? p0 * (xv + 1) : (xv - x0) + (x0 + 1) * p0
            dec.update(fl.to_u32, fh.to_u32, ft)
            itheta = xv
          end
        elsif b0 > 1 || stereo
          if enc = ctx.enc
            enc.encode_uint(itheta.to_u32, (qn + 1).to_u32)
          elsif dec = ctx.dec
            itheta = dec.decode_uint((qn + 1).to_u32).to_i32
          end
        else
          half_qn = qn >> 1
          ft = ((half_qn + 1) * (half_qn + 1)).to_u32
          if enc = ctx.enc
            fs = itheta <= half_qn ? itheta + 1 : qn + 1 - itheta
            fl = itheta <= half_qn ? ((itheta * (itheta + 1)) >> 1) : (ft.to_i32 - (((qn + 1 - itheta) * (qn + 2 - itheta)) >> 1))
            enc.encode(fl.to_u32, (fl + fs).to_u32, ft)
          elsif dec = ctx.dec
            fm = dec.decode(ft).to_i32
            if fm < ((half_qn * (half_qn + 1)) >> 1)
              itheta = ((isqrt32((8 * fm + 1).to_u32).to_i32 - 1) >> 1)
              fs = itheta + 1
              fl = (itheta * (itheta + 1)) >> 1
            else
              itheta = ((2 * (qn + 1) - isqrt32((8 * (ft.to_i32 - fm - 1) + 1).to_u32).to_i32) >> 1)
              fs = qn + 1 - itheta
              fl = ft.to_i32 - (((qn + 1 - itheta) * (qn + 2 - itheta)) >> 1)
            end
            dec.update(fl.to_u32, (fl + fs).to_u32, ft)
          end
        end

        itheta = (itheta * 16_384).tdiv(qn)
        if ctx.encode? && stereo
          if itheta == 0
            if be = ctx.band_e
              intensity_stereo(x, x_off, y, y_off, be, i, n)
            end
          else
            stereo_split(x, x_off, y, y_off, n)
          end
        end
      elsif stereo
        if ctx.encode?
          inv = (itheta > 8192 && !ctx.disable_inv?) ? 1 : 0
          if inv != 0
            n.times { |j| y[y_off + j] = -y[y_off + j] }
          end
          if be = ctx.band_e
            intensity_stereo(x, x_off, y, y_off, be, i, n)
          end
        end
        if b > (2 << bitres) && ctx.remaining_bits > (2 << bitres)
          if enc = ctx.enc
            enc.encode_bit_logp(inv, 2)
          elsif dec = ctx.dec
            inv = dec.decode_bit_logp(2)
          end
        else
          inv = 0
        end
        inv = 0 if ctx.disable_inv?
        itheta = 0
      end

      qalloc = ctx.tell_frac - tell
      b -= qalloc

      if itheta == 0
        imid = 32_767
        iside = 0
        fill &= (1 << b_blocks) - 1
        delta = -16_384
      elsif itheta == 16_384
        imid = 0
        iside = 32_767
        fill &= ((1 << b_blocks) - 1) << b_blocks
        delta = 16_384
      else
        imid = bitexact_cos(itheta)
        iside = bitexact_cos(16_384 - itheta)
        delta = frac_mul16((n - 1) << 7, bitexact_log2tan(iside, imid))
      end

      {SplitCtx.new(inv, imid, iside, delta, itheta, qalloc), b, fill}
    end

    def self.quant_band_n1(
      ctx : BandCtx,
      x : Slice(Float64),
      x_off : Int32,
      y : Slice(Float64)?,
      y_off : Int32,
      lowband_out : Slice(Float64)?,
      lowband_out_off : Int32,
    ) : UInt32
      bitres = CeltTables::BITRES
      count = y ? 2 : 1
      count.times do |ch|
        buf = (ch == 1 && y) ? y : x
        off = ch == 0 ? x_off : y_off
        sign = 0
        if ctx.remaining_bits >= (1 << bitres)
          if enc = ctx.enc
            sign = buf[off] < 0.0 ? 1 : 0
            enc.encode_bits(sign.to_u32, 1)
          elsif dec = ctx.dec
            sign = dec.decode_bits(1).to_i32
          end
          ctx.remaining_bits -= 1 << bitres
        end
        buf[off] = sign != 0 ? -1.0 : 1.0 if ctx.resynth?
      end
      if lo = lowband_out
        lo[lowband_out_off] = x[x_off]
      end
      1_u32
    end

    def self.quant_partition(
      ctx : BandCtx,
      x : Slice(Float64),
      x_off : Int32,
      n : Int32,
      b : Int32,
      b_blocks : Int32,
      lowband : Slice(Float64)?,
      lowband_off : Int32,
      lm : Int32,
      gain : Float64,
      fill : Int32,
    ) : UInt32
      bitres = CeltTables::BITRES
      i = ctx.band
      b0 = b_blocks
      cache_idx = CeltTables::CACHE_INDEX50[(lm + 1) * CeltTables::NB_EBANDS + i]
      max_q = CeltTables::CACHE_BITS50[cache_idx].to_i32
      max_bits = CeltTables::CACHE_BITS50[cache_idx + max_q].to_i32

      if lm != -1 && b > max_bits + 12 && n > 2
        n >>= 1
        y_off = x_off + n
        lm -= 1
        fill = (fill & 1) | (fill << 1) if b_blocks == 1
        b_blocks = (b_blocks + 1) >> 1

        sctx, b, fill = compute_theta(ctx, x, x_off, x, y_off, n, b, b_blocks, b0, lm, false, fill)
        mid = INV_32768 * sctx.imid
        side = INV_32768 * sctx.iside
        delta = sctx.delta
        itheta = sctx.itheta

        if b0 > 1 && (itheta & 0x3FFF) != 0
          if itheta > 8192
            delta -= delta >> (4 - lm)
          else
            delta = Math.min(0, delta + ((n << bitres) >> (5 - lm)))
          end
        end

        mbits = Math.max(0, Math.min(b, (b - delta).tdiv(2)))
        sbits = b - mbits
        ctx.remaining_bits -= sctx.qalloc

        next_lb2_off = lowband_off + n
        rebalance = ctx.remaining_bits
        if mbits >= sbits
          cm = quant_partition(ctx, x, x_off, n, mbits, b_blocks, lowband, lowband_off, lm, gain * mid, fill)
          rebalance = mbits - (rebalance - ctx.remaining_bits)
          sbits += rebalance - (3 << bitres) if rebalance > (3 << bitres) && itheta != 0
          cm |= quant_partition(ctx, x, y_off, n, sbits, b_blocks, lowband, next_lb2_off, lm, gain * side, fill >> b_blocks) << (b0 >> 1)
        else
          cm = quant_partition(ctx, x, y_off, n, sbits, b_blocks, lowband, next_lb2_off, lm, gain * side, fill >> b_blocks) << (b0 >> 1)
          rebalance = sbits - (rebalance - ctx.remaining_bits)
          mbits += rebalance - (3 << bitres) if rebalance > (3 << bitres) && itheta != 16_384
          cm |= quant_partition(ctx, x, x_off, n, mbits, b_blocks, lowband, lowband_off, lm, gain * mid, fill)
        end
        cm
      else
        q = bits2pulses(i, lm, b)
        curr_bits = pulses2bits(i, lm, q)
        ctx.remaining_bits -= curr_bits
        while ctx.remaining_bits < 0 && q > 0
          ctx.remaining_bits += curr_bits
          q -= 1
          curr_bits = pulses2bits(i, lm, q)
          ctx.remaining_bits -= curr_bits
        end

        if q != 0
          k = get_pulses(q)
          if enc = ctx.enc
            alg_quant(x, x_off, n, k, ctx.spread, b_blocks, enc, gain, ctx.resynth?)
          elsif dec = ctx.dec
            alg_unquant(x, x_off, n, k, ctx.spread, b_blocks, dec, gain)
          else
            0_u32
          end
        else
          cm = 0_u32
          if ctx.resynth?
            cm_mask = (1_u32 << b_blocks) &- 1_u32
            fill_masked = fill.to_u32 & cm_mask
            if fill_masked == 0_u32
              n.times { |j| x[x_off + j] = 0.0 }
            else
              if lb = lowband
                n.times do |j|
                  ctx.seed = celt_lcg_rand(ctx.seed)
                  tmp = (ctx.seed & 0x8000_u32) != 0_u32 ? (1.0 / 256.0) : (-1.0 / 256.0)
                  x[x_off + j] = lb[lowband_off + j] + tmp
                end
                cm = fill_masked
              else
                n.times do |j|
                  ctx.seed = celt_lcg_rand(ctx.seed)
                  x[x_off + j] = (ctx.seed.to_i32! >> 20).to_f64
                end
                cm = cm_mask
              end
              renormalise_vector(x, x_off, n, gain)
            end
          end
          cm
        end
      end
    end

    def self.quant_band(
      ctx : BandCtx,
      x : Slice(Float64),
      x_off : Int32,
      n : Int32,
      b : Int32,
      b_blocks : Int32,
      lowband : Slice(Float64)?,
      lowband_off : Int32,
      lm : Int32,
      lowband_out : Slice(Float64)?,
      lowband_out_off : Int32,
      gain : Float64,
      lowband_scratch : Slice(Float64)?,
      fill : Int32,
    ) : UInt32
      return quant_band_n1(ctx, x, x_off, nil, 0, lowband_out, lowband_out_off) if n == 1

      n0 = n
      b0 = b_blocks
      long_blocks = b0 == 1
      n_b = n.tdiv(b_blocks)
      tf_change = ctx.tf_change
      recombine = tf_change > 0 ? tf_change : 0
      time_divide = 0

      lb = lowband
      lb_off = lowband_off
      if lowband_scratch && lb && (recombine > 0 || ((n_b & 1) == 0 && tf_change < 0) || b0 > 1)
        n.times { |j| lowband_scratch[j] = lb[lb_off + j] }
        lb = lowband_scratch
        lb_off = 0
      end

      recombine.times do |k|
        haar1(x, x_off, n >> k, 1 << k) if ctx.encode?
        haar1(lb, lb_off, n >> k, 1 << k) if lb
        fill = CeltTables::BIT_INTERLEAVE_TABLE[fill & 0xF] | (CeltTables::BIT_INTERLEAVE_TABLE[(fill >> 4) & 0xF] << 2)
      end
      b_blocks >>= recombine
      n_b <<= recombine

      while (n_b & 1) == 0 && tf_change < 0
        haar1(x, x_off, n_b, b_blocks) if ctx.encode?
        haar1(lb, lb_off, n_b, b_blocks) if lb
        fill |= fill << b_blocks
        b_blocks <<= 1
        n_b >>= 1
        time_divide += 1
        tf_change += 1
      end
      b0 = b_blocks
      n_b0 = n_b

      if b0 > 1
        deinterleave_hadamard(x, x_off, n_b >> recombine, b0 << recombine, long_blocks) if ctx.encode?
        deinterleave_hadamard(lb, lb_off, n_b >> recombine, b0 << recombine, long_blocks) if lb
      end

      cm = quant_partition(ctx, x, x_off, n, b, b_blocks, lb, lb_off, lm, gain, fill)

      if ctx.resynth?
        interleave_hadamard(x, x_off, n_b >> recombine, b0 << recombine, long_blocks) if b0 > 1

        n_b = n_b0
        b_blocks = b0
        time_divide.times do
          b_blocks >>= 1
          n_b <<= 1
          cm |= cm >> b_blocks
          haar1(x, x_off, n_b, b_blocks)
        end

        recombine.times do |k|
          cm = CeltTables::BIT_DEINTERLEAVE_TABLE[cm & 0xF].to_u32
          haar1(x, x_off, n0 >> k, 1 << k)
        end
        b_blocks <<= recombine

        if lo = lowband_out
          scale = Math.sqrt(n0.to_f64)
          n0.times { |j| lo[lowband_out_off + j] = scale * x[x_off + j] }
        end
        cm &= (1_u32 << b_blocks) &- 1_u32
      end

      cm
    end

    def self.quant_band_stereo(
      ctx : BandCtx,
      x : Slice(Float64),
      x_off : Int32,
      y : Slice(Float64),
      y_off : Int32,
      n : Int32,
      b : Int32,
      b_blocks : Int32,
      lowband : Slice(Float64)?,
      lowband_off : Int32,
      lm : Int32,
      lowband_out : Slice(Float64)?,
      lowband_out_off : Int32,
      lowband_scratch : Slice(Float64)?,
      fill : Int32,
    ) : UInt32
      return quant_band_n1(ctx, x, x_off, y, y_off, lowband_out, lowband_out_off) if n == 1

      bitres = CeltTables::BITRES
      orig_fill = fill
      sctx, b, fill = compute_theta(ctx, x, x_off, y, y_off, n, b, b_blocks, b_blocks, lm, true, fill)
      mid = INV_32768 * sctx.imid
      side = INV_32768 * sctx.iside
      itheta = sctx.itheta
      delta = sctx.delta

      if n == 2
        mbits = b
        sbits = (itheta != 0 && itheta != 16_384) ? (1 << bitres) : 0
        mbits -= sbits
        c = itheta > 8192
        ctx.remaining_bits -= sctx.qalloc + sbits

        x2 = c ? y : x
        x2_off = c ? y_off : x_off
        y2 = c ? x : y
        y2_off = c ? x_off : y_off

        sign = 0
        if sbits != 0
          if enc = ctx.enc
            sign = (x2[x2_off] * y2[y2_off + 1] - x2[x2_off + 1] * y2[y2_off] < 0.0) ? 1 : 0
            enc.encode_bits(sign.to_u32, 1)
          elsif dec = ctx.dec
            sign = dec.decode_bits(1).to_i32
          end
        end
        sign_f = (1 - 2 * sign).to_f64
        cm = quant_band(ctx, x2, x2_off, n, mbits, b_blocks, lowband, lowband_off, lm, lowband_out, lowband_out_off, 1.0, lowband_scratch, orig_fill)
        y2[y2_off] = -sign_f * x2[x2_off + 1]
        y2[y2_off + 1] = sign_f * x2[x2_off]

        if ctx.resynth?
          x0 = mid * x[x_off]
          x1 = mid * x[x_off + 1]
          y0 = side * y[y_off]
          y1 = side * y[y_off + 1]
          x[x_off] = x0 - y0
          y[y_off] = x0 + y0
          x[x_off + 1] = x1 - y1
          y[y_off + 1] = x1 + y1
        end
      else
        mbits = Math.max(0, Math.min(b, (b - delta).tdiv(2)))
        sbits = b - mbits
        ctx.remaining_bits -= sctx.qalloc

        rebalance = ctx.remaining_bits
        if mbits >= sbits
          cm = quant_band(ctx, x, x_off, n, mbits, b_blocks, lowband, lowband_off, lm, lowband_out, lowband_out_off, 1.0, lowband_scratch, fill)
          rebalance = mbits - (rebalance - ctx.remaining_bits)
          sbits += rebalance - (3 << bitres) if rebalance > (3 << bitres) && itheta != 0
          cm |= quant_band(ctx, y, y_off, n, sbits, b_blocks, nil, 0, lm, nil, 0, side, nil, fill >> b_blocks)
        else
          cm = quant_band(ctx, y, y_off, n, sbits, b_blocks, nil, 0, lm, nil, 0, side, nil, fill >> b_blocks)
          rebalance = sbits - (rebalance - ctx.remaining_bits)
          mbits += rebalance - (3 << bitres) if rebalance > (3 << bitres) && itheta != 16_384
          cm |= quant_band(ctx, x, x_off, n, mbits, b_blocks, lowband, lowband_off, lm, lowband_out, lowband_out_off, 1.0, lowband_scratch, fill)
        end
      end

      if ctx.resynth?
        stereo_merge(x, x_off, y, y_off, mid, n) if n != 2
        if sctx.inv != 0
          n.times { |j| y[y_off + j] = -y[y_off + j] }
        end
      end

      cm
    end

    def self.quant_all_bands(
      encode : Bool,
      start_band : Int32,
      end_band : Int32,
      x_buf : Slice(Float64),
      y_buf : Slice(Float64)?,
      collapse_masks : Slice(UInt8),
      band_e : Slice(Float64)?,
      pulses : Slice(Int32),
      short_blocks : Int32,
      spread : Int32,
      dual_stereo : Int32,
      intensity : Int32,
      tf_res : Slice(Int32),
      total_bits : Int32,
      balance : Int32,
      dec : RangeDecoder?,
      enc : RangeEncoder?,
      lm : Int32,
      coded_bands : Int32,
      seed : UInt32,
      disable_inv : Bool = false,
    ) : UInt32
      ebands = CeltTables::EBAND5MS
      nb = CeltTables::NB_EBANDS
      bitres = CeltTables::BITRES
      m = 1 << lm
      b_blocks = short_blocks > 0 ? m : 1
      channels = y_buf ? 2 : 1
      norm_offset = m * ebands[start_band]
      norm_len = m * ebands[nb - 1] - norm_offset
      norm_buf = Slice(Float64).new(Math.max(1, norm_len), 0.0)
      norm2_buf = channels == 2 ? Slice(Float64).new(Math.max(1, norm_len), 0.0) : norm_buf
      lowband_scratch = Slice(Float64).new(m * (ebands[nb] - ebands[nb - 1]), 0.0)

      lowband_offset = 0
      update_lowband = true
      ctx = BandCtx.new(
        encode: encode,
        resynth: true,
        intensity: intensity,
        spread: spread,
        dec: dec,
        enc: enc,
        band_e: band_e,
        seed: seed,
        disable_inv: disable_inv,
        avoid_split_noise: b_blocks > 1,
      )

      (start_band...end_band).each do |i|
        ctx.band = i
        last = i == end_band - 1
        x_off = m * ebands[i]
        n = m * (ebands[i + 1] - ebands[i])
        tell = ctx.tell_frac

        balance -= tell if i != start_band
        remaining_bits = total_bits - tell - 1
        ctx.remaining_bits = remaining_bits

        b = if i <= coded_bands - 1
              curr_balance = balance.tdiv(Math.min(3, coded_bands - i))
              Math.max(0, Math.min(16_383, Math.min(remaining_bits + 1, pulses[i] + curr_balance)))
            else
              0
            end

        if (m * ebands[i] - n >= m * ebands[start_band] || i == start_band + 1) && (update_lowband || lowband_offset == 0)
          lowband_offset = i
        end
        if i == start_band + 1
          # special_hybrid_folding
          n1 = m * (ebands[start_band + 1] - ebands[start_band])
          n2 = m * (ebands[start_band + 2] - ebands[start_band + 1])
          if n2 > n1
            (n2 - n1).times do |k|
              norm_buf[n1 + k] = norm_buf[2 * n1 - n2 + k]
              norm2_buf[n1 + k] = norm2_buf[2 * n1 - n2 + k] if dual_stereo != 0
            end
          end
        end

        tf_change = tf_res[i]
        ctx.tf_change = tf_change

        effective_lowband = -1
        x_cm = 0_u32
        y_cm = 0_u32
        if lowband_offset != 0 && (spread != CeltTables::SPREAD_AGGRESSIVE || b_blocks > 1 || tf_change < 0)
          effective_lowband = Math.max(0, m * ebands[lowband_offset] - norm_offset - n)
          fold_start = lowband_offset
          loop do
            fold_start -= 1
            break unless m * ebands[fold_start] > effective_lowband + norm_offset
          end
          fold_end = lowband_offset - 1
          loop do
            fold_end += 1
            break unless fold_end < i && m * ebands[fold_end] < effective_lowband + norm_offset + n
          end
          fold_i = fold_start
          while fold_i < fold_end
            x_cm |= collapse_masks[fold_i * channels].to_u32
            y_cm |= collapse_masks[fold_i * channels + channels - 1].to_u32
            fold_i += 1
          end
        else
          x_cm = y_cm = (1_u32 << b_blocks) &- 1_u32
        end

        if dual_stereo != 0 && i == intensity
          dual_stereo = 0
          (m * ebands[i] - norm_offset).times do |j|
            norm_buf[j] = 0.5 * (norm_buf[j] + norm2_buf[j])
          end
        end

        lb_out_slice = last ? nil : norm_buf
        lb_out_off = m * ebands[i] - norm_offset
        scratch = last ? nil : lowband_scratch

        if dual_stereo != 0 && (yb = y_buf)
          lb1 = effective_lowband != -1 ? norm_buf : nil
          lb2 = effective_lowband != -1 ? norm2_buf : nil
          lb_off = effective_lowband != -1 ? effective_lowband : 0
          x_cm = quant_band(ctx, x_buf, x_off, n, b.tdiv(2), b_blocks, lb1, lb_off, lm, lb_out_slice, lb_out_off, 1.0, scratch, x_cm.to_i32)
          y_cm = quant_band(ctx, yb, x_off, n, b.tdiv(2), b_blocks, lb2, lb_off, lm, last ? nil : norm2_buf, lb_out_off, 1.0, scratch, y_cm.to_i32)
        else
          lb1 = effective_lowband != -1 ? norm_buf : nil
          lb_off = effective_lowband != -1 ? effective_lowband : 0
          if yb = y_buf
            x_cm = quant_band_stereo(ctx, x_buf, x_off, yb, x_off, n, b, b_blocks, lb1, lb_off, lm, lb_out_slice, lb_out_off, scratch, (x_cm | y_cm).to_i32)
          else
            x_cm = quant_band(ctx, x_buf, x_off, n, b, b_blocks, lb1, lb_off, lm, lb_out_slice, lb_out_off, 1.0, scratch, (x_cm | y_cm).to_i32)
          end
          y_cm = x_cm
        end

        collapse_masks[i * channels] = x_cm.to_u8
        collapse_masks[i * channels + channels - 1] = y_cm.to_u8
        balance += pulses[i] + tell
        update_lowband = b > (n << bitres)
        ctx.avoid_split_noise = false
      end

      ctx.seed
    end

    def self.anti_collapse(
      x : Slice(Float64),
      collapse_masks : Slice(UInt8),
      lm : Int32,
      channels : Int32,
      size : Int32,
      start_band : Int32,
      end_band : Int32,
      log_e : Slice(Float64),
      prev1_log_e : Slice(Float64),
      prev2_log_e : Slice(Float64),
      pulses : Slice(Int32),
      seed : UInt32,
    ) : Nil
      ebands = CeltTables::EBAND5MS
      nb = CeltTables::NB_EBANDS
      (start_band...end_band).each do |i|
        n0 = ebands[i + 1] - ebands[i]
        depth = (1 + pulses[i]).tdiv(n0) >> lm
        thresh = 0.5 * (2.0 ** (-0.125 * depth.to_f64))
        sqrt_1 = 1.0 / Math.sqrt((n0 << lm).to_f64)

        channels.times do |c|
          prev1 = prev1_log_e[c * nb + i]
          prev2 = prev2_log_e[c * nb + i]
          if channels == 1
            prev1 = Math.max(prev1, prev1_log_e[nb + i])
            prev2 = Math.max(prev2, prev2_log_e[nb + i])
          end
          ediff = Math.max(0.0, log_e[c * nb + i] - Math.min(prev1, prev2))
          r = 2.0 * (2.0 ** (-ediff))
          r *= 1.41421356 if lm == 3
          r = Math.min(thresh, r) * sqrt_1

          x_off = c * size + (ebands[i] << lm)
          renormalize = false
          (1 << lm).times do |k|
            if (collapse_masks[i * channels + c].to_i32 & (1 << k)) == 0
              n0.times do |j|
                seed = celt_lcg_rand(seed)
                x[x_off + (j << lm) + k] = (seed & 0x8000_u32) != 0_u32 ? r : -r
              end
              renormalize = true
            end
          end
          renormalise_vector(x, x_off, n0 << lm, 1.0) if renormalize
        end
      end
    end
  end
end

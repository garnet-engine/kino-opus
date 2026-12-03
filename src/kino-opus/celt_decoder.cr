module Kino::Opus
  # Full RFC 6716 Section 4.3 CELT Decoder (48 kHz, 2.5/5/10/20 ms, mono & stereo).
  class CeltDecoder
    getter channels : Int32
    getter rng : UInt32 = 0_u32

    @decode_mem : Array(Slice(Float64))
    @preemph_mem : StaticArray(Float64, 2)
    @old_band_e : Slice(Float64)
    @old_log_e : Slice(Float64)
    @old_log_e2 : Slice(Float64)
    @postfilter_period : Int32 = 0
    @postfilter_period_old : Int32 = 0
    @postfilter_gain : Float64 = 0.0
    @postfilter_gain_old : Float64 = 0.0
    @postfilter_tapset : Int32 = 0
    @postfilter_tapset_old : Int32 = 0

    def initialize(@channels : Int32)
      buf_size = CeltTables::DECODE_BUFFER_SIZE + CeltTables::OVERLAP
      @decode_mem = Array(Slice(Float64)).new(@channels) { Slice(Float64).new(buf_size, 0.0) }
      @preemph_mem = StaticArray(Float64, 2).new(0.0)
      @old_band_e = Slice(Float64).new(2 * CeltTables::NB_EBANDS, 0.0)
      @old_log_e = Slice(Float64).new(2 * CeltTables::NB_EBANDS, -28.0)
      @old_log_e2 = Slice(Float64).new(2 * CeltTables::NB_EBANDS, -28.0)
    end

    def reset : Nil
      @decode_mem.each(&.fill(0.0))
      @preemph_mem = StaticArray(Float64, 2).new(0.0)
      @old_band_e.fill(0.0)
      @old_log_e.fill(-28.0)
      @old_log_e2.fill(-28.0)
      @rng = 0_u32
      @postfilter_period = 0
      @postfilter_period_old = 0
      @postfilter_gain = 0.0
      @postfilter_gain_old = 0.0
      @postfilter_tapset = 0
      @postfilter_tapset_old = 0
    end

    # Decodes one CELT frame (standalone or hybrid upper bands `start_band = 17`).
    # Writes `frame_size * @channels` interleaved Float32 samples into `pcm_out`.
    # If `accumulate` is true (hybrid mode), adds to existing `pcm_out`.
    def decode_frame(
      data : Bytes,
      frame_size : Int32,
      stream_channels : Int32,
      start_band : Int32,
      end_band : Int32,
      pcm_out : Slice(Float32),
      dec : RangeDecoder? = nil,
      accumulate : Bool = false,
    ) : Int32
      lm = frame_size_to_lm(frame_size)
      m = 1 << lm
      n = m * CeltTables::SHORT_MDCT_SIZE
      nb = CeltTables::NB_EBANDS
      ebands = CeltTables::EBAND5MS
      overlap = CeltTables::OVERLAP
      bitres = CeltTables::BITRES
      c_stream = stream_channels
      cc = @channels
      len = data.size

      if len <= 1 && dec.nil?
        # Empty / DTX / lost frame: decay state and output silence
        cc.times do |ch|
          mem = @decode_mem[ch]
          mem.move_from((mem + n).to_unsafe, CeltTables::DECODE_BUFFER_SIZE - n + (overlap >> 1))
          mem[CeltTables::DECODE_BUFFER_SIZE - n, n + (overlap >> 1)].fill(0.0)
        end
        deemphasis(n, pcm_out, accumulate)
        return n
      end

      rd = dec || RangeDecoder.new(data)

      if c_stream == 1
        nb.times do |i|
          @old_band_e[i] = Math.max(@old_band_e[i], @old_band_e[nb + i])
        end
      end

      total_bits = len * 8
      tell = rd.tell
      silence = if tell >= total_bits
                  1
                elsif tell == 1
                  rd.decode_bit_logp(15)
                else
                  0
                end

      if silence != 0
        # Consume remaining bits virtually (matches libopus `dec->nbits_total += tell - ec_tell(dec)`)
        tell = total_bits
      end

      postfilter_gain = 0.0
      postfilter_pitch = 0
      postfilter_tapset = 0
      if silence == 0 && start_band == 0 && tell + 16 <= total_bits
        if rd.decode_bit_logp(1) != 0
          octave = rd.decode_uint(6_u32).to_i32
          postfilter_pitch = (16 << octave) + rd.decode_bits(4 + octave).to_i32 - 1
          qg = rd.decode_bits(3).to_i32
          if rd.tell + 2 <= total_bits
            postfilter_tapset = rd.decode_icdf(CeltTables::TAPSET_ICDF, 2)
          end
          postfilter_gain = 0.09375 * (qg + 1).to_f64
        end
        tell = rd.tell
      end

      is_transient = if silence == 0 && lm > 0 && tell + 3 <= total_bits
                       v = rd.decode_bit_logp(3)
                       tell = rd.tell
                       v
                     else
                       0
                     end
      short_blocks = is_transient != 0 ? m : 0

      intra_ener = (silence == 0 && tell + 3 <= total_bits) ? rd.decode_bit_logp(3) : 0
      if silence == 0
        unquant_coarse_energy(start_band, end_band, intra_ener, rd, c_stream, lm, total_bits)
      end

      tf_res = Slice(Int32).new(nb, 0)
      if silence == 0
        tf_decode(start_band, end_band, is_transient, tf_res, lm, rd, total_bits)
      end

      tell = silence != 0 ? total_bits : rd.tell
      spread_decision = CeltTables::SPREAD_NORMAL
      if silence == 0 && tell + 4 <= total_bits
        spread_decision = rd.decode_icdf(CeltTables::SPREAD_ICDF, 5)
      end

      cap = Slice(Int32).new(nb, 0)
      CeltPVQ.init_caps(cap, lm, c_stream)
      offsets = Slice(Int32).new(nb, 0)

      total_bits_frac = total_bits << bitres
      tell_frac = silence != 0 ? total_bits_frac : rd.tell_frac.to_i32
      dynalloc_logp = 6
      if silence == 0
        (start_band...end_band).each do |i|
          width = c_stream * (ebands[i + 1] - ebands[i]) << lm
          quanta = Math.min(width << bitres, Math.max(6 << bitres, width))
          loop_logp = dynalloc_logp
          boost = 0
          while tell_frac + (loop_logp << bitres) < total_bits_frac && boost < cap[i]
            flag = rd.decode_bit_logp(loop_logp)
            tell_frac = rd.tell_frac.to_i32
            break if flag == 0
            boost += quanta
            total_bits_frac -= quanta
            loop_logp = 1
          end
          offsets[i] = boost
          dynalloc_logp = Math.max(2, dynalloc_logp - 1) if boost > 0
        end
      end

      alloc_trim = (silence == 0 && tell_frac + (6 << bitres) <= total_bits_frac) ? rd.decode_icdf(CeltTables::TRIM_ICDF, 7) : 5

      bits = if silence != 0
               0
             else
               ((len * 8) << bitres) - rd.tell_frac.to_i32 - 1
             end
      anti_collapse_rsv = (silence == 0 && is_transient != 0 && lm >= 2 && bits >= ((lm + 2) << bitres)) ? (1 << bitres) : 0
      bits -= anti_collapse_rsv

      pulses = Slice(Int32).new(nb, 0)
      fine_quant = Slice(Int32).new(nb, 0)
      fine_priority = Slice(Int32).new(nb, 0)
      coded_bands = start_band + 1
      balance = 0
      intensity = 0
      dual_stereo = 0

      if silence == 0
        coded_bands, balance, intensity, dual_stereo = CeltPVQ.compute_allocation(
          start_band, end_band, offsets, cap, alloc_trim, 0, 0, bits,
          pulses, fine_quant, fine_priority, c_stream, lm, rd, nil,
        )
        unquant_fine_energy(start_band, end_band, fine_quant, rd, c_stream)
      end

      # Shift decode buffer left by N
      cc.times do |ch|
        mem = @decode_mem[ch]
        keep = CeltTables::DECODE_BUFFER_SIZE - n + (overlap >> 1)
        mem.move_from((mem + n).to_unsafe, keep)
      end

      collapse_masks = Slice(UInt8).new(c_stream * nb, 0_u8)
      x_norm = Slice(Float64).new(c_stream * n, 0.0)

      if silence == 0
        @rng = CeltPVQ.quant_all_bands(
          encode: false,
          start_band: start_band,
          end_band: end_band,
          x_buf: x_norm[0, n],
          y_buf: c_stream == 2 ? x_norm[n, n] : nil,
          collapse_masks: collapse_masks,
          band_e: nil,
          pulses: pulses,
          short_blocks: short_blocks,
          spread: spread_decision,
          dual_stereo: dual_stereo,
          intensity: intensity,
          tf_res: tf_res,
          total_bits: (len * (8 << bitres)) - anti_collapse_rsv,
          balance: balance,
          dec: rd,
          enc: nil,
          lm: lm,
          coded_bands: coded_bands,
          seed: @rng,
          disable_inv: cc == 1,
        )

        anti_collapse_on = anti_collapse_rsv > 0 ? rd.decode_bits(1).to_i32 : 0
        unquant_energy_finalise(start_band, end_band, fine_quant, fine_priority, len * 8 - rd.tell, rd, c_stream)

        if anti_collapse_on != 0
          CeltPVQ.anti_collapse(
            x_norm, collapse_masks, lm, c_stream, n,
            start_band, end_band, @old_band_e, @old_log_e, @old_log_e2, pulses, @rng,
          )
        end
      else
        (c_stream * nb).times { |i| @old_band_e[i] = -28.0 }
      end

      synthesis(x_norm, start_band, end_band, c_stream, is_transient != 0, lm, silence != 0)

      # Apply comb postfilter
      out_start = CeltTables::DECODE_BUFFER_SIZE - n
      @postfilter_period = Math.max(@postfilter_period, CeltTables::COMBFILTER_MINPERIOD)
      @postfilter_period_old = Math.max(@postfilter_period_old, CeltTables::COMBFILTER_MINPERIOD)
      cc.times do |ch|
        mem = @decode_mem[ch]
        comb_filter(
          mem, out_start,
          @postfilter_period_old, @postfilter_period, CeltTables::SHORT_MDCT_SIZE,
          @postfilter_gain_old, @postfilter_gain,
          @postfilter_tapset_old, @postfilter_tapset, overlap,
        )
        if lm != 0
          comb_filter(
            mem, out_start + CeltTables::SHORT_MDCT_SIZE,
            @postfilter_period, postfilter_pitch, n - CeltTables::SHORT_MDCT_SIZE,
            @postfilter_gain, postfilter_gain,
            @postfilter_tapset, postfilter_tapset, overlap,
          )
        end
      end

      @postfilter_period_old = @postfilter_period
      @postfilter_gain_old = @postfilter_gain
      @postfilter_tapset_old = @postfilter_tapset
      @postfilter_period = postfilter_pitch
      @postfilter_gain = postfilter_gain
      @postfilter_tapset = postfilter_tapset
      if lm != 0
        @postfilter_period_old = @postfilter_period
        @postfilter_gain_old = @postfilter_gain
        @postfilter_tapset_old = @postfilter_tapset
      end

      if c_stream == 1
        nb.times { |i| @old_band_e[nb + i] = @old_band_e[i] }
      end

      if is_transient == 0
        (2 * nb).times do |i|
          @old_log_e2[i] = @old_log_e[i]
          @old_log_e[i] = @old_band_e[i]
        end
      else
        (2 * nb).times do |i|
          @old_log_e[i] = Math.min(@old_log_e[i], @old_band_e[i])
        end
      end

      2.times do |c|
        (0...start_band).each do |i|
          @old_band_e[c * nb + i] = 0.0
          @old_log_e[c * nb + i] = -28.0
          @old_log_e2[c * nb + i] = -28.0
        end
        (end_band...nb).each do |i|
          @old_band_e[c * nb + i] = 0.0
          @old_log_e[c * nb + i] = -28.0
          @old_log_e2[c * nb + i] = -28.0
        end
      end

      @rng = rd.rng
      deemphasis(n, pcm_out, accumulate)
      n
    end

    private def frame_size_to_lm(frame_size : Int32) : Int32
      case frame_size
      when 120 then 0
      when 240 then 1
      when 480 then 2
      when 960 then 3
      else          raise Error.new("Invalid CELT frame size: #{frame_size}")
      end
    end

    private def unquant_coarse_energy(
      start_band : Int32,
      end_band : Int32,
      intra : Int32,
      dec : RangeDecoder,
      channels : Int32,
      lm : Int32,
      budget : Int32,
    ) : Nil
      nb = CeltTables::NB_EBANDS
      prob_model = CeltTables::E_PROB_MODEL[lm][intra]
      prev = StaticArray(Float64, 2).new(0.0)
      if intra != 0
        coef = 0.0
        beta = CeltTables::BETA_INTRA
      else
        coef = CeltTables::PRED_COEF[lm]
        beta = CeltTables::BETA_COEF[lm]
      end

      (start_band...end_band).each do |i|
        channels.times do |c|
          tell = dec.tell
          qi = if budget - tell >= 15
                 pi = 2 * Math.min(i, 20)
                 dec.laplace_decode(prob_model[pi].to_u32 << 7, prob_model[pi + 1].to_i32 << 6)
               elsif budget - tell >= 2
                 q = dec.decode_icdf(CeltTables::SMALL_ENERGY_ICDF, 2)
                 (q >> 1) ^ -(q & 1)
               elsif budget - tell >= 1
                 -dec.decode_bit_logp(1)
               else
                 -1
               end
          idx = i + c * nb
          old_e = Math.max(-9.0, @old_band_e[idx])
          qf = qi.to_f64
          @old_band_e[idx] = coef * old_e + prev[c] + qf
          prev[c] = prev[c] + qf - beta * qf
        end
      end
    end

    private def unquant_fine_energy(
      start_band : Int32,
      end_band : Int32,
      fine_quant : Slice(Int32),
      dec : RangeDecoder,
      channels : Int32,
    ) : Nil
      nb = CeltTables::NB_EBANDS
      (start_band...end_band).each do |i|
        fq = fine_quant[i]
        next if fq <= 0
        scale = (1 << (14 - fq)).to_f64 / 16_384.0
        channels.times do |c|
          q2 = dec.decode_bits(fq).to_i32
          offset = (q2.to_f64 + 0.5) * scale - 0.5
          @old_band_e[i + c * nb] += offset
        end
      end
    end

    private def unquant_energy_finalise(
      start_band : Int32,
      end_band : Int32,
      fine_quant : Slice(Int32),
      fine_priority : Slice(Int32),
      bits_left : Int32,
      dec : RangeDecoder,
      channels : Int32,
    ) : Nil
      nb = CeltTables::NB_EBANDS
      2.times do |prio|
        i = start_band
        while i < end_band && bits_left >= channels
          if fine_quant[i] < CeltTables::MAX_FINE_BITS && fine_priority[i] == prio
            scale = (1 << (14 - fine_quant[i] - 1)).to_f64 / 16_384.0
            channels.times do |c|
              q2 = dec.decode_bits(1).to_i32
              offset = (q2.to_f64 - 0.5) * scale
              @old_band_e[i + c * nb] += offset
              bits_left -= 1
            end
          end
          i += 1
        end
      end
    end

    private def tf_decode(
      start_band : Int32,
      end_band : Int32,
      is_transient : Int32,
      tf_res : Slice(Int32),
      lm : Int32,
      dec : RangeDecoder,
      budget : Int32,
    ) : Nil
      tell = dec.tell
      logp = is_transient != 0 ? 2 : 4
      tf_select_rsv = (lm > 0 && tell + logp + 1 <= budget) ? 1 : 0
      budget -= tf_select_rsv
      tf_changed = 0
      curr = 0
      (start_band...end_band).each do |i|
        if tell + logp <= budget
          curr ^= dec.decode_bit_logp(logp)
          tell = dec.tell
          tf_changed |= curr
        end
        tf_res[i] = curr
        logp = is_transient != 0 ? 4 : 5
      end
      tf_select = 0
      if tf_select_rsv != 0 &&
         CeltTables::TF_SELECT_TABLE[lm][4 * is_transient + tf_changed] !=
           CeltTables::TF_SELECT_TABLE[lm][4 * is_transient + 2 + tf_changed]
        tf_select = dec.decode_bit_logp(1)
      end
      (start_band...end_band).each do |i|
        tf_res[i] = CeltTables::TF_SELECT_TABLE[lm][4 * is_transient + 2 * tf_select + tf_res[i]]
      end
    end

    private def denormalise_bands(
      x : Slice(Float64),
      x_off : Int32,
      freq : Slice(Float64),
      band_log_e_off : Int32,
      start_band : Int32,
      end_band : Int32,
      m : Int32,
      silence : Bool,
    ) : Nil
      ebands = CeltTables::EBAND5MS
      n = m * CeltTables::SHORT_MDCT_SIZE
      if silence
        freq.fill(0.0)
        return
      end
      start_bin = m * ebands[start_band]
      end_bin = m * ebands[end_band]
      start_bin.times { |i| freq[i] = 0.0 }
      (start_band...end_band).each do |i|
        lg = @old_band_e[band_log_e_off + i] + CeltTables::E_MEANS[i]
        g = 2.0 ** Math.min(32.0, lg)
        b_start = m * ebands[i]
        b_end = m * ebands[i + 1]
        (b_start...b_end).each { |j| freq[j] = x[x_off + j] * g }
      end
      (end_bin...n).each { |i| freq[i] = 0.0 }
    end

    private def synthesis(
      x : Slice(Float64),
      start_band : Int32,
      end_band : Int32,
      c_stream : Int32,
      is_transient : Bool,
      lm : Int32,
      silence : Bool,
    ) : Nil
      nb = CeltTables::NB_EBANDS
      m = 1 << lm
      n = CeltTables::SHORT_MDCT_SIZE << lm
      out_start = CeltTables::DECODE_BUFFER_SIZE - n

      if is_transient
        b_blocks = m
        nb_size = CeltTables::SHORT_MDCT_SIZE
        shift = CeltTables::MAX_LM
      else
        b_blocks = 1
        nb_size = n
        shift = CeltTables::MAX_LM - lm
      end

      freq = Slice(Float64).new(n, 0.0)
      if @channels == 2 && c_stream == 1
        denormalise_bands(x, 0, freq, 0, start_band, end_band, m, silence)
        2.times do |ch|
          b_blocks.times do |b|
            CeltMDCT.backward(freq, b, @decode_mem[ch], out_start + nb_size * b, shift, b_blocks)
          end
        end
      elsif @channels == 1 && c_stream == 2
        freq2 = Slice(Float64).new(n, 0.0)
        denormalise_bands(x, 0, freq, 0, start_band, end_band, m, silence)
        denormalise_bands(x, n, freq2, nb, start_band, end_band, m, silence)
        n.times { |i| freq[i] = 0.5 * (freq[i] + freq2[i]) }
        b_blocks.times do |b|
          CeltMDCT.backward(freq, b, @decode_mem[0], out_start + nb_size * b, shift, b_blocks)
        end
      else
        @channels.times do |ch|
          denormalise_bands(x, ch * n, freq, ch * nb, start_band, end_band, m, silence)
          b_blocks.times do |b|
            CeltMDCT.backward(freq, b, @decode_mem[ch], out_start + nb_size * b, shift, b_blocks)
          end
        end
      end
    end

    private def comb_filter(
      buf : Slice(Float64),
      offset : Int32,
      t0 : Int32,
      t1 : Int32,
      n : Int32,
      g0 : Float64,
      g1 : Float64,
      tapset0 : Int32,
      tapset1 : Int32,
      overlap : Int32,
    ) : Nil
      return if g0 == 0.0 && g1 == 0.0
      t0 = Math.max(t0, CeltTables::COMBFILTER_MINPERIOD)
      t1 = Math.max(t1, CeltTables::COMBFILTER_MINPERIOD)
      gains0 = CeltTables::POSTFILTER_GAINS[tapset0]
      gains1 = CeltTables::POSTFILTER_GAINS[tapset1]
      g00 = g0 * gains0[0]
      g01 = g0 * gains0[1]
      g02 = g0 * gains0[2]
      g10 = g1 * gains1[0]
      g11 = g1 * gains1[1]
      g12 = g1 * gains1[2]

      ov = (g0 == g1 && t0 == t1 && tapset0 == tapset1) ? 0 : Math.min(overlap, n)
      window = CeltTables::WINDOW120

      x1 = buf[offset - t1 + 1]
      x2 = buf[offset - t1]
      x3 = buf[offset - t1 - 1]
      x4 = buf[offset - t1 - 2]

      ov.times do |i|
        idx = offset + i
        x0 = buf[idx - t1 + 2]
        f = window[i] * window[i]
        mf = 1.0 - f
        buf[idx] = buf[idx] +
                   mf * g00 * buf[idx - t0] +
                   mf * g01 * (buf[idx - t0 + 1] + buf[idx - t0 - 1]) +
                   mf * g02 * (buf[idx - t0 + 2] + buf[idx - t0 - 2]) +
                   f * g10 * x2 +
                   f * g11 * (x1 + x3) +
                   f * g12 * (x0 + x4)
        x4 = x3
        x3 = x2
        x2 = x1
        x1 = x0
      end

      return if g1 == 0.0

      (ov...n).each do |i|
        idx = offset + i
        x0 = buf[idx - t1 + 2]
        buf[idx] = buf[idx] + g10 * x2 + g11 * (x1 + x3) + g12 * (x0 + x4)
        x4 = x3
        x3 = x2
        x2 = x1
        x1 = x0
      end
    end

    private def deemphasis(n : Int32, pcm_out : Slice(Float32), accumulate : Bool) : Nil
      out_start = CeltTables::DECODE_BUFFER_SIZE - n
      scale_out = 1.0 / CeltTables::CELT_SIG_SCALE
      coef = CeltTables::PREEMPH_COEF

      @channels.times do |ch|
        mem = @decode_mem[ch]
        m = @preemph_mem[ch]
        if accumulate
          n.times do |j|
            tmp = mem[out_start + j] + m
            m = coef * tmp
            pcm_out[j * @channels + ch] += (tmp * scale_out).to_f32
          end
        else
          n.times do |j|
            tmp = mem[out_start + j] + m
            m = coef * tmp
            pcm_out[j * @channels + ch] = (tmp * scale_out).to_f32
          end
        end
        @preemph_mem[ch] = m
      end
    end
  end
end

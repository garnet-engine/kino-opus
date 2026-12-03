module Kino::Opus
  # Pure-Crystal RFC 6716 Section 4.3 CELT Encoder (48 kHz, 20 ms FB frames, mono & stereo).
  class CeltEncoder
    FRAME_SIZE = 960
    LM         =   3
    START_BAND =   0
    END_BAND   =  21

    getter channels : Int32
    getter bitrate : Int32

    @overlap_buf : Array(Slice(Float64))
    @preemph_mem : StaticArray(Float64, 2)
    @old_band_e : Slice(Float64)
    @first_frame : Bool = true
    @rng : UInt32 = 0_u32

    def initialize(@channels : Int32, @bitrate : Int32 = 128_000)
      raise ArgumentError.new("Opus channels must be 1 or 2, got #{@channels}") unless @channels == 1 || @channels == 2
      @overlap_buf = Array(Slice(Float64)).new(@channels) { Slice(Float64).new(CeltTables::OVERLAP, 0.0) }
      @preemph_mem = StaticArray(Float64, 2).new(0.0)
      @old_band_e = Slice(Float64).new(2 * CeltTables::NB_EBANDS, 0.0)
    end

    # Encodes one 20 ms frame (`FRAME_SIZE * @channels` interleaved Float32 samples)
    # into a complete RFC 6716 Opus packet (1-byte TOC + CELT payload).
    def encode_frame(pcm_interleaved : Slice(Float32)) : Bytes
      nb_bytes = ((@bitrate // 8) // 50).clamp(16, 1275)
      n = FRAME_SIZE
      overlap = CeltTables::OVERLAP
      nb = CeltTables::NB_EBANDS
      ebands = CeltTables::EBAND5MS
      bitres = CeltTables::BITRES

      # 1. Pre-emphasis + forward MDCT per channel
      freq = Slice(Float64).new(@channels * n, 0.0)
      in_buf = Slice(Float64).new(n + overlap, 0.0)

      @channels.times do |ch|
        in_buf[0, overlap].copy_from(@overlap_buf[ch])
        m = @preemph_mem[ch]
        n.times do |i|
          s = pcm_interleaved[i * @channels + ch]
          clamped = s.finite? ? s.clamp(-1.0_f32, 1.0_f32).to_f64 : 0.0
          x = clamped * CeltTables::CELT_SIG_SCALE
          in_buf[overlap + i] = x - m
          m = CeltTables::PREEMPH_COEF * x
        end
        @preemph_mem[ch] = m
        @overlap_buf[ch].copy_from(in_buf[n, overlap])

        CeltMDCT.forward(in_buf, freq, ch * n, 0, 1)
      end

      # 2. Compute band energies and normalized MDCT vectors
      band_e = Slice(Float64).new(@channels * nb, 0.0)
      band_log_e = Slice(Float64).new(@channels * nb, 0.0)
      x_norm = Slice(Float64).new(@channels * n, 0.0)

      @channels.times do |ch|
        nb.times do |i|
          b_start = ebands[i] << LM
          b_end = ebands[i + 1] << LM
          sum = 1e-27
          (b_start...b_end).each do |j|
            v = freq[ch * n + j]
            sum += v * v
          end
          e = Math.sqrt(sum)
          band_e[ch * nb + i] = e
          band_log_e[ch * nb + i] = Math.log2(e) - CeltTables::E_MEANS[i]
          inv_e = 1.0 / (1e-27 + e)
          (b_start...b_end).each do |j|
            x_norm[ch * n + j] = freq[ch * n + j] * inv_e
          end
        end
      end

      # 3. Range encode CELT payload
      enc = RangeEncoder.new(nb_bytes)
      total_bits = nb_bytes * 8

      # Check silence
      max_e = 0.0
      (@channels * nb).times { |i| max_e = Math.max(max_e, band_e[i]) }
      silence = max_e < 1e-10 ? 1 : 0
      enc.encode_bit_logp(silence, 15)

      if silence == 0
        # Postfilter off
        if enc.tell + 16 <= total_bits
          enc.encode_bit_logp(0, 1)
        end

        # Transient off (long block)
        if enc.tell + 3 <= total_bits
          enc.encode_bit_logp(0, 3)
        end

        # Coarse energy
        error = Slice(Float64).new(@channels * nb, 0.0)
        intra = @first_frame ? 1 : 0
        @first_frame = false
        quant_coarse_energy(band_log_e, error, enc, total_bits, intra, nb_bytes)

        # TF flags (all zero, no tf_select bit needed when tf_changed == 0)
        tf_res = Slice(Int32).new(nb, 0)
        tf_encode_zero(enc, total_bits)

        # Spread decision: SPREAD_NORMAL = 2
        spread = CeltTables::SPREAD_NORMAL
        if enc.tell + 4 <= total_bits
          enc.encode_icdf(spread, CeltTables::SPREAD_ICDF, 5)
        end

        # Caps & dynalloc (all zero boosts)
        cap = Slice(Int32).new(nb, 0)
        CeltPVQ.init_caps(cap, LM, @channels)
        offsets = Slice(Int32).new(nb, 0)

        total_bits_frac = total_bits << bitres
        tell_frac = enc.tell_frac.to_i32
        (START_BAND...END_BAND).each do |i|
          if tell_frac + (6 << bitres) < total_bits_frac && cap[i] > 0
            enc.encode_bit_logp(0, 6)
            tell_frac = enc.tell_frac.to_i32
          end
        end

        # Alloc trim: neutral (5)
        alloc_trim = 5
        if tell_frac + (6 << bitres) <= total_bits_frac
          enc.encode_icdf(alloc_trim, CeltTables::TRIM_ICDF, 7)
        end

        # Bit allocation
        bits = (total_bits << bitres) - enc.tell_frac.to_i32 - 1
        pulses = Slice(Int32).new(nb, 0)
        fine_quant = Slice(Int32).new(nb, 0)
        fine_priority = Slice(Int32).new(nb, 0)

        coded_bands, balance, intensity, dual_stereo = CeltPVQ.compute_allocation(
          START_BAND, END_BAND, offsets, cap, alloc_trim, END_BAND, 0, bits,
          pulses, fine_quant, fine_priority, @channels, LM, nil, enc,
          prev: END_BAND, signal_bandwidth: END_BAND - 1,
        )

        # Fine energy
        quant_fine_energy(error, fine_quant, enc)

        # PVQ band encoding
        collapse_masks = Slice(UInt8).new(@channels * nb, 0_u8)
        @rng = CeltPVQ.quant_all_bands(
          encode: true,
          start_band: START_BAND,
          end_band: END_BAND,
          x_buf: x_norm[0, n],
          y_buf: @channels == 2 ? x_norm[n, n] : nil,
          collapse_masks: collapse_masks,
          band_e: band_e,
          pulses: pulses,
          short_blocks: 0,
          spread: spread,
          dual_stereo: dual_stereo,
          intensity: intensity,
          tf_res: tf_res,
          total_bits: total_bits << bitres,
          balance: balance,
          dec: nil,
          enc: enc,
          lm: LM,
          coded_bands: coded_bands,
          seed: @rng,
        )

        # Remaining fine energy bits
        quant_energy_finalise(error, fine_quant, fine_priority, total_bits - enc.tell, enc)
      else
        (@channels * nb).times { |i| @old_band_e[i] = -28.0 }
      end

      @rng = enc.rng
      payload = enc.finish

      packet = Bytes.new(1 + payload.size)
      packet[0] = TOC.encode(31, @channels == 2, 0)
      packet[1, payload.size].copy_from(payload)
      packet
    end

    private def quant_coarse_energy(
      band_log_e : Slice(Float64),
      error : Slice(Float64),
      enc : RangeEncoder,
      budget : Int32,
      intra : Int32,
      nb_bytes : Int32,
    ) : Nil
      nb = CeltTables::NB_EBANDS
      if enc.tell + 3 <= budget
        enc.encode_bit_logp(intra, 3)
      else
        intra = 0
      end

      prob_model = CeltTables::E_PROB_MODEL[LM][intra]
      prev = StaticArray(Float64, 2).new(0.0)
      if intra != 0
        coef = 0.0
        beta = CeltTables::BETA_INTRA
      else
        coef = CeltTables::PRED_COEF[LM]
        beta = CeltTables::BETA_COEF[LM]
      end

      max_decay = Math.min(16.0, 0.125 * nb_bytes.to_f64)

      (START_BAND...END_BAND).each do |i|
        @channels.times do |c|
          idx = i + c * nb
          x = band_log_e[idx]
          old_e = Math.max(-9.0, @old_band_e[idx])
          f = x - coef * old_e - prev[c]
          qi = (0.5 + f).floor.to_i32

          decay_bound = Math.max(-28.0, @old_band_e[idx]) - max_decay
          if qi < 0 && x < decay_bound
            qi += (decay_bound - x).to_i32
            qi = 0 if qi > 0
          end

          tell = enc.tell
          bits_left = budget - tell - 3 * @channels * (END_BAND - i)
          if i != START_BAND && bits_left < 30
            qi = Math.min(1, qi) if bits_left < 24
            qi = Math.max(-1, qi) if bits_left < 16
          end

          if budget - tell >= 15
            pi = 2 * Math.min(i, 20)
            qi = enc.laplace_encode(qi, prob_model[pi].to_u32 << 7, prob_model[pi + 1].to_i32 << 6)
          elsif budget - tell >= 2
            qi = qi.clamp(-1, 1)
            enc.encode_icdf((2 * qi) ^ (qi < 0 ? -1 : 0), CeltTables::SMALL_ENERGY_ICDF, 2)
          elsif budget - tell >= 1
            qi = Math.min(0, qi)
            enc.encode_bit_logp(-qi, 1)
          else
            qi = -1
          end

          qf = qi.to_f64
          error[idx] = f - qf
          @old_band_e[idx] = coef * old_e + prev[c] + qf
          prev[c] = prev[c] + qf - beta * qf
        end
      end
    end

    private def tf_encode_zero(enc : RangeEncoder, budget : Int32) : Nil
      tell = enc.tell
      logp = 4
      tf_select_rsv = (tell + logp + 1 <= budget) ? 1 : 0
      budget -= tf_select_rsv
      (START_BAND...END_BAND).each do
        if tell + logp <= budget
          enc.encode_bit_logp(0, logp)
          tell = enc.tell
        end
        logp = 5
      end
    end

    private def quant_fine_energy(error : Slice(Float64), fine_quant : Slice(Int32), enc : RangeEncoder) : Nil
      nb = CeltTables::NB_EBANDS
      (START_BAND...END_BAND).each do |i|
        fq = fine_quant[i]
        next if fq <= 0
        frac = 1 << fq
        scale = (1 << (14 - fq)).to_f64 / 16_384.0
        @channels.times do |c|
          idx = i + c * nb
          q2 = ((error[idx] + 0.5) * frac.to_f64).floor.to_i32.clamp(0, frac - 1)
          enc.encode_bits(q2.to_u32, fq)
          offset = (q2.to_f64 + 0.5) * scale - 0.5
          @old_band_e[idx] += offset
          error[idx] -= offset
        end
      end
    end

    private def quant_energy_finalise(
      error : Slice(Float64),
      fine_quant : Slice(Int32),
      fine_priority : Slice(Int32),
      bits_left : Int32,
      enc : RangeEncoder,
    ) : Nil
      nb = CeltTables::NB_EBANDS
      2.times do |prio|
        i = START_BAND
        while i < END_BAND && bits_left >= @channels
          if fine_quant[i] < CeltTables::MAX_FINE_BITS && fine_priority[i] == prio
            scale = (1 << (14 - fine_quant[i] - 1)).to_f64 / 16_384.0
            @channels.times do |c|
              idx = i + c * nb
              q2 = error[idx] < 0.0 ? 0 : 1
              enc.encode_bits(q2.to_u32, 1)
              offset = (q2.to_f64 - 0.5) * scale
              @old_band_e[idx] += offset
              error[idx] -= offset
              bits_left -= 1
            end
          end
          i += 1
        end
      end
    end
  end
end

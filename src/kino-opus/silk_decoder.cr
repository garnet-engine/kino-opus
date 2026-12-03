module Kino::Opus
  # Exact RFC 6716 Section 4.2 SILK Decoder (NB 8 kHz, MB 12 kHz, WB 16 kHz -> 48 kHz PCM).
  class SilkDecoder
    # --- Fixed-point SILK arithmetic helpers ---

    @[AlwaysInline]
    def self.sat16(a : Int32) : Int16
      a > 32_767 ? 32_767_i16 : (a < -32_768 ? -32_768_i16 : a.to_i16)
    end

    @[AlwaysInline]
    def self.add_sat32(a : Int32, b : Int32) : Int32
      s = a.to_i64 + b.to_i64
      s > Int32::MAX ? Int32::MAX : (s < Int32::MIN ? Int32::MIN : s.to_i32)
    end

    @[AlwaysInline]
    def self.sub_sat32(a : Int32, b : Int32) : Int32
      s = a.to_i64 - b.to_i64
      s > Int32::MAX ? Int32::MAX : (s < Int32::MIN ? Int32::MIN : s.to_i32)
    end

    @[AlwaysInline]
    def self.lshift_sat32(a : Int32, shift : Int32) : Int32
      return a if shift <= 0
      return a >= 0 ? Int32::MAX : Int32::MIN if shift >= 32
      s = a.to_i64 << shift
      s > Int32::MAX ? Int32::MAX : (s < Int32::MIN ? Int32::MIN : s.to_i32)
    end

    @[AlwaysInline]
    def self.rshift_round(a : Int32, shift : Int32) : Int32
      shift == 1 ? ((a >> 1) + (a & 1)) : (((a >> (shift - 1)) + 1) >> 1)
    end

    @[AlwaysInline]
    def self.rshift_round64(a : Int64, shift : Int32) : Int64
      shift == 1 ? ((a >> 1) + (a & 1)) : (((a >> (shift - 1)) + 1) >> 1)
    end

    @[AlwaysInline]
    def self.smulwb(a32 : Int32, b32 : Int32) : Int32
      ((a32.to_i64 * b32.to_i16!.to_i64) >> 16).to_i32!
    end

    @[AlwaysInline]
    def self.smlawb(a32 : Int32, b32 : Int32, c32 : Int32) : Int32
      a32 &+ smulwb(b32, c32)
    end

    @[AlwaysInline]
    def self.smulww(a32 : Int32, b32 : Int32) : Int32
      ((a32.to_i64 * b32.to_i64) >> 16).to_i32!
    end

    @[AlwaysInline]
    def self.smlaww(a32 : Int32, b32 : Int32, c32 : Int32) : Int32
      a32 &+ smulww(b32, c32)
    end

    @[AlwaysInline]
    def self.smmul(a32 : Int32, b32 : Int32) : Int32
      ((a32.to_i64 * b32.to_i64) >> 32).to_i32!
    end

    @[AlwaysInline]
    def self.silk_rand(seed : Int32) : Int32
      907_633_515_i32 &+ (seed &* 196_314_165_i32)
    end

    @[AlwaysInline]
    def self.clz32(x : Int32) : Int32
      x == 0 ? 32 : x.to_u32!.leading_zeros_count.to_i32
    end

    def self.inverse32_varq(b32 : Int32, qres : Int32) : Int32
      b_abs = b32 == Int32::MIN ? Int32::MAX : b32.abs
      b_headrm = clz32(b_abs) - 1
      b32_nrm = b32 << b_headrm
      b32_inv = (Int32::MAX >> 2).tdiv(b32_nrm >> 16)
      result = b32_inv << 16
      err_q32 = ((1_i32 << 29) &- smulwb(b32_nrm, b32_inv)) << 3
      result = smlaww(result, err_q32, b32_inv)
      lshift = 61 - b_headrm - qres
      if lshift <= 0
        lshift_sat32(result, -lshift)
      elsif lshift < 32
        result >> lshift
      else
        0
      end
    end

    def self.div32_varq(a32 : Int32, b32 : Int32, qres : Int32) : Int32
      a_abs = a32 == Int32::MIN ? Int32::MAX : a32.abs
      b_abs = b32 == Int32::MIN ? Int32::MAX : b32.abs
      a_headrm = clz32(a_abs) - 1
      a32_nrm = a32 << a_headrm
      b_headrm = clz32(b_abs) - 1
      b32_nrm = b32 << b_headrm
      b32_inv = (Int32::MAX >> 2).tdiv(b32_nrm >> 16)
      result = smulwb(a32_nrm, b32_inv)
      a32_nrm = a32_nrm &- (smmul(b32_nrm, result) << 3)
      result = smlawb(result, a32_nrm, b32_inv)
      lshift = 29 + a_headrm - b_headrm - qres
      if lshift < 0
        lshift_sat32(result, -lshift)
      elsif lshift < 32
        result >> lshift
      else
        0
      end
    end

    def self.log2lin(in_log_q7 : Int32) : Int32
      return 0 if in_log_q7 < 0
      return Int32::MAX if in_log_q7 >= 3967
      res = 1_i32 << (in_log_q7 >> 7)
      frac = in_log_q7 & 0x7F
      poly = smlawb(frac, frac * (128 - frac), -174)
      if in_log_q7 < 2048
        res + ((res * poly) >> 7)
      else
        res + (res >> 7) * poly
      end
    end

    # --- Exact SILK 8/12/16 kHz -> 48 kHz IIR+FIR Resampler ---

    class Resampler
      property fs_in_khz : Int32 = 0
      property input_delay : Int32 = 0
      property batch_size : Int32 = 0
      property inv_ratio_q16 : Int32 = 0

      @s_iir : StaticArray(Int32, 6)
      @s_fir : StaticArray(Int16, 8)
      @delay_buf : StaticArray(Int16, 48)

      def initialize
        @s_iir = StaticArray(Int32, 6).new(0)
        @s_fir = StaticArray(Int16, 8).new(0_i16)
        @delay_buf = StaticArray(Int16, 48).new(0_i16)
      end

      def init(fs_in_khz : Int32) : Nil
        @s_iir = StaticArray(Int32, 6).new(0)
        @s_fir = StaticArray(Int16, 8).new(0_i16)
        @delay_buf = StaticArray(Int16, 48).new(0_i16)
        @fs_in_khz = fs_in_khz
        @input_delay = case fs_in_khz
                       when  8 then 0
                       when 12 then 4
                       else         7
                       end
        @batch_size = fs_in_khz * 10 # RESAMPLER_MAX_BATCH_SIZE_MS = 10
        fs_in = fs_in_khz * 1000
        fs_out = 48_000
        inv = ((fs_in << 15).tdiv(fs_out)) << 2
        while SilkDecoder.smulww(inv, fs_out) < (fs_in << 1)
          inv += 1
        end
        @inv_ratio_q16 = inv
      end

      def copy_from(other : Resampler) : Nil
        @fs_in_khz = other.fs_in_khz
        @input_delay = other.input_delay
        @batch_size = other.batch_size
        @inv_ratio_q16 = other.inv_ratio_q16
        @s_iir = other.s_iir_state
        @s_fir = other.s_fir_state
        @delay_buf = other.delay_buf_state
      end

      protected def s_iir_state
        @s_iir
      end

      protected def s_fir_state
        @s_fir
      end

      protected def delay_buf_state
        @delay_buf
      end

      def process(out_buf : Slice(Int16), in_buf : Slice(Int16), in_offset : Int32, in_len : Int32) : Nil
        n_samples = @fs_in_khz - @input_delay
        n_samples.times { |i| @delay_buf[@input_delay + i] = in_buf[in_offset + i] }

        iir_fir(out_buf, 0, @delay_buf.to_slice, 0, @fs_in_khz)
        iir_fir(out_buf, 48, in_buf, in_offset + n_samples, in_len - @fs_in_khz)

        @input_delay.times { |i| @delay_buf[i] = in_buf[in_offset + in_len - @input_delay + i] }
      end

      private def iir_fir(out_buf : Slice(Int16), out_pos : Int32, in_buf : Slice(Int16), in_pos : Int32, in_len : Int32) : Nil
        buf = StaticArray(Int16, 328).new(0_i16) # max 2*160 + 8
        8.times { |i| buf[i] = @s_fir[i] }
        inc = @inv_ratio_q16

        loop do
          n_in = Math.min(in_len, @batch_size)
          up2_hq(buf.to_slice, 8, in_buf, in_pos, n_in)
          max_idx = n_in << 17
          out_pos = fir_interpol(out_buf, out_pos, buf.to_slice, max_idx, inc)
          in_pos += n_in
          in_len -= n_in
          if in_len > 0
            8.times { |i| buf[i] = buf[(n_in << 1) + i] }
          else
            8.times { |i| @s_fir[i] = buf[(n_in << 1) + i] }
            break
          end
        end
      end

      private def up2_hq(out_buf : Slice(Int16), out_off : Int32, in_buf : Slice(Int16), in_off : Int32, len : Int32) : Nil
        c0 = SilkTables::RESAMPLER_UP2_HQ_0
        c1 = SilkTables::RESAMPLER_UP2_HQ_1
        s0 = @s_iir[0]; s1 = @s_iir[1]; s2 = @s_iir[2]
        s3 = @s_iir[3]; s4 = @s_iir[4]; s5 = @s_iir[5]

        len.times do |k|
          in32 = in_buf[in_off + k].to_i32 << 10

          y = in32 &- s0
          x = SilkDecoder.smulwb(y, c0[0].to_i32)
          o1 = s0 &+ x
          s0 = in32 &+ x

          y = o1 &- s1
          x = SilkDecoder.smulwb(y, c0[1].to_i32)
          o2 = s1 &+ x
          s1 = o1 &+ x

          y = o2 &- s2
          x = SilkDecoder.smlawb(y, y, c0[2].to_i32)
          o1 = s2 &+ x
          s2 = o2 &+ x

          out_buf[out_off + 2 * k] = SilkDecoder.sat16(SilkDecoder.rshift_round(o1, 10))

          y = in32 &- s3
          x = SilkDecoder.smulwb(y, c1[0].to_i32)
          o1 = s3 &+ x
          s3 = in32 &+ x

          y = o1 &- s4
          x = SilkDecoder.smulwb(y, c1[1].to_i32)
          o2 = s4 &+ x
          s4 = o1 &+ x

          y = o2 &- s5
          x = SilkDecoder.smlawb(y, y, c1[2].to_i32)
          o1 = s5 &+ x
          s5 = o2 &+ x

          out_buf[out_off + 2 * k + 1] = SilkDecoder.sat16(SilkDecoder.rshift_round(o1, 10))
        end

        @s_iir[0] = s0; @s_iir[1] = s1; @s_iir[2] = s2
        @s_iir[3] = s3; @s_iir[4] = s4; @s_iir[5] = s5
      end

      private def fir_interpol(out_buf : Slice(Int16), out_pos : Int32, buf : Slice(Int16), max_idx : Int32, inc : Int32) : Int32
        fir = SilkTables::RESAMPLER_FRAC_FIR_12
        idx = 0
        while idx < max_idx
          ti = SilkDecoder.smulwb(idx & 0xFFFF, 12)
          b = idx >> 16
          f0 = fir[ti]
          f1 = fir[11 - ti]
          res = buf[b].to_i32 * f0[0].to_i32 +
                buf[b + 1].to_i32 * f0[1].to_i32 +
                buf[b + 2].to_i32 * f0[2].to_i32 +
                buf[b + 3].to_i32 * f0[3].to_i32 +
                buf[b + 4].to_i32 * f1[3].to_i32 +
                buf[b + 5].to_i32 * f1[2].to_i32 +
                buf[b + 6].to_i32 * f1[1].to_i32 +
                buf[b + 7].to_i32 * f1[0].to_i32
          out_buf[out_pos] = SilkDecoder.sat16(SilkDecoder.rshift_round(res, 15))
          out_pos += 1
          idx += inc
        end
        out_pos
      end
    end

    # --- Per-channel SILK Decoder State ---

    class ChannelState
      property fs_khz : Int32 = 0
      property nb_subfr : Int32 = 4
      property subfr_length : Int32 = 0
      property frame_length : Int32 = 0
      property ltp_mem_length : Int32 = 0
      property lpc_order : Int32 = 16
      property n_frames_per_packet : Int32 = 1
      property n_frames_decoded : Int32 = 0
      property prev_gain_q16 : Int32 = 65_536
      property last_gain_index : Int32 = 10
      property lag_prev : Int32 = 100
      property prev_signal_type : Int32 = SilkTables::TYPE_NO_VOICE_ACTIVITY
      property ec_prev_signal_type : Int32 = SilkTables::TYPE_NO_VOICE_ACTIVITY
      property ec_prev_lag_index : Int32 = 0
      property first_frame_after_reset : Int32 = 1
      property lbrr_flag : Int32 = 0

      # Decoded indices for current frame
      property signal_type : Int32 = 0
      property quant_offset_type : Int32 = 0
      property nlsf_interp_coef_q2 : Int32 = 4
      property lag_index : Int32 = 0
      property contour_index : Int32 = 0
      property per_index : Int32 = 0
      property ltp_scale_index : Int32 = 0
      property seed : Int32 = 0

      getter vad_flags : StaticArray(Int32, 3)
      getter lbrr_flags : StaticArray(Int32, 3)
      getter gains_indices : StaticArray(Int32, 4)
      getter nlsf_indices : StaticArray(Int32, 17)
      getter ltp_index : StaticArray(Int32, 4)
      getter prev_nlsf_q15 : StaticArray(Int16, 16)
      getter out_buf : Slice(Int16)
      getter s_lpc_q14_buf : StaticArray(Int32, 16)
      getter exc_q14 : Slice(Int32)
      getter resampler : Resampler

      def initialize
        @vad_flags = StaticArray(Int32, 3).new(0)
        @lbrr_flags = StaticArray(Int32, 3).new(0)
        @gains_indices = StaticArray(Int32, 4).new(0)
        @nlsf_indices = StaticArray(Int32, 17).new(0)
        @ltp_index = StaticArray(Int32, 4).new(0)
        @prev_nlsf_q15 = StaticArray(Int16, 16).new(0_i16)
        @out_buf = Slice(Int16).new(640, 0_i16) # 2 * MAX_FRAME_LENGTH (320)
        @s_lpc_q14_buf = StaticArray(Int32, 16).new(0)
        @exc_q14 = Slice(Int32).new(320, 0)
        @resampler = Resampler.new
      end

      def reset : Nil
        @fs_khz = 0
        @nb_subfr = 4
        @subfr_length = 0
        @frame_length = 0
        @ltp_mem_length = 0
        @lpc_order = 16
        @n_frames_per_packet = 1
        @n_frames_decoded = 0
        @prev_gain_q16 = 65_536
        @last_gain_index = 10
        @lag_prev = 100
        @prev_signal_type = SilkTables::TYPE_NO_VOICE_ACTIVITY
        @ec_prev_signal_type = SilkTables::TYPE_NO_VOICE_ACTIVITY
        @ec_prev_lag_index = 0
        @first_frame_after_reset = 1
        @lbrr_flag = 0
        @prev_nlsf_q15 = StaticArray(Int16, 16).new(0_i16)
        @out_buf.fill(0_i16)
        @s_lpc_q14_buf = StaticArray(Int32, 16).new(0)
        @exc_q14.fill(0)
      end

      def reset_side_prediction : Nil
        @out_buf.fill(0_i16)
        @s_lpc_q14_buf = StaticArray(Int32, 16).new(0)
        @lag_prev = 100
        @last_gain_index = 10
        @prev_signal_type = SilkTables::TYPE_NO_VOICE_ACTIVITY
        @first_frame_after_reset = 1
      end

      def configure_fs(fs_khz : Int32) : Nil
        @subfr_length = SilkTables::SUB_FRAME_LENGTH_MS * fs_khz
        new_frame_length = @nb_subfr * @subfr_length
        if @fs_khz != fs_khz
          @resampler.init(fs_khz)
          @ltp_mem_length = SilkTables::LTP_MEM_LENGTH_MS * fs_khz
          @lpc_order = (fs_khz == 16) ? SilkTables::MAX_LPC_ORDER : SilkTables::MIN_LPC_ORDER
          @first_frame_after_reset = 1
          @lag_prev = 100
          @last_gain_index = 10
          @prev_signal_type = SilkTables::TYPE_NO_VOICE_ACTIVITY
          @out_buf.fill(0_i16)
          @s_lpc_q14_buf = StaticArray(Int32, 16).new(0)
          @fs_khz = fs_khz
        end
        @frame_length = new_frame_length
      end

      def set_vad_flag(idx : Int32, val : Int32) : Nil
        @vad_flags[idx] = val
      end

      def set_lbrr_flag(idx : Int32, val : Int32) : Nil
        @lbrr_flags[idx] = val
      end

      def set_gain_index(idx : Int32, val : Int32) : Nil
        @gains_indices[idx] = val
      end

      def set_nlsf_index(idx : Int32, val : Int32) : Nil
        @nlsf_indices[idx] = val
      end

      def set_ltp_index(idx : Int32, val : Int32) : Nil
        @ltp_index[idx] = val
      end

      def set_prev_nlsf(idx : Int32, val : Int16) : Nil
        @prev_nlsf_q15[idx] = val
      end

      def set_s_lpc(idx : Int32, val : Int32) : Nil
        @s_lpc_q14_buf[idx] = val
      end
    end

    # --- Decoder Control (per frame) ---

    class FrameControl
      getter gains_q16 : StaticArray(Int32, 4)
      getter pred_coef_q12 : StaticArray(StaticArray(Int16, 16), 2)
      getter pitch_l : StaticArray(Int32, 4)
      getter ltp_coef_q14 : StaticArray(Int16, 20)
      property ltp_scale_q14 : Int32 = 0

      def initialize
        @gains_q16 = StaticArray(Int32, 4).new(0)
        @pred_coef_q12 = StaticArray(StaticArray(Int16, 16), 2).new(StaticArray(Int16, 16).new(0_i16))
        @pitch_l = StaticArray(Int32, 4).new(0)
        @ltp_coef_q14 = StaticArray(Int16, 20).new(0_i16)
      end

      def set_gain(k : Int32, v : Int32) : Nil
        @gains_q16[k] = v
      end

      def set_pred_coef(half : Int32, k : Int32, v : Int16) : Nil
        row = @pred_coef_q12[half]
        row[k] = v
        @pred_coef_q12[half] = row
      end

      def set_pitch_l(k : Int32, v : Int32) : Nil
        @pitch_l[k] = v
      end

      def set_ltp_coef(k : Int32, v : Int16) : Nil
        @ltp_coef_q14[k] = v
      end
    end

    getter channels : Int32

    @ch : StaticArray(ChannelState, 2)
    @n_channels_api : Int32 = 0
    @n_channels_internal : Int32 = 0
    @prev_decode_only_middle : Int32 = 0
    @stereo_pred_prev_q13 : StaticArray(Int32, 2)
    @stereo_s_mid : StaticArray(Int16, 2)
    @stereo_s_side : StaticArray(Int16, 2)

    def initialize(@channels : Int32)
      @ch = StaticArray[ChannelState.new, ChannelState.new]
      @stereo_pred_prev_q13 = StaticArray(Int32, 2).new(0)
      @stereo_s_mid = StaticArray(Int16, 2).new(0_i16)
      @stereo_s_side = StaticArray(Int16, 2).new(0_i16)
    end

    def reset : Nil
      @ch[0].reset
      @ch[1].reset
      @n_channels_api = 0
      @n_channels_internal = 0
      @prev_decode_only_middle = 0
      @stereo_pred_prev_q13 = StaticArray(Int32, 2).new(0)
      @stereo_s_mid = StaticArray(Int16, 2).new(0_i16)
      @stereo_s_side = StaticArray(Int16, 2).new(0_i16)
    end

    # Decodes one Opus SILK/Hybrid frame (10/20/40/60 ms -> 480/960/1920/2880 48 kHz samples)
    # into `pcm_out` (interleaved Int16 at 48 kHz, length `frame_size * @channels`).
    def decode_frame(
      dec : RangeDecoder,
      mode : Mode,
      bandwidth : Bandwidth,
      frame_size : Int32,
      stream_channels : Int32,
      pcm_out : Slice(Int16),
    ) : Int32
      payload_ms = (frame_size * 1000) // 48_000
      fs_khz = if mode == Mode::Hybrid
                 16
               else
                 case bandwidth
                 when Bandwidth::Narrowband then 8
                 when Bandwidth::Mediumband then 12
                 else                            16
                 end
               end

      decoded_samples = 0
      first_call = true
      while decoded_samples < frame_size
        n_out = decode_silk_subframe(
          dec, payload_ms, fs_khz, stream_channels, first_call,
          pcm_out + decoded_samples * @channels,
        )
        decoded_samples += n_out
        first_call = false
      end
      decoded_samples
    end

    private def decode_silk_subframe(
      dec : RangeDecoder,
      payload_ms : Int32,
      fs_khz : Int32,
      n_ch_internal : Int32,
      new_packet : Bool,
      pcm_out : Slice(Int16),
    ) : Int32
      if new_packet
        n_ch_internal.times do |n|
          st = @ch[n]
          st.n_frames_decoded = 0
          case payload_ms
          when 10
            st.n_frames_per_packet = 1
            st.nb_subfr = 2
          when 20
            st.n_frames_per_packet = 1
            st.nb_subfr = 4
          when 40
            st.n_frames_per_packet = 2
            st.nb_subfr = 4
          when 60
            st.n_frames_per_packet = 3
            st.nb_subfr = 4
          else
            raise Error.new("Unsupported SILK payload duration: #{payload_ms} ms")
          end
          st.configure_fs(fs_khz)
        end
      end

      if @channels == 2 && n_ch_internal == 2 && (@n_channels_api == 1 || @n_channels_internal == 1)
        @stereo_pred_prev_q13 = StaticArray(Int32, 2).new(0)
        @stereo_s_side = StaticArray(Int16, 2).new(0_i16)
        @ch[1].resampler.copy_from(@ch[0].resampler)
      end
      @n_channels_api = @channels
      @n_channels_internal = n_ch_internal

      ms_pred_q13 = StaticArray(Int32, 2).new(0)
      decode_only_middle = 0

      if @ch[0].n_frames_decoded == 0
        # VAD flags and LBRR flag
        n_ch_internal.times do |n|
          st = @ch[n]
          st.n_frames_per_packet.times do |i|
            st.set_vad_flag(i, dec.decode_bit_logp(1))
          end
          st.lbrr_flag = dec.decode_bit_logp(1)
        end

        # Per-frame LBRR flags
        n_ch_internal.times do |n|
          st = @ch[n]
          3.times { |i| st.set_lbrr_flag(i, 0) }
          if st.lbrr_flag != 0
            if st.n_frames_per_packet == 1
              st.set_lbrr_flag(0, 1)
            else
              icdf = st.n_frames_per_packet == 2 ? SilkTables::LBRR_FLAGS_2_ICDF : SilkTables::LBRR_FLAGS_3_ICDF
              sym = dec.decode_icdf(icdf, 8) + 1
              st.n_frames_per_packet.times { |i| st.set_lbrr_flag(i, (sym >> i) & 1) }
            end
          end
        end

        # Skip LBRR payloads during normal decoding
        @ch[0].n_frames_per_packet.times do |i|
          n_ch_internal.times do |n|
            st = @ch[n]
            next if st.lbrr_flags[i] == 0
            dummy_pulses = Slice(Int16).new(336, 0_i16)
            if n_ch_internal == 2 && n == 0
              stereo_decode_pred(dec, pointerof(ms_pred_q13))
              if @ch[1].lbrr_flags[i] == 0
                decode_only_middle = dec.decode_icdf(SilkTables::STEREO_ONLY_CODE_MID_ICDF, 8)
              end
            end
            cond = (i > 0 && st.lbrr_flags[i - 1] != 0) ? SilkTables::CODE_CONDITIONALLY : SilkTables::CODE_INDEPENDENTLY
            decode_indices(st, dec, i, true, cond)
            decode_pulses(dec, dummy_pulses, st.signal_type, st.quant_offset_type, st.frame_length)
          end
        end
      end

      # Stereo MS predictor for current frame
      if n_ch_internal == 2
        stereo_decode_pred(dec, pointerof(ms_pred_q13))
        if @ch[1].vad_flags[@ch[0].n_frames_decoded] == 0
          decode_only_middle = dec.decode_icdf(SilkTables::STEREO_ONLY_CODE_MID_ICDF, 8)
        else
          decode_only_middle = 0
        end
      end

      if n_ch_internal == 2 && decode_only_middle == 0 && @prev_decode_only_middle == 1
        @ch[1].reset_side_prediction
      end

      fl = @ch[0].frame_length
      out_tmp0 = Slice(Int16).new(fl + 2, 0_i16)
      out_tmp1 = Slice(Int16).new(fl + 2, 0_i16)
      has_side = decode_only_middle == 0

      n_ch_internal.times do |n|
        st = @ch[n]
        buf = n == 0 ? out_tmp0 : out_tmp1
        if n == 0 || has_side
          frame_idx = @ch[0].n_frames_decoded - n
          cond = if frame_idx <= 0
                   SilkTables::CODE_INDEPENDENTLY
                 elsif n > 0 && @prev_decode_only_middle != 0
                   SilkTables::CODE_INDEPENDENTLY_NO_LTP_SCALING
                 else
                   SilkTables::CODE_CONDITIONALLY
                 end
          decode_channel_frame(st, dec, buf + 2, cond)
        else
          (buf + 2)[0, fl].fill(0_i16)
        end
        st.n_frames_decoded += 1
      end

      if @channels == 2 && n_ch_internal == 2
        stereo_ms_to_lr(out_tmp0, out_tmp1, ms_pred_q13, @ch[0].fs_khz, fl)
      else
        out_tmp0[0] = @stereo_s_mid[0]
        out_tmp0[1] = @stereo_s_mid[1]
        @stereo_s_mid[0] = out_tmp0[fl]
        @stereo_s_mid[1] = out_tmp0[fl + 1]
      end

      n_out_48k = (fl * 48) // @ch[0].fs_khz
      resamp_buf = Slice(Int16).new(n_out_48k, 0_i16)

      if @channels == 2 && n_ch_internal == 2
        2.times do |n|
          src = n == 0 ? out_tmp0 : out_tmp1
          @ch[n].resampler.process(resamp_buf, src, 1, fl)
          n_out_48k.times { |i| pcm_out[i * 2 + n] = resamp_buf[i] }
        end
      elsif @channels == 2 && n_ch_internal == 1
        @ch[0].resampler.process(resamp_buf, out_tmp0, 1, fl)
        n_out_48k.times do |i|
          v = resamp_buf[i]
          pcm_out[i * 2] = v
          pcm_out[i * 2 + 1] = v
        end
      elsif @channels == 1 && n_ch_internal == 2
        # Mid channel only (already in out_tmp0[1..fl])
        @ch[0].resampler.process(resamp_buf, out_tmp0, 1, fl)
        n_out_48k.times { |i| pcm_out[i] = resamp_buf[i] }
      else
        @ch[0].resampler.process(resamp_buf, out_tmp0, 1, fl)
        n_out_48k.times { |i| pcm_out[i] = resamp_buf[i] }
      end

      @prev_decode_only_middle = decode_only_middle
      n_out_48k
    end

    private def stereo_decode_pred(dec : RangeDecoder, pred_ptr : Pointer(StaticArray(Int32, 2))) : Nil
      n = dec.decode_icdf(SilkTables::STEREO_PRED_JOINT_ICDF, 8)
      ix02 = n.tdiv(5)
      ix12 = n - 5 * ix02
      ix00 = dec.decode_icdf(SilkTables::UNIFORM3_ICDF, 8) + 3 * ix02
      ix01 = dec.decode_icdf(SilkTables::UNIFORM5_ICDF, 8)
      ix10 = dec.decode_icdf(SilkTables::UNIFORM3_ICDF, 8) + 3 * ix12
      ix11 = dec.decode_icdf(SilkTables::UNIFORM5_ICDF, 8)

      step_scale = 6554 # SILK_FIX_CONST(0.5 / 5, 16)
      low0 = SilkTables::STEREO_PRED_QUANT_Q13[ix00].to_i32
      step0 = SilkDecoder.smulwb(SilkTables::STEREO_PRED_QUANT_Q13[ix00 + 1].to_i32 - low0, step_scale)
      p0 = low0 + step0 * (2 * ix01 + 1)

      low1 = SilkTables::STEREO_PRED_QUANT_Q13[ix10].to_i32
      step1 = SilkDecoder.smulwb(SilkTables::STEREO_PRED_QUANT_Q13[ix10 + 1].to_i32 - low1, step_scale)
      p1 = low1 + step1 * (2 * ix11 + 1)

      pred = pred_ptr.value
      pred[0] = p0 - p1
      pred[1] = p1
      pred_ptr.value = pred
    end

    private def stereo_ms_to_lr(
      x1 : Slice(Int16),
      x2 : Slice(Int16),
      pred_q13 : StaticArray(Int32, 2),
      fs_khz : Int32,
      frame_length : Int32,
    ) : Nil
      x1[0] = @stereo_s_mid[0]
      x1[1] = @stereo_s_mid[1]
      x2[0] = @stereo_s_side[0]
      x2[1] = @stereo_s_side[1]
      @stereo_s_mid[0] = x1[frame_length]
      @stereo_s_mid[1] = x1[frame_length + 1]
      @stereo_s_side[0] = x2[frame_length]
      @stereo_s_side[1] = x2[frame_length + 1]

      pred0 = @stereo_pred_prev_q13[0]
      pred1 = @stereo_pred_prev_q13[1]
      interp_len = SilkTables::STEREO_INTERP_LEN_MS * fs_khz
      denom_q16 = (1_i32 << 16).tdiv(interp_len)
      delta0 = SilkDecoder.rshift_round((pred_q13[0] - pred0) * denom_q16, 16)
      delta1 = SilkDecoder.rshift_round((pred_q13[1] - pred1) * denom_q16, 16)

      interp_len.times do |n|
        pred0 += delta0
        pred1 += delta1
        sum = ((x1[n].to_i32 + x1[n + 2].to_i32) + (x1[n + 1].to_i32 << 1)) << 9
        sum = SilkDecoder.smlawb(x2[n + 1].to_i32 << 8, sum, pred0)
        sum = SilkDecoder.smlawb(sum, x1[n + 1].to_i32 << 11, pred1)
        x2[n + 1] = SilkDecoder.sat16(SilkDecoder.rshift_round(sum, 8))
      end

      pred0 = pred_q13[0]
      pred1 = pred_q13[1]
      (interp_len...frame_length).each do |n|
        sum = ((x1[n].to_i32 + x1[n + 2].to_i32) + (x1[n + 1].to_i32 << 1)) << 9
        sum = SilkDecoder.smlawb(x2[n + 1].to_i32 << 8, sum, pred0)
        sum = SilkDecoder.smlawb(sum, x1[n + 1].to_i32 << 11, pred1)
        x2[n + 1] = SilkDecoder.sat16(SilkDecoder.rshift_round(sum, 8))
      end

      @stereo_pred_prev_q13[0] = pred_q13[0]
      @stereo_pred_prev_q13[1] = pred_q13[1]

      frame_length.times do |n|
        m = x1[n + 1].to_i32
        s = x2[n + 1].to_i32
        x1[n + 1] = SilkDecoder.sat16(m + s)
        x2[n + 1] = SilkDecoder.sat16(m - s)
      end
    end

    private def decode_channel_frame(st : ChannelState, dec : RangeDecoder, p_out : Slice(Int16), cond_coding : Int32) : Nil
      l = st.frame_length
      ctrl = FrameControl.new
      pulses = Slice(Int16).new((l + 15) & ~15, 0_i16)

      decode_indices(st, dec, st.n_frames_decoded, false, cond_coding)
      decode_pulses(dec, pulses, st.signal_type, st.quant_offset_type, l)
      decode_parameters(st, ctrl, cond_coding)
      decode_core(st, ctrl, p_out, pulses)

      st.prev_signal_type = st.signal_type
      st.first_frame_after_reset = 0

      # Update out_buf history
      mv_len = st.ltp_mem_length - l
      st.out_buf.move_from((st.out_buf + l).to_unsafe, mv_len) if mv_len > 0
      (st.out_buf + mv_len).copy_from(p_out.to_unsafe, l)

      st.lag_prev = ctrl.pitch_l[st.nb_subfr - 1]
    end

    private def decode_indices(
      st : ChannelState,
      dec : RangeDecoder,
      frame_index : Int32,
      decode_lbrr : Bool,
      cond_coding : Int32,
    ) : Nil
      ix = if decode_lbrr || st.vad_flags[frame_index] != 0
             dec.decode_icdf(SilkTables::TYPE_OFFSET_VAD_ICDF, 8) + 2
           else
             dec.decode_icdf(SilkTables::TYPE_OFFSET_NO_VAD_ICDF, 8)
           end
      st.signal_type = ix >> 1
      st.quant_offset_type = ix & 1

      # Gains
      if cond_coding == SilkTables::CODE_CONDITIONALLY
        st.set_gain_index(0, dec.decode_icdf(SilkTables::DELTA_GAIN_ICDF, 8))
      else
        msb = dec.decode_icdf(SilkTables::GAIN_ICDF[st.signal_type], 8) << 3
        lsb = dec.decode_icdf(SilkTables::UNIFORM8_ICDF, 8)
        st.set_gain_index(0, msb + lsb)
      end
      (1...st.nb_subfr).each do |i|
        st.set_gain_index(i, dec.decode_icdf(SilkTables::DELTA_GAIN_ICDF, 8))
      end

      # NLSF indices
      is_wb = st.lpc_order == 16
      cb1_icdf = is_wb ? SilkTables::NLSF_CB1_ICDF_WB.to_slice : SilkTables::NLSF_CB1_ICDF_NB_MB.to_slice
      ec_icdf = is_wb ? SilkTables::NLSF_EC_ICDF_WB.to_slice : SilkTables::NLSF_EC_ICDF_NB_MB.to_slice

      cb1_idx = dec.decode_icdf(cb1_icdf, 8, (st.signal_type >> 1) * 32)
      st.set_nlsf_index(0, cb1_idx)

      ec_ix = StaticArray(Int32, 16).new(0)
      pred_q8 = StaticArray(UInt8, 16).new(0_u8)
      nlsf_unpack(ec_ix.to_slice, pred_q8.to_slice, is_wb, cb1_idx)

      st.lpc_order.times do |i|
        v = dec.decode_icdf(ec_icdf, 8, ec_ix[i])
        if v == 0
          v -= dec.decode_icdf(SilkTables::NLSF_EXT_ICDF, 8)
        elsif v == 2 * SilkTables::NLSF_QUANT_MAX_AMPLITUDE
          v += dec.decode_icdf(SilkTables::NLSF_EXT_ICDF, 8)
        end
        st.set_nlsf_index(i + 1, v - SilkTables::NLSF_QUANT_MAX_AMPLITUDE)
      end

      st.nlsf_interp_coef_q2 = if st.nb_subfr == SilkTables::MAX_NB_SUBFR
                                 dec.decode_icdf(SilkTables::NLSF_INTERP_COEF_ICDF, 8)
                               else
                                 4
                               end

      if st.signal_type == SilkTables::TYPE_VOICED
        decode_abs = true
        if cond_coding == SilkTables::CODE_CONDITIONALLY && st.ec_prev_signal_type == SilkTables::TYPE_VOICED
          delta_lag = dec.decode_icdf(SilkTables::PITCH_DELTA_ICDF, 8)
          if delta_lag > 0
            st.lag_index = st.ec_prev_lag_index + (delta_lag - 9)
            decode_abs = false
          end
        end
        if decode_abs
          hi = dec.decode_icdf(SilkTables::PITCH_LAG_ICDF, 8) * (st.fs_khz >> 1)
          low_icdf = case st.fs_khz
                     when 16 then SilkTables::UNIFORM8_ICDF.to_slice
                     when 12 then SilkTables::UNIFORM6_ICDF.to_slice
                     else         SilkTables::UNIFORM4_ICDF.to_slice
                     end
          st.lag_index = hi + dec.decode_icdf(low_icdf, 8)
        end
        st.ec_prev_lag_index = st.lag_index

        contour_icdf = if st.fs_khz == 8
                         st.nb_subfr == 4 ? SilkTables::PITCH_CONTOUR_NB_ICDF.to_slice : SilkTables::PITCH_CONTOUR_10MS_NB_ICDF.to_slice
                       else
                         st.nb_subfr == 4 ? SilkTables::PITCH_CONTOUR_ICDF.to_slice : SilkTables::PITCH_CONTOUR_10MS_ICDF.to_slice
                       end
        st.contour_index = dec.decode_icdf(contour_icdf, 8)

        st.per_index = dec.decode_icdf(SilkTables::LTP_PER_INDEX_ICDF, 8)
        ltp_icdf = case st.per_index
                   when 0 then SilkTables::LTP_GAIN_ICDF_0.to_slice
                   when 1 then SilkTables::LTP_GAIN_ICDF_1.to_slice
                   else        SilkTables::LTP_GAIN_ICDF_2.to_slice
                   end
        st.nb_subfr.times { |k| st.set_ltp_index(k, dec.decode_icdf(ltp_icdf, 8)) }

        st.ltp_scale_index = if cond_coding == SilkTables::CODE_INDEPENDENTLY
                               dec.decode_icdf(SilkTables::LTPSCALE_ICDF, 8)
                             else
                               0
                             end
      end

      st.ec_prev_signal_type = st.signal_type
      st.seed = dec.decode_icdf(SilkTables::UNIFORM4_ICDF, 8)
    end

    private def decode_pulses(
      dec : RangeDecoder,
      pulses : Slice(Int16),
      signal_type : Int32,
      quant_offset_type : Int32,
      frame_length : Int32,
    ) : Nil
      rate_level = dec.decode_icdf(SilkTables::RATE_LEVELS_ICDF[signal_type >> 1], 8)
      iter = frame_length >> 4
      iter += 1 if iter * 16 < frame_length

      sum_pulses = StaticArray(Int32, 20).new(0)
      n_lshifts = StaticArray(Int32, 20).new(0)
      cdf = SilkTables::PULSES_PER_BLOCK_ICDF[rate_level]
      last_cdf = SilkTables::PULSES_PER_BLOCK_ICDF[SilkTables::N_RATE_LEVELS - 1]

      iter.times do |i|
        sp = dec.decode_icdf(cdf, 8)
        ls = 0
        while sp == SilkTables::SILK_MAX_PULSES + 1
          ls += 1
          sp = dec.decode_icdf(last_cdf, 8, ls == 10 ? 1 : 0)
        end
        sum_pulses[i] = sp
        n_lshifts[i] = ls
      end

      iter.times do |i|
        off = i * 16
        if sum_pulses[i] > 0
          shell_decoder(pulses, off, dec, sum_pulses[i])
        else
          16.times { |k| pulses[off + k] = 0_i16 }
        end
      end

      iter.times do |i|
        ls = n_lshifts[i]
        next if ls == 0
        off = i * 16
        16.times do |k|
          abs_q = pulses[off + k].to_i32
          ls.times do
            abs_q = (abs_q << 1) + dec.decode_icdf(SilkTables::LSB_ICDF, 8)
          end
          pulses[off + k] = abs_q.to_i16
        end
        sum_pulses[i] |= ls << 5
      end

      # Decode signs
      icdf = StaticArray[0_u8, 0_u8]
      sign_base = 7 * (quant_offset_type + (signal_type << 1))
      sign_blocks = (frame_length + 8) >> 4
      sign_blocks.times do |i|
        p = sum_pulses[i]
        next if p <= 0
        icdf[0] = SilkTables::SIGN_ICDF[sign_base + Math.min(p & 0x1F, 6)]
        off = i * 16
        16.times do |j|
          if pulses[off + j] > 0
            s = (dec.decode_icdf(icdf, 8) << 1) - 1
            pulses[off + j] = (pulses[off + j].to_i32 * s).to_i16
          end
        end
      end
    end

    private def shell_split(dec : RangeDecoder, p : Int32, table : Indexable(UInt8)) : {Int16, Int16}
      return {0_i16, 0_i16} if p <= 0
      c1 = dec.decode_icdf(table, 8, SilkTables::SHELL_CODE_OFFSETS[p].to_i32)
      {c1.to_i16, (p - c1).to_i16}
    end

    private def shell_decoder(pulses : Slice(Int16), off : Int32, dec : RangeDecoder, pulses4 : Int32) : Nil
      p30, p31 = shell_split(dec, pulses4, SilkTables::SHELL_CODE_TABLE3)
      p20, p21 = shell_split(dec, p30.to_i32, SilkTables::SHELL_CODE_TABLE2)

      p10, p11 = shell_split(dec, p20.to_i32, SilkTables::SHELL_CODE_TABLE1)
      pulses[off + 0], pulses[off + 1] = shell_split(dec, p10.to_i32, SilkTables::SHELL_CODE_TABLE0)
      pulses[off + 2], pulses[off + 3] = shell_split(dec, p11.to_i32, SilkTables::SHELL_CODE_TABLE0)

      p12, p13 = shell_split(dec, p21.to_i32, SilkTables::SHELL_CODE_TABLE1)
      pulses[off + 4], pulses[off + 5] = shell_split(dec, p12.to_i32, SilkTables::SHELL_CODE_TABLE0)
      pulses[off + 6], pulses[off + 7] = shell_split(dec, p13.to_i32, SilkTables::SHELL_CODE_TABLE0)

      p22, p23 = shell_split(dec, p31.to_i32, SilkTables::SHELL_CODE_TABLE2)

      p14, p15 = shell_split(dec, p22.to_i32, SilkTables::SHELL_CODE_TABLE1)
      pulses[off + 8], pulses[off + 9] = shell_split(dec, p14.to_i32, SilkTables::SHELL_CODE_TABLE0)
      pulses[off + 10], pulses[off + 11] = shell_split(dec, p15.to_i32, SilkTables::SHELL_CODE_TABLE0)

      p16, p17 = shell_split(dec, p23.to_i32, SilkTables::SHELL_CODE_TABLE1)
      pulses[off + 12], pulses[off + 13] = shell_split(dec, p16.to_i32, SilkTables::SHELL_CODE_TABLE0)
      pulses[off + 14], pulses[off + 15] = shell_split(dec, p17.to_i32, SilkTables::SHELL_CODE_TABLE0)
    end

    private def nlsf_unpack(ec_ix : Slice(Int32), pred_q8 : Slice(UInt8), is_wb : Bool, cb1_index : Int32) : Nil
      order = is_wb ? 16 : 10
      ec_sel = is_wb ? SilkTables::NLSF_EC_SEL_WB.to_slice : SilkTables::NLSF_EC_SEL_NB_MB.to_slice
      pred_tab = is_wb ? SilkTables::NLSF_PRED_WB_Q8.to_slice : SilkTables::NLSF_PRED_NB_MB_Q8.to_slice
      sel_pos = cb1_index * (order >> 1)
      i = 0
      while i < order
        entry = ec_sel[sel_pos].to_i32
        sel_pos += 1
        ec_ix[i] = ((entry >> 1) & 7) * (2 * SilkTables::NLSF_QUANT_MAX_AMPLITUDE + 1)
        pred_q8[i] = pred_tab[i + (entry & 1) * (order - 1)]
        ec_ix[i + 1] = ((entry >> 5) & 7) * (2 * SilkTables::NLSF_QUANT_MAX_AMPLITUDE + 1)
        pred_q8[i + 1] = pred_tab[i + ((entry >> 4) & 1) * (order - 1) + 1]
        i += 2
      end
    end

    private def decode_parameters(st : ChannelState, ctrl : FrameControl, cond_coding : Int32) : Nil
      # Dequantize gains
      offset = ((SilkTables::MIN_QGAIN_DB * 128) // 6) + 16 * 128
      inv_scale_q16 = (65_536 * (((SilkTables::MAX_QGAIN_DB - SilkTables::MIN_QGAIN_DB) * 128) // 6)) // (SilkTables::N_LEVELS_QGAIN - 1)
      prev_ind = st.last_gain_index
      conditional = cond_coding == SilkTables::CODE_CONDITIONALLY

      st.nb_subfr.times do |k|
        if k == 0 && !conditional
          prev_ind = Math.max(st.gains_indices[k], prev_ind - 16)
        else
          ind_tmp = st.gains_indices[k] + SilkTables::MIN_DELTA_GAIN_QUANT
          dbl_thresh = 2 * SilkTables::MAX_DELTA_GAIN_QUANT - SilkTables::N_LEVELS_QGAIN + prev_ind
          if ind_tmp > dbl_thresh
            prev_ind += (ind_tmp << 1) - dbl_thresh
          else
            prev_ind += ind_tmp
          end
        end
        prev_ind = prev_ind.clamp(0, SilkTables::N_LEVELS_QGAIN - 1)
        log_gain = Math.min(SilkDecoder.smulwb(inv_scale_q16, prev_ind) + offset, 3967)
        ctrl.set_gain(k, SilkDecoder.log2lin(log_gain))
      end
      st.last_gain_index = prev_ind

      # Decode NLSFs -> LPC coefficients
      order = st.lpc_order
      nlsf_q15 = StaticArray(Int16, 16).new(0_i16)
      nlsf_decode(nlsf_q15.to_slice, st.nlsf_indices, order == 16)

      a1 = StaticArray(Int16, 16).new(0_i16)
      nlsf2a(a1.to_slice, nlsf_q15.to_slice, order)
      order.times { |i| ctrl.set_pred_coef(1, i, a1[i]) }

      st.nlsf_interp_coef_q2 = 4 if st.first_frame_after_reset == 1

      if st.nlsf_interp_coef_q2 < 4
        nlsf0_q15 = StaticArray(Int16, 16).new(0_i16)
        order.times do |i|
          prev_v = st.prev_nlsf_q15[i].to_i32
          diff = nlsf_q15[i].to_i32 - prev_v
          nlsf0_q15[i] = (prev_v + ((st.nlsf_interp_coef_q2 * diff) >> 2)).to_i16
        end
        a0 = StaticArray(Int16, 16).new(0_i16)
        nlsf2a(a0.to_slice, nlsf0_q15.to_slice, order)
        order.times { |i| ctrl.set_pred_coef(0, i, a0[i]) }
      else
        order.times { |i| ctrl.set_pred_coef(0, i, a1[i]) }
      end
      order.times { |i| st.set_prev_nlsf(i, nlsf_q15[i]) }

      if st.signal_type == SilkTables::TYPE_VOICED
        # Pitch lags
        min_lag = SilkTables::PE_MIN_LAG_MS * st.fs_khz
        max_lag = SilkTables::PE_MAX_LAG_MS * st.fs_khz
        lag = min_lag + st.lag_index
        st.nb_subfr.times do |k|
          off_val = if st.fs_khz == 8
                      st.nb_subfr == 4 ? SilkTables::CB_LAGS_STAGE2[k][st.contour_index].to_i32 : SilkTables::CB_LAGS_STAGE2_10MS[k][st.contour_index].to_i32
                    else
                      st.nb_subfr == 4 ? SilkTables::CB_LAGS_STAGE3[k][st.contour_index].to_i32 : SilkTables::CB_LAGS_STAGE3_10MS[k][st.contour_index].to_i32
                    end
          ctrl.set_pitch_l(k, (lag + off_val).clamp(min_lag, max_lag))
        end

        # LTP gains
        vq = case st.per_index
             when 0 then SilkTables::LTP_VQ_0_Q7.to_slice
             when 1 then SilkTables::LTP_VQ_1_Q7.to_slice
             else        SilkTables::LTP_VQ_2_Q7.to_slice
             end
        st.nb_subfr.times do |k|
          ix = st.ltp_index[k]
          SilkTables::LTP_ORDER.times do |i|
            ctrl.set_ltp_coef(k * SilkTables::LTP_ORDER + i, (vq[ix * SilkTables::LTP_ORDER + i].to_i32 << 7).to_i16)
          end
        end
        ctrl.ltp_scale_q14 = SilkTables::LTP_SCALES_Q14[st.ltp_scale_index].to_i32
      else
        4.times { |k| ctrl.set_pitch_l(k, 0) }
        20.times { |k| ctrl.set_ltp_coef(k, 0_i16) }
        st.per_index = 0
        ctrl.ltp_scale_q14 = 0
      end
    end

    private def nlsf_decode(p_nlsf_q15 : Slice(Int16), indices : StaticArray(Int32, 17), is_wb : Bool) : Nil
      order = is_wb ? 16 : 10
      step_q16 = is_wb ? SilkTables::NLSF_STEP_WB_Q16 : SilkTables::NLSF_STEP_NB_MB_Q16
      cb1_q8 = is_wb ? SilkTables::NLSF_CB1_WB_Q8.to_slice : SilkTables::NLSF_CB1_NB_MB_Q8.to_slice
      cb1_wgt = is_wb ? SilkTables::NLSF_CB1_WGT_WB_Q9.to_slice : SilkTables::NLSF_CB1_WGT_NB_MB_Q9.to_slice
      delta_min = is_wb ? SilkTables::NLSF_DELTA_MIN_WB_Q15.to_slice : SilkTables::NLSF_DELTA_MIN_NB_MB_Q15.to_slice

      ec_ix = StaticArray(Int32, 16).new(0)
      pred_q8 = StaticArray(UInt8, 16).new(0_u8)
      nlsf_unpack(ec_ix.to_slice, pred_q8.to_slice, is_wb, indices[0])

      # Predictive residual dequantizer
      res_q10 = StaticArray(Int32, 16).new(0)
      out_q10 = 0
      i = order - 1
      while i >= 0
        pred_q10 = (out_q10 * pred_q8[i].to_i32) >> 8
        out_q10 = indices[i + 1] << 10
        if out_q10 > 0
          out_q10 -= SilkTables::NLSF_QUANT_LEVEL_ADJ_Q10
        elsif out_q10 < 0
          out_q10 += SilkTables::NLSF_QUANT_LEVEL_ADJ_Q10
        end
        out_q10 = SilkDecoder.smlawb(pred_q10, out_q10, step_q16)
        res_q10[i] = out_q10
        i -= 1
      end

      base = indices[0] * order
      order.times do |j|
        tmp = (res_q10[j] << 14).tdiv(cb1_wgt[base + j].to_i32) + (cb1_q8[base + j].to_i32 << 7)
        p_nlsf_q15[j] = tmp.clamp(0, 32_767).to_i16
      end

      nlsf_stabilize(p_nlsf_q15, delta_min, order)
    end

    private def nlsf_stabilize(nlsf : Slice(Int16), delta_min : Slice(Int16), l : Int32) : Nil
      20.times do
        min_diff = nlsf[0].to_i32 - delta_min[0].to_i32
        idx = 0
        (1...l).each do |i|
          diff = nlsf[i].to_i32 - (nlsf[i - 1].to_i32 + delta_min[i].to_i32)
          if diff < min_diff
            min_diff = diff
            idx = i
          end
        end
        diff = 32_768 - (nlsf[l - 1].to_i32 + delta_min[l].to_i32)
        if diff < min_diff
          min_diff = diff
          idx = l
        end

        return if min_diff >= 0

        if idx == 0
          nlsf[0] = delta_min[0]
        elsif idx == l
          nlsf[l - 1] = (32_768 - delta_min[l].to_i32).to_i16
        else
          min_c = 0
          idx.times { |k| min_c += delta_min[k].to_i32 }
          min_c += delta_min[idx].to_i32 >> 1
          max_c = 32_768
          k = l
          while k > idx
            max_c -= delta_min[k].to_i32
            k -= 1
          end
          max_c -= delta_min[idx].to_i32 >> 1
          center = SilkDecoder.rshift_round(nlsf[idx - 1].to_i32 + nlsf[idx].to_i32, 1).clamp(min_c, max_c)
          nlsf[idx - 1] = (center - (delta_min[idx].to_i32 >> 1)).to_i16
          nlsf[idx] = (nlsf[idx - 1].to_i32 + delta_min[idx].to_i32).to_i16
        end
      end

      # Fallback insertion sort + clamp
      (1...l).each do |i|
        val = nlsf[i]
        j = i - 1
        while j >= 0 && nlsf[j] > val
          nlsf[j + 1] = nlsf[j]
          j -= 1
        end
        nlsf[j + 1] = val
      end
      nlsf[0] = Math.max(nlsf[0].to_i32, delta_min[0].to_i32).to_i16
      (1...l).each do |i|
        nlsf[i] = Math.max(nlsf[i].to_i32, SilkDecoder.sat16(nlsf[i - 1].to_i32 + delta_min[i].to_i32).to_i32).to_i16
      end
      nlsf[l - 1] = Math.min(nlsf[l - 1].to_i32, 32_768 - delta_min[l].to_i32).to_i16
      i = l - 2
      while i >= 0
        nlsf[i] = Math.min(nlsf[i].to_i32, nlsf[i + 1].to_i32 - delta_min[i + 1].to_i32).to_i16
        i -= 1
      end
    end

    ORDERING_16 = StaticArray[0, 15, 8, 7, 4, 11, 12, 3, 2, 13, 10, 5, 6, 9, 14, 1]
    ORDERING_10 = StaticArray[0, 9, 6, 3, 4, 5, 8, 1, 2, 7]

    private def nlsf2a_find_poly(poly : Slice(Int32), c_lsf : Slice(Int32), offset : Int32, dd : Int32) : Nil
      poly[0] = 1_i32 << 16
      poly[1] = -c_lsf[offset]
      (1...dd).each do |k|
        ftmp = c_lsf[offset + 2 * k]
        poly[k + 1] = (poly[k - 1] << 1) - SilkDecoder.rshift_round64(ftmp.to_i64 * poly[k].to_i64, 16).to_i32
        n = k
        while n > 1
          poly[n] += poly[n - 2] - SilkDecoder.rshift_round64(ftmp.to_i64 * poly[n - 1].to_i64, 16).to_i32
          n -= 1
        end
        poly[1] -= ftmp
      end
    end

    private def nlsf2a(a_q12 : Slice(Int16), nlsf : Slice(Int16), d : Int32) : Nil
      cos_lsf = StaticArray(Int32, 16).new(0)
      p_poly = StaticArray(Int32, 9).new(0)
      q_poly = StaticArray(Int32, 9).new(0)
      a32_qa1 = StaticArray(Int32, 16).new(0)

      d.times do |k|
        f_int = nlsf[k].to_i32 >> 8
        f_frac = nlsf[k].to_i32 - (f_int << 8)
        cos_val = SilkTables::LSF_COS_TAB_Q12[f_int].to_i32
        delta = SilkTables::LSF_COS_TAB_Q12[f_int + 1].to_i32 - cos_val
        ord = d == 16 ? ORDERING_16[k] : ORDERING_10[k]
        cos_lsf[ord] = SilkDecoder.rshift_round((cos_val << 8) + delta * f_frac, 4)
      end

      dd = d >> 1
      nlsf2a_find_poly(p_poly.to_slice, cos_lsf.to_slice, 0, dd)
      nlsf2a_find_poly(q_poly.to_slice, cos_lsf.to_slice, 1, dd)

      dd.times do |k|
        ptmp = p_poly[k + 1] + p_poly[k]
        qtmp = q_poly[k + 1] - q_poly[k]
        a32_qa1[k] = -qtmp - ptmp
        a32_qa1[d - k - 1] = qtmp - ptmp
      end

      lpc_fit(a_q12, a32_qa1.to_slice, d)

      16.times do |i|
        break if lpc_inverse_pred_gain(a_q12, d) != 0
        bwexpander_32(a32_qa1.to_slice, d, 65_536 - (2 << i))
        d.times { |k| a_q12[k] = SilkDecoder.rshift_round(a32_qa1[k], 5).to_i16 }
      end
    end

    private def lpc_fit(a_q12 : Slice(Int16), a_qin : Slice(Int32), d : Int32) : Nil
      iters = 0
      while iters < 10
        maxabs = 0
        idx = 0
        d.times do |k|
          av = a_qin[k].abs
          if av > maxabs
            maxabs = av
            idx = k
          end
        end
        maxabs = SilkDecoder.rshift_round(maxabs, 5)
        if maxabs > 32_767
          maxabs = Math.min(maxabs, 163_838)
          chirp_q16 = 65_470 - ((maxabs - 32_767) << 14).tdiv((maxabs * (idx + 1)) >> 2)
          bwexpander_32(a_qin, d, chirp_q16)
        else
          break
        end
        iters += 1
      end

      if iters == 10
        d.times do |k|
          a_q12[k] = SilkDecoder.sat16(SilkDecoder.rshift_round(a_qin[k], 5))
          a_qin[k] = a_q12[k].to_i32 << 5
        end
      else
        d.times { |k| a_q12[k] = SilkDecoder.rshift_round(a_qin[k], 5).to_i16 }
      end
    end

    private def bwexpander_32(ar : Slice(Int32), d : Int32, chirp_q16 : Int32) : Nil
      c_m1 = chirp_q16 - 65_536
      (d - 1).times do |i|
        ar[i] = SilkDecoder.smulww(chirp_q16, ar[i])
        chirp_q16 += SilkDecoder.rshift_round(chirp_q16 * c_m1, 16)
      end
      ar[d - 1] = SilkDecoder.smulww(chirp_q16, ar[d - 1])
    end

    private def lpc_inverse_pred_gain(a_q12 : Slice(Int16), order : Int32) : Int32
      a_qa = StaticArray(Int32, 16).new(0)
      dc = 0
      order.times do |k|
        dc += a_q12[k].to_i32
        a_qa[k] = a_q12[k].to_i32 << 12
      end
      return 0 if dc >= 4096

      a_limit = 16_773_022   # floor(0.99975 * (1 << 24) + 0.5)
      min_inv_gain = 107_374 # floor((1.0 / 1e4) * (1 << 30) + 0.5)
      inv_gain_q30 = 1_i32 << 30

      k = order - 1
      while k > 0
        return 0 if a_qa[k] > a_limit || a_qa[k] < -a_limit
        rc_q31 = -(a_qa[k] << 7)
        rc_mult1 = (1_i32 << 30) - SilkDecoder.smmul(rc_q31, rc_q31)
        inv_gain_q30 = SilkDecoder.smmul(inv_gain_q30, rc_mult1) << 2
        return 0 if inv_gain_q30 < min_inv_gain

        mult2_q = 32 - SilkDecoder.clz32(rc_mult1.abs)
        rc_mult2 = SilkDecoder.inverse32_varq(rc_mult1, mult2_q + 30)
        half = (k + 1) >> 1
        half.times do |n|
          t1 = a_qa[n]
          t2 = a_qa[k - n - 1]
          m1 = SilkDecoder.rshift_round64(t2.to_i64 * rc_q31.to_i64, 31).to_i32
          tmp64 = SilkDecoder.rshift_round64(SilkDecoder.sub_sat32(t1, m1).to_i64 * rc_mult2.to_i64, mult2_q)
          return 0 if tmp64 > Int32::MAX || tmp64 < Int32::MIN
          a_qa[n] = tmp64.to_i32

          m2 = SilkDecoder.rshift_round64(t1.to_i64 * rc_q31.to_i64, 31).to_i32
          tmp64 = SilkDecoder.rshift_round64(SilkDecoder.sub_sat32(t2, m2).to_i64 * rc_mult2.to_i64, mult2_q)
          return 0 if tmp64 > Int32::MAX || tmp64 < Int32::MIN
          a_qa[k - n - 1] = tmp64.to_i32
        end
        k -= 1
      end

      return 0 if a_qa[0] > a_limit || a_qa[0] < -a_limit
      rc_q31 = -(a_qa[0] << 7)
      rc_mult1 = (1_i32 << 30) - SilkDecoder.smmul(rc_q31, rc_q31)
      inv_gain_q30 = SilkDecoder.smmul(inv_gain_q30, rc_mult1) << 2
      return 0 if inv_gain_q30 < min_inv_gain
      inv_gain_q30
    end

    private def lpc_analysis_filter(
      out_buf : Slice(Int16),
      out_off : Int32,
      in_buf : Slice(Int16),
      in_off : Int32,
      b_q12 : StaticArray(Int16, 16),
      len : Int32,
      d : Int32,
    ) : Nil
      (d...len).each do |ix|
        p = in_off + ix - 1
        acc = 0_i32
        d.times { |j| acc &+= in_buf[p - j].to_i32 * b_q12[j].to_i32 }
        val = (in_buf[p + 1].to_i32 << 12) &- acc
        out_buf[out_off + ix] = SilkDecoder.sat16(SilkDecoder.rshift_round(val, 12))
      end
      d.times { |j| out_buf[out_off + j] = 0_i16 }
    end

    private def decode_core(st : ChannelState, ctrl : FrameControl, xq : Slice(Int16), pulses : Slice(Int16)) : Nil
      ltp_mem = st.ltp_mem_length
      fl = st.frame_length
      subfr = st.subfr_length
      order = st.lpc_order
      max_ord = SilkTables::MAX_LPC_ORDER

      s_ltp = Slice(Int16).new(ltp_mem, 0_i16)
      s_ltp_q15 = Slice(Int32).new(ltp_mem + fl, 0)
      res_q14 = Slice(Int32).new(subfr, 0)
      s_lpc_q14 = Slice(Int32).new(subfr + max_ord, 0)

      offset_q10 = SilkTables::QUANT_OFFSETS_Q10[st.signal_type >> 1][st.quant_offset_type].to_i32
      nlsf_interp = st.nlsf_interp_coef_q2 < 4

      # Decode excitation
      rand_seed = st.seed
      fl.times do |i|
        rand_seed = SilkDecoder.silk_rand(rand_seed)
        e = pulses[i].to_i32 << 14
        if e > 0
          e -= SilkTables::QUANT_LEVEL_ADJUST_Q10 << 4
        elsif e < 0
          e += SilkTables::QUANT_LEVEL_ADJUST_Q10 << 4
        end
        e += offset_q10 << 4
        e = -e if rand_seed < 0
        st.exc_q14[i] = e
        rand_seed = rand_seed &+ pulses[i].to_i32
      end

      max_ord.times { |i| s_lpc_q14[i] = st.s_lpc_q14_buf[i] }

      s_ltp_buf_idx = ltp_mem
      lag = 0

      st.nb_subfr.times do |k|
        a_q12 = ctrl.pred_coef_q12[k >> 1]
        b_base = k * SilkTables::LTP_ORDER
        gain_q16 = ctrl.gains_q16[k]
        gain_q10 = gain_q16 >> 6
        inv_gain_q31 = SilkDecoder.inverse32_varq(gain_q16, 47)

        gain_adj_q16 = if gain_q16 != st.prev_gain_q16
                         ga = SilkDecoder.div32_varq(st.prev_gain_q16, gain_q16, 16)
                         max_ord.times { |i| s_lpc_q14[i] = SilkDecoder.smulww(ga, s_lpc_q14[i]) }
                         ga
                       else
                         1_i32 << 16
                       end
        st.prev_gain_q16 = gain_q16

        exc_off = k * subfr
        xq_off = k * subfr

        if st.signal_type == SilkTables::TYPE_VOICED
          lag = ctrl.pitch_l[k]
          if k == 0 || (k == 2 && nlsf_interp)
            start_idx = ltp_mem - lag - order - (SilkTables::LTP_ORDER >> 1)
            if k == 2
              (2 * subfr).times { |i| st.out_buf[ltp_mem + i] = xq[i] }
            end
            lpc_analysis_filter(s_ltp, start_idx, st.out_buf, start_idx + k * subfr, a_q12, ltp_mem - start_idx, order)
            if k == 0
              inv_gain_q31 = SilkDecoder.smulwb(inv_gain_q31, ctrl.ltp_scale_q14) << 2
            end
            (lag + (SilkTables::LTP_ORDER >> 1)).times do |i|
              s_ltp_q15[s_ltp_buf_idx - i - 1] = SilkDecoder.smulwb(inv_gain_q31, s_ltp[ltp_mem - i - 1].to_i32)
            end
          elsif gain_adj_q16 != (1_i32 << 16)
            (lag + (SilkTables::LTP_ORDER >> 1)).times do |i|
              s_ltp_q15[s_ltp_buf_idx - i - 1] = SilkDecoder.smulww(gain_adj_q16, s_ltp_q15[s_ltp_buf_idx - i - 1])
            end
          end

          b0 = ctrl.ltp_coef_q14[b_base].to_i32
          b1 = ctrl.ltp_coef_q14[b_base + 1].to_i32
          b2 = ctrl.ltp_coef_q14[b_base + 2].to_i32
          b3 = ctrl.ltp_coef_q14[b_base + 3].to_i32
          b4 = ctrl.ltp_coef_q14[b_base + 4].to_i32
          pred_ptr = s_ltp_buf_idx - lag + (SilkTables::LTP_ORDER >> 1)
          subfr.times do |i|
            ltp_pred = 2_i32
            ltp_pred = SilkDecoder.smlawb(ltp_pred, s_ltp_q15[pred_ptr], b0)
            ltp_pred = SilkDecoder.smlawb(ltp_pred, s_ltp_q15[pred_ptr - 1], b1)
            ltp_pred = SilkDecoder.smlawb(ltp_pred, s_ltp_q15[pred_ptr - 2], b2)
            ltp_pred = SilkDecoder.smlawb(ltp_pred, s_ltp_q15[pred_ptr - 3], b3)
            ltp_pred = SilkDecoder.smlawb(ltp_pred, s_ltp_q15[pred_ptr - 4], b4)
            pred_ptr += 1

            r = st.exc_q14[exc_off + i] &+ (ltp_pred << 1)
            res_q14[i] = r
            s_ltp_q15[s_ltp_buf_idx] = r << 1
            s_ltp_buf_idx += 1
          end
        end

        # Short-term LPC synthesis
        subfr.times do |i|
          lpc_pred = order >> 1
          base = max_ord + i
          order.times do |j|
            lpc_pred = SilkDecoder.smlawb(lpc_pred, s_lpc_q14[base - 1 - j], a_q12[j].to_i32)
          end
          exc_val = st.signal_type == SilkTables::TYPE_VOICED ? res_q14[i] : st.exc_q14[exc_off + i]
          s_val = SilkDecoder.add_sat32(exc_val, SilkDecoder.lshift_sat32(lpc_pred, 4))
          s_lpc_q14[base] = s_val
          xq[xq_off + i] = SilkDecoder.sat16(SilkDecoder.rshift_round(SilkDecoder.smulww(s_val, gain_q10), 8))
        end

        max_ord.times { |i| s_lpc_q14[i] = s_lpc_q14[subfr + i] }
      end

      max_ord.times { |i| st.set_s_lpc(i, s_lpc_q14[i]) }
    end
  end
end

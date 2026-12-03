module Kino::Opus
  # Exact RFC 6716 / libopus CELT forward and inverse MDCT over mixed-radix FFT
  # for 48 kHz CELT block sizes N2 = 120, 240, 480, 960 (N4 = 60, 120, 240, 480).
  module CeltMDCT
    # Precomputed trig tables: trig[shift][i] = cos(2*pi*(i + 0.125) / N) for i = 0...N/2.
    # shift 0 => N=1920 (N2=960, N4=480)
    # shift 1 => N=960  (N2=480, N4=240)
    # shift 2 => N=480  (N2=240, N4=120)
    # shift 3 => N=240  (N2=120, N4=60)
    TRIG = StaticArray(Array(Float64), 4).new do |shift|
      n = 1920 >> shift
      n2 = n >> 1
      Array(Float64).new(n2) { |i| Math.cos(2.0 * Math::PI * (i + 0.125) / n) }
    end

    # Precomputed FFT twiddle factors for N = 60, 120, 240, 480
    # W[nfft][k] = {cos(-2*pi*k/nfft), sin(-2*pi*k/nfft)}
    FFT_COS = StaticArray(Array(Float64), 4).new do |shift|
      nfft = 480 >> shift
      Array(Float64).new(nfft) { |k| Math.cos(-2.0 * Math::PI * k / nfft) }
    end

    FFT_SIN = StaticArray(Array(Float64), 4).new do |shift|
      nfft = 480 >> shift
      Array(Float64).new(nfft) { |k| Math.sin(-2.0 * Math::PI * k / nfft) }
    end

    COS_2PI_3 =                    -0.5
    SIN_2PI_3 = -0.86602540378443864676 # sin(-2*pi/3)
    COS_2PI_5 =  0.30901699437494742410
    SIN_2PI_5 = -0.95105651629515357212 # sin(-2*pi/5)
    COS_4PI_5 = -0.80901699437494742410
    SIN_4PI_5 = -0.58778525229247312917 # sin(-4*pi/5)

    # Computes standard forward complex DFT of length nfft in {60, 120, 240, 480}:
    #   out[k] = sum_{n=0}^{nfft-1} in[n] * exp(-i * 2*pi * k * n / nfft)
    # Uses exact Cooley-Tukey factorization: nfft = 15 * (2^p) = 3 * 5 * (2^p).
    def self.fft_forward(
      re : Slice(Float64),
      im : Slice(Float64),
      out_re : Slice(Float64),
      out_im : Slice(Float64),
      shift : Int32,
    ) : Nil
      nfft = 480 >> shift
      pow2 = nfft // 15 # 32, 16, 8, or 4
      tw_c = FFT_COS[shift]
      tw_s = FFT_SIN[shift]

      # Stage 1: 15 independent radix-2 FFTs of size pow2
      tmp_re = StaticArray(Float64, 480).new(0.0)
      tmp_im = StaticArray(Float64, 480).new(0.0)
      sub_re = StaticArray(Float64, 32).new(0.0)
      sub_im = StaticArray(Float64, 32).new(0.0)

      15.times do |r|
        pow2.times do |j|
          idx = r + 15 * j
          sub_re[j] = re[idx]
          sub_im[j] = im[idx]
        end
        fft_pow2(sub_re.to_slice[0, pow2], sub_im.to_slice[0, pow2])
        pow2.times do |k|
          tmp_re[r * pow2 + k] = sub_re[k]
          tmp_im[r * pow2 + k] = sub_im[k]
        end
      end

      # Stage 2: For each k in 0...pow2, combine 15 elements via 3 x 5 DFT
      # with twiddle factors exp(-i * 2*pi * r * k / nfft).
      mid_re = StaticArray(Float64, 15).new(0.0)
      mid_im = StaticArray(Float64, 15).new(0.0)
      p5_re = StaticArray(Float64, 15).new(0.0)
      p5_im = StaticArray(Float64, 15).new(0.0)

      pow2.times do |k|
        15.times do |r|
          xr = tmp_re[r * pow2 + k]
          xi = tmp_im[r * pow2 + k]
          tw_idx = (r * k) % nfft
          wc = tw_c[tw_idx]
          ws = tw_s[tw_idx]
          mid_re[r] = xr * wc - xi * ws
          mid_im[r] = xr * ws + xi * wc
        end

        # 5-point DFT along r = 3*q + p (p = 0..2, q = 0..4)
        3.times do |p|
          dft5(
            mid_re[p], mid_im[p],
            mid_re[p + 3], mid_im[p + 3],
            mid_re[p + 6], mid_im[p + 6],
            mid_re[p + 9], mid_im[p + 9],
            mid_re[p + 12], mid_im[p + 12],
            p5_re.to_slice + p * 5,
            p5_im.to_slice + p * 5,
          )
        end

        # Apply twiddles exp(-i * 2*pi * p * m / 15) and 3-point DFT along p = 0..2
        5.times do |m|
          a0r = p5_re[m]
          a0i = p5_im[m]

          # p = 1: twiddle m/15 -> index m * pow2 in nfft=15*pow2
          tw1 = (m * pow2) % nfft
          c1 = tw_c[tw1]
          s1 = tw_s[tw1]
          b1r = p5_re[5 + m]
          b1i = p5_im[5 + m]
          a1r = b1r * c1 - b1i * s1
          a1i = b1r * s1 + b1i * c1

          # p = 2: twiddle 2*m/15 -> index 2*m*pow2
          tw2 = (2 * m * pow2) % nfft
          c2 = tw_c[tw2]
          s2 = tw_s[tw2]
          b2r = p5_re[10 + m]
          b2i = p5_im[10 + m]
          a2r = b2r * c2 - b2i * s2
          a2i = b2r * s2 + b2i * c2

          # 3-point DFT -> outputs at q3 = 0, 1, 2 => index (m + 5*q3)*pow2 + k
          # Wait: index in 15-pt DFT is s = m + 5*q3? Let's verify:
          # r = p + 3*q; X[s] = sum_{p=0..2} exp(-2pi i p s / 15) sum_{q=0..4} x[p+3q] exp(-2pi i q s / 5)
          # Writing s = m + 5*q3 (m in 0..4, q3 in 0..2):
          #   q*s / 5 = q*m / 5 (mod 1)
          #   p*s / 15 = p*m / 15 + p*q3 / 3!
          # YES! Exact!
          s12r = a1r + a2r
          s12i = a1i + a2i
          d12r = a1r - a2r
          d12i = a1i - a2i

          y0r = a0r + s12r
          y0i = a0i + s12i

          tr = a0r + COS_2PI_3 * s12r
          ti = a0i + COS_2PI_3 * s12i
          ur = -SIN_2PI_3 * d12i
          ui = SIN_2PI_3 * d12r

          y1r = tr + ur
          y1i = ti + ui
          y2r = tr - ur
          y2i = ti - ui

          out_re[m * pow2 + k] = y0r
          out_im[m * pow2 + k] = y0i
          out_re[(m + 5) * pow2 + k] = y1r
          out_im[(m + 5) * pow2 + k] = y1i
          out_re[(m + 10) * pow2 + k] = y2r
          out_im[(m + 10) * pow2 + k] = y2i
        end
      end
    end

    # Forward MDCT matching libopus `clt_mdct_forward_c` identically.
    # `input` has length >= N2 + overlap, `output` receives N2 coefficients at `stride`.
    def self.forward(
      input : Slice(Float64),
      output : Slice(Float64),
      out_offset : Int32,
      shift : Int32,
      stride : Int32,
    ) : Nil
      overlap = CeltTables::OVERLAP
      window = CeltTables::WINDOW120
      n = 1920 >> shift
      n2 = n >> 1
      n4 = n >> 2
      trig = TRIG[shift]
      scale = 1.0 / n4

      f = StaticArray(Float64, 960).new(0.0)
      xp1 = overlap >> 1
      xp2 = n2 - 1 + (overlap >> 1)
      yp = 0
      wp1 = overlap >> 1
      wp2 = (overlap >> 1) - 1
      limit1 = (overlap + 3) >> 2
      i = 0
      while i < limit1
        f[yp] = window[wp2] * input[xp1 + n2] + window[wp1] * input[xp2]
        f[yp + 1] = window[wp1] * input[xp1] - window[wp2] * input[xp2 - n2]
        yp += 2
        xp1 += 2
        xp2 -= 2
        wp1 += 2
        wp2 -= 2
        i += 1
      end

      wp1 = 0
      wp2 = overlap - 1
      limit2 = n4 - limit1
      while i < limit2
        f[yp] = input[xp2]
        f[yp + 1] = input[xp1]
        yp += 2
        xp1 += 2
        xp2 -= 2
        i += 1
      end

      while i < n4
        f[yp] = -window[wp1] * input[xp1 - n2] + window[wp2] * input[xp2]
        f[yp + 1] = window[wp2] * input[xp1] + window[wp1] * input[xp2 + n2]
        yp += 2
        xp1 += 2
        xp2 -= 2
        wp1 += 2
        wp2 -= 2
        i += 1
      end

      # Pre-rotation + scaling by 1/N4
      in_re = StaticArray(Float64, 480).new(0.0)
      in_im = StaticArray(Float64, 480).new(0.0)
      out_re = StaticArray(Float64, 480).new(0.0)
      out_im = StaticArray(Float64, 480).new(0.0)

      n4.times do |k|
        t0 = trig[k]
        t1 = trig[n4 + k]
        re = f[2 * k]
        im = f[2 * k + 1]
        in_re[k] = (re * t0 - im * t1) * scale
        in_im[k] = (im * t0 + re * t1) * scale
      end

      fft_forward(
        in_re.to_slice[0, n4],
        in_im.to_slice[0, n4],
        out_re.to_slice[0, n4],
        out_im.to_slice[0, n4],
        shift,
      )

      # Post-rotation
      yp1 = out_offset
      yp2 = out_offset + stride * (n2 - 1)
      n4.times do |k|
        t0 = trig[k]
        t1 = trig[n4 + k]
        fr = out_re[k]
        fi = out_im[k]
        output[yp1] = fi * t1 - fr * t0
        output[yp2] = fr * t1 + fi * t0
        yp1 += 2 * stride
        yp2 -= 2 * stride
      end
    end

    # Inverse MDCT + TDAC overlap-add matching libopus `clt_mdct_backward_c` identically.
    # `out[out_offset .. out_offset + overlap/2 - 1]` must hold the previous block's tail;
    # on return `out[out_offset .. out_offset + n2 - 1]` holds the reconstructed time samples
    # and `out[out_offset + n2 .. out_offset + n2 + overlap/2 - 1]` holds the tail for next block.
    def self.backward(
      input : Slice(Float64),
      in_offset : Int32,
      output : Slice(Float64),
      out_offset : Int32,
      shift : Int32,
      stride : Int32,
    ) : Nil
      overlap = CeltTables::OVERLAP
      window = CeltTables::WINDOW120
      n = 1920 >> shift
      n2 = n >> 1
      n4 = n >> 2
      trig = TRIG[shift]

      in_re = StaticArray(Float64, 480).new(0.0)
      in_im = StaticArray(Float64, 480).new(0.0)
      out_re = StaticArray(Float64, 480).new(0.0)
      out_im = StaticArray(Float64, 480).new(0.0)

      # Pre-rotate (real/imag swapped to reuse forward FFT)
      xp1 = in_offset
      xp2 = in_offset + stride * (n2 - 1)
      n4.times do |k|
        t0 = trig[k]
        t1 = trig[n4 + k]
        x1 = input[xp1]
        x2 = input[xp2]
        yr = x2 * t0 + x1 * t1
        yi = x1 * t0 - x2 * t1
        in_re[k] = yi
        in_im[k] = yr
        xp1 += 2 * stride
        xp2 -= 2 * stride
      end

      fft_forward(
        in_re.to_slice[0, n4],
        in_im.to_slice[0, n4],
        out_re.to_slice[0, n4],
        out_im.to_slice[0, n4],
        shift,
      )

      # Post-rotate and de-shuffle into output[out_offset + overlap/2 .. + n2]
      base = out_offset + (overlap >> 1)
      yp0 = base
      yp1 = base + n2 - 2
      half_n4 = (n4 + 1) >> 1
      half_n4.times do |k|
        re0 = out_im[k]
        im0 = out_re[k]
        t0 = trig[k]
        t1 = trig[n4 + k]
        yr0 = re0 * t0 + im0 * t1
        yi0 = re0 * t1 - im0 * t0

        k_rev = n4 - 1 - k
        re1 = out_im[k_rev]
        im1 = out_re[k_rev]
        t0r = trig[k_rev]
        t1r = trig[n2 - 1 - k]
        yr1 = re1 * t0r + im1 * t1r
        yi1 = re1 * t1r - im1 * t0r

        output[yp0] = yr0
        output[yp1 + 1] = yi0
        output[yp1] = yr1
        output[yp0 + 1] = yi1
        yp0 += 2
        yp1 -= 2
      end

      # Mirror on both sides for TDAC
      half_ov = overlap >> 1
      half_ov.times do |k|
        x1 = output[out_offset + overlap - 1 - k]
        x2 = output[out_offset + k]
        w1 = window[k]
        w2 = window[overlap - 1 - k]
        output[out_offset + k] = w2 * x2 - w1 * x1
        output[out_offset + overlap - 1 - k] = w1 * x2 + w2 * x1
      end
    end

    # In-place iterative radix-2 forward FFT for power-of-2 sizes (4, 8, 16, 32).
    private def self.fft_pow2(re : Slice(Float64), im : Slice(Float64)) : Nil
      n = re.size
      # Bit-reversal permutation
      j = 0
      (1...n).each do |i|
        bit = n >> 1
        while (j & bit) != 0
          j ^= bit
          bit >>= 1
        end
        j ^= bit
        if i < j
          re[i], re[j] = re[j], re[i]
          im[i], im[j] = im[j], im[i]
        end
      end

      len = 2
      while len <= n
        half = len >> 1
        ang = -2.0 * Math::PI / len
        wlen_r = Math.cos(ang)
        wlen_i = Math.sin(ang)
        i = 0
        while i < n
          wr = 1.0
          wi = 0.0
          half.times do |k|
            u_r = re[i + k]
            u_i = im[i + k]
            v_r = re[i + k + half] * wr - im[i + k + half] * wi
            v_i = re[i + k + half] * wi + im[i + k + half] * wr
            re[i + k] = u_r + v_r
            im[i + k] = u_i + v_i
            re[i + k + half] = u_r - v_r
            im[i + k + half] = u_i - v_i
            next_wr = wr * wlen_r - wi * wlen_i
            wi = wr * wlen_i + wi * wlen_r
            wr = next_wr
          end
          i += len
        end
        len <<= 1
      end
    end

    # Exact 5-point forward DFT (exp(-i*2*pi*k*n/5)).
    private def self.dft5(
      x0r : Float64, x0i : Float64,
      x1r : Float64, x1i : Float64,
      x2r : Float64, x2i : Float64,
      x3r : Float64, x3i : Float64,
      x4r : Float64, x4i : Float64,
      out_r : Slice(Float64),
      out_i : Slice(Float64),
    ) : Nil
      t1r = x1r + x4r
      t1i = x1i + x4i
      t2r = x2r + x3r
      t2i = x2i + x3i
      t3r = x1r - x4r
      t3i = x1i - x4i
      t4r = x2r - x3r
      t4i = x2i - x3i

      out_r[0] = x0r + t1r + t2r
      out_i[0] = x0i + t1i + t2i

      m1r = x0r + COS_2PI_5 * t1r + COS_4PI_5 * t2r
      m1i = x0i + COS_2PI_5 * t1i + COS_4PI_5 * t2i
      m2r = x0r + COS_4PI_5 * t1r + COS_2PI_5 * t2r
      m2i = x0i + COS_4PI_5 * t1i + COS_2PI_5 * t2i

      s1r = -SIN_2PI_5 * t3i - SIN_4PI_5 * t4i
      s1i = SIN_2PI_5 * t3r + SIN_4PI_5 * t4r
      s2r = -SIN_4PI_5 * t3i + SIN_2PI_5 * t4i
      s2i = SIN_4PI_5 * t3r - SIN_2PI_5 * t4r

      out_r[1] = m1r + s1r
      out_i[1] = m1i + s1i
      out_r[4] = m1r - s1r
      out_i[4] = m1i - s1i
      out_r[2] = m2r + s2r
      out_i[2] = m2i + s2i
      out_r[3] = m2r - s2r
      out_i[3] = m2i - s2i
    end
  end
end

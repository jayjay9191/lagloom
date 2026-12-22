///|
/// Iterative radix-2 FFT. Both arrays are scratch space of the same power-of-two length.
fn fft(re : Array[Double], im : Array[Double], inverse : Bool) -> Unit {
  let n = re.length()
  let mut j = 0
  for i in 1..<n {
    let mut bit = n >> 1
    while (j & bit) != 0 {
      j = j ^ bit
      bit = bit >> 1
    }
    j = j ^ bit
    if i < j {
      let x = re[i]
      let y = im[i]
      re[i] = re[j]
      im[i] = im[j]
      re[j] = x
      im[j] = y
    }
  }
  let mut width = 2
  while width <= n {
    let angle = (if inverse { 2.0 } else { -2.0 }) *
      @math.PI /
      width.to_double()
    let cr = @math.cos(angle)
    let ci = @math.sin(angle)
    let half = width / 2
    for base = 0; base < n; base = base + width {
      let mut wr = 1.0
      let mut wi = 0.0
      for i in base..<(base + half) {
        // Bound the length of the twiddle recurrence on large transforms.
        if i != base && ((i - base) & 255) == 0 {
          let phase = angle * (i - base).to_double()
          wr = @math.cos(phase)
          wi = @math.sin(phase)
        }
        let k = i + half
        let r = wr * re[k] - wi * im[k]
        let t = wr * im[k] + wi * re[k]
        re[k] = re[i] - r
        im[k] = im[i] - t
        re[i] += r
        im[i] += t
        let next = wr * cr - wi * ci
        wi = wr * ci + wi * cr
        wr = next
      }
    }
    width *= 2
  }
  if inverse {
    for i in 0..<n {
      re[i] /= n.to_double()
      im[i] /= n.to_double()
    }
  }
}

///|
/// Transform two real inputs in place. For Z = FFT(a + i b), recover
/// A and B from each conjugate pair before overwriting either bin.
/// Output conj(A) * B so that a late second track has positive lag.
fn cross_spectrum(re : Array[Double], im : Array[Double]) -> Double {
  let n = re.length()
  fft(re, im, false)
  for k in [0, n / 2] {
    re[k] *= im[k]
    im[k] = 0.0
  }
  let mut high = re[0].abs().max(re[n / 2].abs())
  for k in 1..<(n / 2) {
    let j = n - k
    let ar = (re[k] + re[j]) * 0.5
    let ai = (im[k] - im[j]) * 0.5
    let br = (im[k] + im[j]) * 0.5
    let bi = (re[j] - re[k]) * 0.5
    let r = ar * br + ai * bi
    let t = ar * bi - ai * br
    re[k] = r
    re[j] = r
    im[k] = t
    im[j] = -t
    let mag = (r * r + t * t).sqrt()
    if mag > high {
      high = mag
    }
  }
  high
}

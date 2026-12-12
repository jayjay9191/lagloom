///|
/// Positive lag means B is later. Peak and runner are absolute PHAT scores.
/// Polarity is encoded in the sign of rho (overlap Pearson correlation).
#derive(ToJson, Debug)
pub struct Estimate {
  lag : Int32
  fractional : Double
  peak : Double
  runner : Double
  rho : Double
  overlap : Int32
  rival_lag : Int32?
  rival : Double
  outside_lag : Int32?
  reliable : Bool
}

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
fn centered(x : Array[Double], n : Int32) -> Array[Double]? {
  let mut scale = 0.0
  for v in x {
    if !v.is_finite() {
      return None
    }
    if v.abs() > scale {
      scale = v.abs()
    }
  }
  if scale == 0.0 {
    return None
  }
  let mut mean = 0.0
  // Compensated summation keeps a long DC plateau from creating
  // enough spurious residual energy to pass the silence guard.
  let mut compensation = 0.0
  for v in x {
    let add = v / scale - compensation
    let sum = mean + add
    compensation = sum - mean - add
    mean = sum
  }
  mean /= x.length().to_double()
  let a = Array::make(n, 0.0)
  let mut energy = 0.0
  for i in 0..<x.length() {
    a[i] = x[i] / scale - mean
    energy += a[i] * a[i]
  }
  if energy < 1.0e-18 {
    None
  } else {
    Some(a)
  }
}

///|
/// Validate the winning offset in the time domain, using only shared samples.
fn correlation(a : Array[Double], b : Array[Double], lag : Int32) -> Double {
  let start = if lag < 0 { -lag } else { 0 }
  let end = a.length() - (if lag > 0 { lag } else { 0 })
  let mut x = 0.0
  let mut y = 0.0
  for i in start..<end {
    x += a[i]
    y += b[i + lag]
  }
  x /= (end - start).to_double()
  y /= (end - start).to_double()
  let mut xx = 0.0
  let mut yy = 0.0
  let mut xy = 0.0
  for i in start..<end {
    let u = a[i] - x
    let v = b[i + lag] - y
    xx += u * u
    yy += v * v
    xy += u * v
  }
  if xx * yy <= 0.0 {
    return 0.0
  }
  (xy / (xx * yy).sqrt()).clamp(min=-1.0, max=1.0)
}

///|
/// Estimate integer delay in [-limit, limit]. Equal-size contiguous windows only.
/// Returns None on invalid sizes, nonfinite data or degenerate tracks.
pub fn estimate(
  a : Array[Double],
  b : Array[Double],
  limit : Int32,
) -> Estimate? {
  let size = a.length()
  if size < 16 ||
    size > 262144 ||
    b.length() != size ||
    limit < 0 ||
    limit > size / 2 {
    return None
  }
  let mut n = 1
  while n < 2 * size - 1 {
    n *= 2
  }
  guard centered(a, n) is Some(x) else { return None }
  guard centered(b, n) is Some(y) else { return None }
  let xi = Array::make(n, 0.0)
  let yi = Array::make(n, 0.0)
  let raw_x = x[:size].to_owned()
  let raw_y = y[:size].to_owned()
  fft(x, xi, false)
  fft(y, yi, false)
  // conj(X) * Y keeps a late second track at a positive lag.
  let mut high = 0.0
  for i in 0..<n {
    let r = x[i] * y[i] + xi[i] * yi[i]
    let t = x[i] * yi[i] - xi[i] * y[i]
    x[i] = r
    xi[i] = t
    y[i] = (r * r + t * t).sqrt()
    if y[i] > high {
      high = y[i]
    }
  }
  if high == 0.0 {
    return None
  }
  for i in 0..<n {
    let magnitude = y[i]
    // Both spectra are Hermitian. Pack PHAT + i * ordinary so one
    // inverse transform produces two real curves. Scale before packing.
    let ordinary_re = x[i] / high
    let ordinary_im = xi[i] / high
    if magnitude <= high * 1.0e-12 {
      x[i] = -ordinary_im
      xi[i] = ordinary_re
    } else {
      x[i] = x[i] / magnitude - ordinary_im
      xi[i] = xi[i] / magnitude + ordinary_re
    }
  }
  fft(x, xi, true)
  let mut peak = -1.0
  let mut runner = 0.0
  let mut lag = 0
  for i in -limit..<(limit + 1) {
    let score = x[(i + n) % n].abs()
    if score > peak {
      runner = peak
      peak = score
      lag = i
    } else if score > runner {
      runner = score
    }
  }
  if runner < 0.0 {
    runner = 0.0
  }
  // A narrow search can hide the direct sound and promote a weaker leak.
  // Inspect the existing PHAT curve out to half overlap, without moving
  // the reported lag or changing the in-range runner.
  let mut outside = 0.0
  let mut outside_index = 0
  for d in (limit + 1)..<(size / 2 + 1) {
    if x[d].abs() > outside {
      outside = x[d].abs()
      outside_index = d
    }
    if x[n - d].abs() > outside {
      outside = x[n - d].abs()
      outside_index = -d
    }
  }
  let outside_lag = if outside >= 0.12 && peak <= 1.5 * outside {
    Some(outside_index)
  } else {
    None
  }
  // Three-point sinc peak estimator. Retain signs to handle inverted tracks.
  // Do not interpolate beyond a search boundary or a poorly conditioned peak.
  let fractional = if lag.abs() == limit {
    lag.to_double()
  } else {
    let k = (lag + n) % n
    let left = x[(k + n - 1) % n]
    let right = x[(k + 1) % n]
    let denom = left + 2.0 * x[k] + right
    let delta = if denom.abs() <= 1.0e-12 {
      0.0
    } else {
      (right - left) / denom
    }
    lag.to_double() + delta.clamp(min=-0.5, max=0.5)
  }
  let rho = correlation(raw_x, raw_y, lag)
  // Compare Pearson magnitudes, not raw products. A quiet repeat may
  // be an equally good match. Grow each prefix/suffix pair in one sweep.
  // Their order does not affect moments. The packed FFT supplies dot products.
  let mut best = 0.0
  let mut second = lag
  for sign in [1, -1] {
    let (prefix, suffix) = if sign == 1 {
      (raw_x, raw_y)
    } else {
      (raw_y, raw_x)
    }
    let mut mx = 0.0
    let mut my = 0.0
    let mut xx = 0.0
    let mut yy = 0.0
    for k in 0..<size {
      let count = (k + 1).to_double()
      let u = prefix[k]
      let v = suffix[size - k - 1]
      let dx = u - mx
      let dy = v - my
      mx += dx / count
      my += dy / count
      xx += dx * (u - mx)
      yy += dy * (v - my)
      let i = sign * (size - k - 1)
      if i.abs() > limit || (i - lag).abs() <= 2 {
        continue
      }
      let denom = (xx * yy).sqrt()
      // Ignore near-silent overlaps where FFT leakage can dominate.
      if denom <= high * 1.0e-9 {
        continue
      }
      let score = (xi[(i + n) % n] * high - count * mx * my).abs() / denom
      if score > best {
        best = score
        second = i
      }
    }
  }
  let mut rival = if second == lag {
    0.0
  } else {
    correlation(raw_x, raw_y, second).abs()
  }
  // The separated-peak test excludes the main lobe. Adjacent offsets
  // can nevertheless be indistinguishable, notably on alternating tones.
  for i in (lag - 2)..<(lag + 3) {
    if i != lag && i.abs() <= limit {
      let near = correlation(raw_x, raw_y, i).abs()
      if near >= 0.9999 && near > rival {
        second = i
        rival = near
      }
    }
  }
  let reliable = outside_lag is None &&
    rival < 0.95 * rho.abs() &&
    peak >= 0.12 &&
    peak > 1.5 * runner &&
    rho.abs() >= 0.6
  Some({
    lag,
    fractional,
    peak,
    runner,
    rho,
    rival_lag: if second == lag {
      None
    } else {
      Some(second)
    },
    rival,
    outside_lag,
    overlap: size - lag.abs(),
    reliable,
  })
}

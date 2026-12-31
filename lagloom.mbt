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
/// The right edge in A coordinates of the common samples, exclusive.
fn overlap_end(a : Array[Double], b : Array[Double], lag : Int32) -> Int32 {
  let edge = b.length() - lag
  if a.length() < edge {
    a.length()
  } else {
    edge
  }
}

///|
/// Validate the winning offset in the time domain, using only shared samples.
fn correlation(a : Array[Double], b : Array[Double], lag : Int32) -> Double {
  let start = if lag < 0 { -lag } else { 0 }
  let end = overlap_end(a, b, lag)
  // Online covariance keeps a constant overlap at exactly zero variance.
  // After whole-track centering, silence can be a nonzero plateau whose
  // naive sum divided by its length is a few ulps away from its value.
  let mut x = 0.0
  let mut y = 0.0
  let mut xx = 0.0
  let mut yy = 0.0
  let mut xy = 0.0
  for i in start..<end {
    let count = (i - start + 1).to_double()
    let dx = a[i] - x
    let dy = b[i + lag] - y
    x += dx / count
    y += dy / count
    xx += dx * (a[i] - x)
    yy += dy * (b[i + lag] - y)
    xy += dx * (b[i + lag] - y)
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
  if a.length() != b.length() {
    return None
  }
  estimate_clip(a, b, limit)
}

///|
/// Allow different durations. Every candidate must overlap at least half
/// the shorter recording. The shorter recording may lie inside the other.
pub fn estimate_clip(
  a : Array[Double],
  b : Array[Double],
  limit : Int32,
) -> Estimate? {
  estimate_with_peak(a, b, limit, false).map(pair => pair.0)
}

///|
/// Only review needs secondary hypotheses for local edits.
fn estimate_with_peak(
  a : Array[Double],
  b : Array[Double],
  limit : Int32,
  review_edits : Bool,
) -> (Estimate, Array[Int32])? {
  let na = a.length()
  let nb = b.length()
  if na < 16 || nb < 16 || na > 262144 || nb > 262144 || limit < 0 {
    return None
  }
  let short = if na < nb { na } else { nb }
  let needed = (short + 1) / 2
  let left = na - needed
  let right = nb - needed
  if limit > left && limit > right {
    return None
  }
  let lo = if left < limit { -left } else { -limit }
  let hi = if right < limit { right } else { limit }
  let mut n = 1
  while n < na + nb - 1 {
    n *= 2
  }
  guard centered(a, n) is Some(x) else { return None }
  guard centered(b, n) is Some(y) else { return None }
  let raw_x = x[:na].to_owned()
  let raw_y = y[:nb].to_owned()
  let xi = y
  let high = cross_spectrum(x, xi)
  if high == 0.0 {
    return None
  }
  for i in 0..<n {
    let magnitude = (x[i] * x[i] + xi[i] * xi[i]).sqrt()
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
  for i in lo..<(hi + 1) {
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
  for d in (limit + 1)..<(right + 1) {
    if x[d].abs() > outside {
      outside = x[d].abs()
      outside_index = d
    }
  }
  for d in (limit + 1)..<(left + 1) {
    if x[n - d].abs() > outside {
      outside = x[n - d].abs()
      outside_index = -d
    }
  }
  let mut outside_lag = if outside >= 0.12 && peak <= 1.5 * outside {
    Some(outside_index)
  } else {
    None
  }
  // Three-point sinc peak estimator. Retain signs to handle inverted tracks.
  // Do not interpolate beyond a search boundary or a poorly conditioned peak.
  let fractional = if lag == lo || lag == hi {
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
  let mut remote = lag
  let mut remote_score = 0.0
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
    for k in 0..<suffix.length() {
      let start = suffix.length() - k - 1
      let v = suffix[start]
      let count = if k < prefix.length() {
        let m = (k + 1).to_double()
        let u = prefix[k]
        let dx = u - mx
        let dy = v - my
        mx += dx / m
        my += dy / m
        xx += dx * (u - mx)
        yy += dy * (v - my)
        m
      } else {
        // Full containment. Replace just one sample of the longer track
        // instead of recomputing its mean and variance for every lag.
        let m = prefix.length().to_double()
        let old = suffix[start + prefix.length()]
        let prev = my
        my += (v - old) / m
        yy += (v - old) * (v - my + old - prev)
        m
      }
      let i = sign * start
      if i < -left || i > right || (i - lag).abs() <= 2 {
        continue
      }
      // Sliding subtraction can leave a tiny negative residual on silence.
      if xx <= 0.0 || yy <= 0.0 {
        continue
      }
      let denom = (xx * yy).sqrt()
      // Ignore near-silent overlaps where FFT leakage can dominate.
      if denom <= high * 1.0e-9 {
        continue
      }
      let score = (xi[(i + n) % n] * high - count * mx * my).abs() / denom
      // A gain-scaled copy outside the search can have a tiny PHAT peak.
      // Keep its evidence separate from the in-range winner and runner.
      if i < lo || i > hi {
        if score > remote_score {
          remote = i
          remote_score = score
        }
      } else if score > best {
        best = score
        second = i
      }
    }
  }
  // A competing copy one sample outside the search must not become
  // harmless merely because it is noisy. Apply the same relative margin
  // used inside the search, then confirm on the actual overlapping samples.
  let margin = 0.95 * rho.abs()
  let outside_min = if rho.abs() >= 0.6 { margin } else { 0.6 }
  if outside_lag is None &&
    remote != lag &&
    remote_score + 0.0001 >= outside_min &&
    correlation(raw_x, raw_y, remote).abs() >= outside_min {
    outside_lag = Some(remote)
  }
  let mut rival = if second == lag {
    0.0
  } else {
    correlation(raw_x, raw_y, second).abs()
  }
  // The separated-peak test excludes the main lobe. Adjacent offsets
  // can nevertheless be indistinguishable, notably on alternating tones.
  for i in (lag - 2)..<(lag + 3) {
    if i != lag && i >= -left && i <= right {
      let near = correlation(raw_x, raw_y, i).abs()
      // A shared transient can pull PHAT to zero even though an adjacent
      // lag fits the signal better. Keep the peak but withhold trust.
      if near < 0.9999 && !(near >= 0.6 && near > rho.abs() + 1.0e-9) {
        continue
      }
      if i < lo || i > hi {
        if outside_lag is None {
          outside_lag = Some(i)
        }
      } else if near > rival {
        second = i
        rival = near
      }
    }
  }
  let reliable = outside_lag is None &&
    rival < margin &&
    peak >= 0.12 &&
    peak > 1.5 * runner &&
    rho.abs() >= 0.6
  // A local FFT sees only part of a displaced window. In an echo,
  // the unchanged alignment may still look plausible. Reserve separate
  // slots for nearby peaks so they never evict distant edit candidates.
  let distant : Array[Int32] = []
  let nearby : Array[Int32] = []
  if review_edits && reliable && short >= 2048 {
    for d in (2048 - na)..<=(nb - 2048) {
      let distance = (d - lag).abs()
      if distance <= 1 {
        continue
      }
      let k = (d + n) % n
      let score = x[k].abs()
      if score <= x[(k + n - 1) % n].abs() || score < x[(k + 1) % n].abs() {
        continue
      }
      let (peaks, capacity) = if distance <= 1024 {
        (nearby, 2)
      } else {
        (distant, 4)
      }
      let mut pos = peaks.length()
      while pos > 0 && score > x[(peaks[pos - 1] + n) % n].abs() {
        pos -= 1
      }
      if pos < capacity {
        if peaks.length() == capacity {
          ignore(peaks.pop())
        }
        peaks.insert(pos, d)
      }
    }
  }
  let result : Estimate = {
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
    overlap: overlap_end(a, b, lag) - (if lag < 0 { -lag } else { 0 }),
    reliable,
  }
  Some((result, distant + nearby))
}

///|
/// A counterexample to a proposed global shift. Both values use the
/// original sample coordinates, even for a negative coarse offset.
#derive(ToJson, Debug)
pub struct WindowConflict {
  start_a : Int32
  lag : Int32
  reliable : Bool
}

///|
// Fourteen two-bit comparisons. Equal neighbors have their own code;
// polarity reversal swaps 0 and 2 without changing ties.
fn slope_word(word : Int32, x : Double, y : Double) -> Int32 {
  let digit = if x < y { 0 } else if x > y { 2 } else { 1 }
  ((word << 2) | digit) & 0x0fffffff
}

///|
fn step_word(word : Int32, x : Array[Double], i : Int32) -> Int32 {
  slope_word(word, (x[i + 1] - x[i]).abs(), (x[i + 2] - x[i + 1]).abs())
}

///|
fn polarity_key(word : Int32) -> Int32 {
  let inverted = 0x0aaaaaaa - word
  if word < inverted {
    word
  } else {
    inverted
  }
}

///|
// A signed slope makes a polarity flip negate the entire rolling
// polynomial. Int32 arithmetic intentionally wraps modulo 2^32.
fn slope(x : Double, y : Double) -> Int32 {
  if x < y {
    1
  } else if x > y {
    -1
  } else {
    0
  }
}

///|
// Index only saturated queries. Each new target position costs one
// incoming and one outgoing comparison, even on long periodic tracks.
fn dense_candidates(
  source : Array[Double],
  target : Array[Double],
  starts : Array[Int32],
) -> Array[(Int32, Int32)] {
  let pairs = []
  fn turn(x : Array[Double], i : Int32) -> Int32 {
    slope((x[i + 1] - x[i]).abs(), (x[i + 2] - x[i + 1]).abs())
  }
  fn rank16(x : Array[Double], i : Int32) -> Int32 {
    let mut rank = 0
    for j in i..<(i + 16) {
      rank += slope(x[j], x[i + 16])
    }
    rank
  }
  fn scan(starts : Array[Int32], stride : Int32, steps : Bool) -> Array[Int32] {
    let width = 2048 - stride
    fn feature(x : Array[Double], i : Int32) -> Int32 {
      if steps {
        // Compare adjacent step magnitudes. This survives gain and polarity
        // changes even when the local rank repeats for a whole ramp.
        turn(x, i)
      } else if stride == 16 {
        // Signed rank among the preceding 16 samples distinguishes
        // recurring phases even when adjacent step sizes repeat.
        // Inversion negates the rank, including when samples tie.
        rank16(x, i)
      } else {
        slope(x[i], x[i + stride])
      }
    }
    let base = 65599
    let mut power = 1
    for _ in 0..<width {
      power *= base
    }
    let keys = []
    let buckets : Map[Int32, Array[Int32]] = Map([])
    for start in starts {
      let mut hash = 0
      for i in start..<(start + width) {
        hash = hash * base + feature(source, i)
      }
      keys.push(hash.abs())
      buckets[hash.abs()] = []
    }
    let mut hash = 0
    for i in 0..<(target.length() - stride) {
      hash = hash * base + feature(target, i)
      if i >= width {
        hash -= power * feature(target, i - width)
      }
      if i >= width - 1 &&
        buckets.get(hash.abs()) is Some(bucket) &&
        bucket.length() < 16 {
        bucket.push(i - (width - 1))
      }
    }
    let overflow = []
    for j, start in starts {
      let bucket = buckets[keys[j]]
      if bucket.length() == 16 {
        overflow.push(start)
      }
      for found in bucket {
        pairs.push((start, found))
      }
    }
    overflow
  }
  // Alternating signals can share every adjacent slope while differing
  // in their envelope. Keep the original candidates and compare samples
  // two apart only for full buckets. All hashes span exactly 2048 samples.
  let repeated = scan(starts, 1, false)
  if !repeated.is_empty() {
    let periodic = scan(repeated, 2, false)
    if !periodic.is_empty() {
      let ramps = scan(periodic, 16, false)
      if !ramps.is_empty() {
        ignore(scan(ramps, 2, true))
      }
    }
  }
  // Rounding low-gain PCM can flip a few comparisons in a full hash.
  // Search short, separated runs of step changes as independent anchors.
  // A hit only nominates a start; the caller verifies all 2048 samples.
  fn probe(
    width : Int32,
    stride : Int32,
    offsets : Array[Int32],
    feature : (Array[Double], Int32) -> Int32,
  ) -> Unit {
    fn canonical(key : Int32) -> Int32 {
      if stride == 16 {
        key.abs()
      } else {
        key
      }
    }
    let chunks : Map[Int32, Array[Int32]] = Map([])
    let queries = []
    let base = 65599
    let mut power = 1
    for _ in 0..<width {
      power *= base
    }
    for start in starts {
      for off in offsets {
        let mut key = 0
        for i in (start + off)..<(start + off + width) {
          key = key * base + feature(source, i)
        }
        chunks[canonical(key)] = []
        queries.push((start, off, canonical(key)))
      }
    }
    let history = Array::make(width, 0)
    let mut key = 0
    for i in 0..<(target.length() - stride) {
      let v = feature(target, i)
      key = key * base + v
      if i >= width {
        key -= power * history[i % width]
      }
      history[i % width] = v
      if i >= width - 1 &&
        chunks.get(canonical(key)) is Some(bucket) &&
        bucket.length() < 4 {
        bucket.push(i - (width - 1))
      }
    }
    for (start, off, key) in queries {
      for pos in chunks[key] {
        let found = pos - off
        if found >= 0 && found + 2048 <= target.length() {
          pairs.push((start, found))
        }
      }
    }
  }
  probe(32, 2, [0, 283, 573, 859, 1153, 1439, 1723, 2014], turn)
  // Periodic ramps with varying levels can have identical local turns.
  // Short rank runs survive damage elsewhere in the 2048-sample clip.
  probe(128, 16, [32, 672, 1320, 1856], rank16)
  pairs
}

///|
/// Extra windows may veto a translation, never increase trend support.
fn check_shift(
  a : Array[Double],
  b : Array[Double],
  baseline : Int32,
  lag : Int32,
  skipped : Array[Int32],
  candidates : Array[Int32],
) -> WindowConflict? {
  let first = if baseline < 0 { -baseline } else { 0 }
  let last = overlap_end(a, b, baseline) - 2048
  let expected = lag - baseline
  // Unlike the FFT inputs, these slices still have the original gain.
  fn strength(u : Array[Double], v : Array[Double], d : Int32) -> Double {
    guard centered(u, u.length()) is Some(p) else { return 0.0 }
    guard centered(v, v.length()) is Some(q) else { return 0.0 }
    correlation(p, q, d).abs()
  }
  // Only for vetoing a distant copy. A few clicks can dominate Pearson
  // even when the remaining sample pairs agree almost exactly.
  fn copy_match(u : Array[Double], v : Array[Double]) -> Bool {
    guard centered(u, 2048) is Some(p) else { return false }
    guard centered(v, 2048) is Some(q) else { return false }
    if correlation(p, q, 0).abs() >= 0.9999 {
      return true
    }
    let mut xx = 0.0
    let mut yy = 0.0
    for i in 0..<2048 {
      xx += p[i] * p[i]
      yy += q[i] * q[i]
    }
    // Each channel can have fewer than 2048/25 such outliers by
    // total energy. Even disjoint outliers retain at least 1886 pairs.
    let mut kept = 0
    for i in 0..<2048 {
      if p[i] * p[i] * 2048.0 > 25.0 * xx || q[i] * q[i] * 2048.0 > 25.0 * yy {
        continue
      }
      p[kept] = u[i]
      q[kept] = v[i]
      kept += 1
    }
    kept < 2048 &&
    strength(p[:kept].to_owned(), q[:kept].to_owned(), 0) >= 0.9999
  }
  // A displaced copy can straddle two probes. Slide a whole window
  // across the half-stride on either side, at one fixed candidate lag.
  // Rolling moments only nominate a start. Recheck on the original
  // slices so cancellation on quiet or constant spans cannot veto a shift.
  fn sliding_match(center : Int32, d : Int32) -> (Int32, Double)? {
    let first = if d < 0 { -d } else { 0 }
    let last = overlap_end(a, b, d) - 2048
    let lo = if center - 512 < first { first } else { center - 512 }
    let hi = if center + 512 > last { last } else { center + 512 }
    if lo > hi {
      return None
    }
    let n = hi - lo + 2048
    guard centered(a[lo:lo + n].to_owned(), n) is Some(u) else { return None }
    guard centered(b[lo + d:lo + d + n].to_owned(), n) is Some(v) else {
      return None
    }
    let mut sx = 0.0
    let mut sy = 0.0
    let mut xx = 0.0
    let mut yy = 0.0
    let mut xy = 0.0
    let mut best = -1
    let mut score = 0.0
    for i in 0..<n {
      let x = u[i]
      let y = v[i]
      sx += x
      sy += y
      xx += x * x
      yy += y * y
      xy += x * y
      if i >= 2048 {
        let old_x = u[i - 2048]
        let old_y = v[i - 2048]
        sx -= old_x
        sy -= old_y
        xx -= old_x * old_x
        yy -= old_y * old_y
        xy -= old_x * old_y
      }
      if i >= 2047 {
        let vx = xx - sx * sx / 2048.0
        let vy = yy - sy * sy / 2048.0
        let cov = xy - sx * sy / 2048.0
        if vx > 0.0 && vy > 0.0 && cov * cov > score * vx * vy {
          score = cov * cov / (vx * vy)
          best = lo + i - 2047
        }
      }
    }
    if best < 0 || score <= 0.9 {
      return None
    }
    let verified = strength(
      a[best:best + 2048].to_owned(),
      b[best + d:best + d + 2048].to_owned(),
      0,
    )
    if verified >= 0.95 {
      Some((best, verified))
    } else {
      None
    }
  }
  // A good local match need not exclude an even stronger displaced
  // copy. Sweep each PHAT candidate once, including trusted windows.
  // Anchor each end in turn: either track may contain the edit.
  fn weaker_at(x : Int32, score : Double) -> Bool {
    let y = x + lag
    x >= 0 &&
    y >= 0 &&
    x + 2048 <= a.length() &&
    y + 2048 <= b.length() &&
    strength(a[x:x + 2048].to_owned(), b[y:y + 2048].to_owned(), 0) <
    0.95 * score
  }
  let mut fallback : WindowConflict? = None
  let mut best_score = 0.0
  for d in candidates {
    let lo = if d < 0 { -d } else { 0 }
    let hi = overlap_end(a, b, d) - 2048
    for center = lo; center <= hi + 512; center = center + 1024 {
      if sliding_match(center, d) is Some(hit) {
        let (x, score) = sliding_match(hit.0, d).unwrap_or(hit)
        let other = x + d - lag
        let weak_a = weaker_at(x, score)
        let weak_b = weaker_at(other, score)
        if weak_a || weak_b {
          // An unchanged periodic passage can correlate with itself across
          // a dropout. Check whether the same displacement was already
          // equally strong within the track containing the weak anchor.
          if score < 0.9999 && weak_a != weak_b {
            let track = if weak_a { a } else { b }
            let offset = if weak_a { 0 } else { lag }
            let u = x + offset
            let v = other + offset
            if u >= 0 &&
              v >= 0 &&
              u + 2048 <= track.length() &&
              v + 2048 <= track.length() &&
              strength(
                track[u:u + 2048].to_owned(),
                track[v:v + 2048].to_owned(),
                0,
              ) >=
              score - 0.0000000001 {
              continue
            }
          }
          // Defer weaker PHAT matches until the quiet-window search
          // has had a chance to locate an exact displaced copy.
          if score >= 0.9999 {
            return Some({ start_a: x, lag: d, reliable: false, })
          }
          if score > best_score {
            best_score = score
            fallback = Some({ start_a: x, lag: d, reliable: false, })
          }
        }
      }
    }
  }
  // Bound extra full-track transforms even on heavily gated recordings.
  let pending_a : Array[Int32] = []
  let pending_b : Array[Int32] = []
  let mut wide_left = 2
  let mut wide_right = 2
  fn probe(x : Int32, search_a : Bool, search_b : Bool) -> WindowConflict? {
    let y = x + baseline
    let left = a[x:x + 2048].to_owned()
    let right = b[y:y + 2048].to_owned()
    let nearby = estimate(left, right, 1024)
    if nearby is Some(hit) && hit.reliable && hit.lag == expected {
      return None
    }
    let aligned = strength(left, right, expected)
    if nearby is Some(other) && (other.lag - expected).abs() > 1 {
      if other.reliable || (other.rho.abs() >= 0.9999 && aligned < 0.9999) {
        return Some({
          start_a: x,
          lag: baseline + other.lag,
          reliable: other.reliable,
        })
      }
    }
    if aligned >= 0.6 {
      return None
    }
    // Equal-size windows cannot test a displacement past half their size.
    // A complete copy can still be found in either track's neighborhood.
    // Require a strong full-window match before vetoing a global shift.
    for
      (clip, track, center, reverse) in [
        (left, b, x + lag, false),
        (right, a, y - lag, true),
      ] {
      let lo = if center < 4096 { 0 } else { center - 4096 }
      let hi = if center + 6144 > track.length() {
        track.length()
      } else {
        center + 6144
      }
      if hi - lo <= 2048 {
        continue
      }
      if estimate_clip(clip, track[lo:hi].to_owned(), hi - lo - 1024)
        is Some(copy) &&
        copy.reliable &&
        copy.overlap == 2048 &&
        copy.rho.abs() >= 0.95 {
        let found = lo + copy.lag
        let d = if reverse { y - found } else { found - x }
        if (d - lag).abs() > 1 {
          return Some({
            start_a: if reverse {
              found
            } else {
              x
            },
            lag: d,
            reliable: true,
          })
        }
      }
    }
    // A quiet edit may contribute no dominant whole-track PHAT peak.
    // Search the nominated clip in the opposite track past the local
    // radius. Require a complete, unique match, never a partial edge.
    for (clip, track, reverse) in [(left, b, false), (right, a, true)] {
      if clip.all(v => v == clip[0]) {
        continue
      }
      if reverse {
        if !search_b {
          continue
        }
        pending_b.push(y)
        if wide_right == 0 {
          continue
        }
        wide_right -= 1
      } else {
        if !search_a {
          continue
        }
        pending_a.push(x)
        if wide_left == 0 {
          continue
        }
        wide_left -= 1
      }
      if estimate_clip(clip, track, track.length() - 1024) is Some(copy) &&
        copy.reliable &&
        copy.overlap == 2048 &&
        copy.rho.abs() >= 0.95 {
        let d = if reverse { y - copy.lag } else { copy.lag - x }
        if (d - lag).abs() > 4096 {
          return Some({
            start_a: if reverse {
              copy.lag
            } else {
              x
            },
            lag: d,
            reliable: true,
          })
        }
      }
    }
    None
  }
  for i in skipped {
    if probe(first + 2048 * i, false, false) is Some(c) {
      return Some(c)
    }
  }
  // An edit split between two trusted windows can evade both. Probe
  // their midpoint and the trailing fragment without padding the signal.
  for x = first + 1024; x <= last; x = x + 2048 {
    if probe(x, false, false) is Some(c) {
      return Some(c)
    }
  }
  // Loud edges can hide a quiet splice from both neighboring probes.
  // Slide the energy of a full window between grid points. A trough
  // nominates a start only; probe still has to find a displaced match.
  fn trough(track : Array[Double], lo : Int32, span : Int32) -> Int32? {
    let mut scale = 0.0
    for i in lo..<(lo + span + 2048) {
      if track[i].abs() > scale {
        scale = track[i].abs()
      }
    }
    if scale == 0.0 {
      return None
    }
    fn power(i : Int32) -> Double {
      let v = track[lo + i] / scale
      v * v
    }
    let mut energy = 0.0
    for i in 0..<2048 {
      energy += power(i)
    }
    let left = energy
    let mut low = left
    let mut offset = 0
    for i in 0..<span {
      energy += power(i + 2048) - power(i)
      if energy < low {
        low = energy
        offset = i + 1
      }
    }
    // At the physical boundary there may be no loud neighbor on one
    // side. Still require an observed contrast on at least one side.
    let from_left = low < 0.05 * left
    let from_right = low < 0.05 * energy
    if (from_left || from_right) &&
      (from_left || lo == 0) &&
      (from_right || lo + span + 2048 == track.length()) {
      Some(offset)
    } else {
      None
    }
  }
  // Overlap the search intervals so a splice exactly on a grid point
  // can also be an interior minimum.
  let mut previous_a = -1
  let mut previous_b = -1
  for x = first; x < last; x = x + 512 {
    let span = if last - x < 1024 { last - x } else { 1024 }
    let left = trough(a, x, span)
    let right = trough(b, x + baseline, span)
    if left is Some(t) && x + t != previous_a {
      previous_a = x + t
      if probe(x + t, true, right == left) is Some(c) {
        return Some(c)
      }
    }
    if right is Some(t) && x + t != previous_b {
      previous_b = x + t
      if right != left && probe(x + t, false, true) is Some(c) {
        return Some(c)
      }
    }
  }
  if (last - first) % 1024 != 0 && probe(last, false, false) is Some(c) {
    return Some(c)
  }
  // Index unresolved clips together, including those with ambiguous
  // PHAT peaks. One rolling pass per opposite track, no extra FFT.
  for
    (starts, source, target, reverse) in [
      (pending_a, a, b, false),
      (pending_b, b, a, true),
    ] {
    if starts.is_empty() {
      continue
    }
    let hits : Map[Int32, Array[Int32]] = Map([])
    // A flat center or a periodic passage can saturate one bucket.
    // Seven disjoint 15-sample anchors leave at least one intact
    // after six isolated corrupt samples. Bucket hits only nominate
    // candidates; original samples still decide the conflict.
    let anchors = []
    for start in starts {
      let keys = []
      let offsets = [256, 1017, 1776, 512, 768, 1280, 1536]
      // Add one low-crest slope word per quarter. An isolated impulse
      // contributes at most two large steps; flat runs have no direction
      // changes. The score is invariant to polarity and uniform gain.
      for q in 0..<4 {
        let mut best = 0.0
        let mut offset = -1
        let mut smooth = 0.0
        let mut magnitude = -1
        for block in 0..<32 {
          let off = q * 512 + block * 16
          let mut peak = 0.0
          let mut total = 0.0
          let mut rising = 0
          let mut falling = 0
          for i in (start + off)..<(start + off + 14) {
            let d = source[i + 1] - source[i]
            if d > 0.0 {
              rising += 1
            } else if d < 0.0 {
              falling += 1
            }
            if d.abs() > peak {
              peak = d.abs()
            }
            total += d.abs()
          }
          // Repeated ramps can share every slope sign. Pick a clean
          // block independently of sign balance and compare step sizes.
          if peak > 0.0 && total / peak > smooth {
            smooth = total / peak
            magnitude = off
          }
          if peak > 0.0 && rising >= 3 && falling >= 3 && total / peak > best {
            best = total / peak
            offset = off
          }
        }
        if magnitude >= 0 {
          let mut word = 0
          for i in (start + magnitude)..<(start + magnitude + 14) {
            word = step_word(word, source, i)
          }
          // Bit 28 keeps magnitude and sign buckets disjoint.
          let key = word | 0x10000000
          keys.push((magnitude, key))
          hits[key] = []
        }
        if offset >= 0 && !offsets.contains(offset) {
          offsets.push(offset)
        }
      }
      for off in offsets {
        let mut word = 0
        for i in (start + off)..<(start + off + 14) {
          word = slope_word(word, source[i], source[i + 1])
        }
        let key = polarity_key(word)
        keys.push((off, key))
        hits[key] = []
      }
      anchors.push(keys)
    }
    let mut word = 0
    let mut steps = 0
    for i in 0..<(target.length() - 1) {
      if i > 0 {
        steps = step_word(steps, target, i - 1)
        if i >= 14 &&
          hits.get(steps | 0x10000000) is Some(bucket) &&
          bucket.length() < 32 {
          bucket.push(i - 14)
        }
      }
      word = slope_word(word, target[i], target[i + 1])
      if i >= 13 &&
        hits.get(polarity_key(word)) is Some(bucket) &&
        bucket.length() < 32 {
        bucket.push(i - 13)
      }
    }
    let saturated = []
    for j, start in starts {
      // Direction-biased ramps may miss every bucket without filling
      // one. Nominate these for rank checks even on an empty lookup.
      let mut balance = 0
      for i in start..<(start + 2047) {
        balance += slope(source[i], source[i + 1])
      }
      let mut full = balance.abs() >= 1024
      let clip = source[start:start + 2048].to_owned()
      let checked : Map[Int32, Bool] = Map([])
      for (off, key) in anchors[j] {
        let bucket = hits[key]
        if bucket.length() == 32 {
          full = true
        }
        for anchor in bucket {
          let found = anchor - off
          if found < 0 ||
            found + 2048 > target.length() ||
            checked.contains(found) {
            continue
          }
          checked[found] = true
          let d = if reverse { start - found } else { found - start }
          if (d - lag).abs() > 4096 &&
            copy_match(clip, target[found:found + 2048].to_owned()) {
            // This proves a conflicting copy, not a unique source location.
            return Some({
              start_a: if reverse {
                found
              } else {
                start
              },
              lag: d,
              reliable: false,
            })
          }
        }
      }
      if full {
        saturated.push(start)
      }
    }
    if !saturated.is_empty() {
      for (start, found) in dense_candidates(source, target, saturated) {
        let d = if reverse { start - found } else { found - start }
        // Fingerprints only nominate candidates. Validate original
        // samples and never claim a unique location from a hash.
        if (d - lag).abs() > 4096 &&
          copy_match(
            source[start:start + 2048].to_owned(),
            target[found:found + 2048].to_owned(),
          ) {
          return Some({
            start_a: if reverse {
              found
            } else {
              start
            },
            lag: d,
            reliable: false,
          })
        }
      }
    }
  }
  fallback
}

///|
/// The spectral result is evidence, not permission to shift the whole track.
/// Only advice == "shift" supports a single translation by result.lag.
#derive(ToJson, Debug)
pub struct Review {
  result : Estimate
  trend : Trend?
  baseline : Int32
  windows : Int32
  advice : String
  conflict : WindowConflict?
}

///|
// An edit may reverse polarity while keeping the same delay. Check the
// actual overlap, including its tail, before permitting a global inversion.
fn polarity_conflict(
  a : Array[Double],
  b : Array[Double],
  result : Estimate,
) -> WindowConflict? {
  let lag = result.lag
  let first = if lag < 0 { -lag } else { 0 }
  let end = overlap_end(a, b, lag)
  fn opposite(x : Int32, size : Int32, cutoff : Double) -> Bool {
    let y = x + lag
    guard centered(a[x:x + size].to_owned(), size) is Some(u) &&
      centered(b[y:y + size].to_owned(), size) is Some(v) else {
      return false
    }
    let rho = correlation(u, v, 0)
    rho.abs() >= cutoff && (rho < 0.0) != (result.rho < 0.0)
  }
  // Preserve the long, noise-tolerant check. A short splice must reverse
  // two disjoint blocks independently, so one isolated click cannot vote twice.
  // At stride 32, even the worst phase leaves 224 - 31 >= 192
  // samples for both votes. Keep the long scan at its original stride.
  for (size, stride) in [(384, 128), (192, 32)] {
    let last = end - size
    let mut x = first
    while x <= last {
      let hit = if size == 384 {
        opposite(x, size, 0.80)
      } else {
        opposite(x, 96, 0.95) && opposite(x + 96, 96, 0.95)
      }
      if hit {
        return Some({ start_a: x, lag, reliable: false, })
      }
      if x == last {
        break
      }
      x = (x + stride).min(last)
    }
  }
  None
}

///|
// A 512-sample splice can disappear inside a reliable 2048-sample window.
// Index two slope words per suspect B block. They nominate offsets only:
// independent centered correlations must confirm both halves of the copy.
fn scan_displaced(
  a : Array[Double],
  b : Array[Double],
  lag : Int32,
  half : Int32,
  stride : Int32,
  offset : Int32,
  step : Int32,
) -> WindowConflict? {
  let span = 2 * half
  let first = if lag > 0 { lag } else { 0 }
  let end = overlap_end(a, b, lag) + lag
  let pending : Map[(Int32, Int32), Array[Int32]] = Map([])
  // Quantization can tie a pair in the source but noise almost always
  // breaks that tie in the copy. In the secondary index only, group ties
  // with rising slopes; correlation still decides every proposed match.
  fn key(v : Int32) -> Int32 {
    polarity_key(if step == 1 { v } else { v & 0x0aaaaaaa })
  }
  fn word(track : Array[Double], start : Int32) -> Int32 {
    let mut v = 0
    for i in start..<(start + 14) {
      v = slope_word(v, track[i], track[i + step])
    }
    key(v)
  }
  fn score(x : Int32, y : Int32, n : Int32) -> Double {
    guard centered(a[x:x + n].to_owned(), n) is Some(u) &&
      centered(b[y:y + n].to_owned(), n) is Some(v) else {
      return 0.0
    }
    correlation(u, v, 0)
  }
  // Constant halves have zero variance, so they cannot pass either
  // Pearson vote. Ignore them before reserving a bucket or a check.
  fn flat_half(track : Array[Double], start : Int32) -> Bool {
    // A single click in each otherwise silent half can correlate perfectly.
    if half == 64 {
      for at in [start, start + half] {
        let mut changes = 0
        for i in (at + 1)..<(at + half) {
          if track[i] != track[i - 1] {
            changes += 1
          }
          if changes >= 4 {
            break
          }
        }
        if changes < 4 {
          return true
        }
      }
      return false
    }
    track[start:start + half].all(v => v == track[start]) ||
    track[start + half:start + span].all(v => v == track[start + half])
  }
  // A noisy match needs independent support outside the fingerprint
  // window. Require the same signed delay across three disjoint blocks,
  // plus a substantial improvement over the proposed whole-track shift.
  fn supported(x : Int32, y : Int32, negative : Bool) -> Bool {
    let mut votes = 0
    for delta in [-128, -64, 0, 64, 128, 192] {
      let u = x + delta
      let v = y + delta
      if u < 0 || v < first || u + 64 > a.length() || v + 64 > end {
        votes = 0
        continue
      }
      let r = score(u, v, 64)
      if r.abs() < 0.97 || (r < 0.0) != negative {
        votes = 0
        continue
      }
      votes += 1
      if votes >= 3 &&
        score(u - 128, v - 128, 192) * (if negative { -1.0 } else { 1.0 }) >=
        0.985 &&
        score(v - 128 - lag, v - 128, 192).abs() < 0.80 {
        return true
      }
    }
    false
  }
  for y = first; y + span <= end; y = y + stride {
    if flat_half(b, y) {
      continue
    }
    if score(y - lag, y, span).abs() >= 0.90 {
      continue
    }
    let key = (word(b, y + offset), word(b, y + half + offset))
    match pending.get(key) {
      None => pending[key] = [y]
      Some(bucket) => if bucket.length() < 8 { bucket.push(y) }
    }
  }
  if pending.is_empty() {
    return None
  }
  let mut left = 0
  let mut right = 0
  // A partial overlap near a cut can pass the noisy test a few samples
  // before a complete copy. Prefer exact evidence within this scan.
  let mut fallback : WindowConflict? = None
  let mut checks = 0
  for i in 0..<(a.length() - span + 14) {
    left = slope_word(left, a[i + offset], a[i + offset + step])
    right = slope_word(right, a[i + half + offset], a[i + half + offset + step])
    if i < 13 {
      continue
    }
    let x = i - 13
    guard pending.get((key(left), key(right))) is Some(bucket) else { continue }
    if flat_half(a, x) {
      continue
    }
    for y in bucket {
      let d = y - x
      // Fingerprints already nominate candidates over the entire track.
      // Recheck near and distant copies with the same two-block test.
      if (d - lag).abs() <= 1 {
        continue
      }
      checks += 1
      if checks > 4096 {
        return fallback
      }
      let r = score(x, y, half)
      if r.abs() < 0.97 || (half != 64 && r.abs() < 0.9999) {
        continue
      }
      let t = score(x + half, y + half, half)
      if (r < 0.0) != (t < 0.0) {
        continue
      }
      let exact = r.abs() >= 0.9999 &&
        t.abs() >= 0.9999 &&
        (half == 192 || score(x, y, span).abs() >= 0.9999)
      if exact {
        return Some({ start_a: x, lag: d, reliable: false, })
      }
      if fallback is None &&
        half == 64 &&
        t.abs() >= 0.97 &&
        supported(x, y, r < 0.0) {
        fallback = Some({ start_a: x, lag: d, reliable: false, })
      }
    }
  }
  fallback
}

///|
fn displaced_block(
  a : Array[Double],
  b : Array[Double],
  lag : Int32,
) -> WindowConflict? {
  // Prefer the longer certificate in either direction. A 32-sample
  // stride puts a whole 128-sample probe inside any 160-sample edit.
  // Disjoint slope words let one local perturbation miss either key
  // without weakening the two half-window and full-window checks.
  // The fallback short key compares samples farther apart. Smooth speech
  // often keeps this ordering even when adjacent slopes flip in noise.
  for
    (half, stride, offset, step) in [
      (192, 128, 80, 1),
      (64, 32, 16, 1),
      (64, 32, 32, 1),
      (64, 32, 32, 11),
      // Vary both the phase and baseline so that a flipped slope in
      // the 11-sample probe need not suppress a strong noisy match.
      (64, 32, 8, 19),
    ] {
    if scan_displaced(a, b, lag, half, stride, offset, step) is Some(c) {
      return Some(c)
    }
    if scan_displaced(b, a, -lag, half, stride, offset, step) is Some(c) {
      return Some({ start_a: c.start_a + c.lag, lag: -c.lag, reliable: false, })
    }
  }
  None
}

///|
/// Cross-check the PHAT candidate with independent 2048-sample windows.
/// Fewer than five windows can veto a shift but cannot establish drift.
pub fn review(a : Array[Double], b : Array[Double], limit : Int32) -> Review? {
  guard estimate_with_peak(a, b, limit, true) is Some((result, candidates)) else {
    return None
  }
  let baseline = if result.lag.abs() > 256 { result.lag } else { 0 }
  let start = if baseline < 0 { -baseline } else { 0 }
  let windows = (overlap_end(a, b, baseline) - start) / 2048
  let fit = trend(a, b, 2048, 256, baseline~)
  let candidate = if result.reliable { "shift" } else { "weak" }
  let decision = if result.outside_lag is Some(_) ||
    (result.rival >= 0.6 && result.rival >= 0.95 * result.rho.abs()) {
    "repeat"
  } else if fit is Some(t) {
    if t.direction == "ambiguous" {
      "ambiguous"
    } else if t.direction != "static_possible" {
      "drift"
    } else if t.ppm != 0.0 {
      "static_possible"
    } else if t.shift_range is Some((lo, hi)) &&
      lo <= result.lag &&
      result.lag <= hi {
      candidate
    } else {
      "offset_conflict"
    }
  } else if windows >= 5 {
    "inconsistent"
  } else {
    candidate
  }
  // Five windows are needed to estimate drift, not to disprove a shift.
  // Without a trend none of the full windows has been checked yet.
  let conflict = if decision == "shift" && windows > 0 {
    let unchecked = match fit {
      Some(t) => t.skipped_windows
      None => Array::makei(windows, i => i)
    }
    check_shift(a, b, baseline, result.lag, unchecked, candidates)
  } else {
    None
  }
  if decision == "shift" &&
    conflict is None &&
    polarity_conflict(a, b, result) is Some(c) {
    return Some({
      result,
      trend: fit,
      baseline,
      windows,
      advice: "polarity_conflict",
      conflict: Some(c),
    })
  }
  if decision == "shift" &&
    conflict is None &&
    displaced_block(a, b, result.lag) is Some(c) {
    return Some({
      result,
      trend: fit,
      baseline,
      windows,
      advice: "window_conflict",
      conflict: Some(c),
    })
  }
  let advice = if conflict is Some(_) { "window_conflict" } else { decision }
  Some({ result, trend: fit, baseline, windows, advice, conflict, })
}

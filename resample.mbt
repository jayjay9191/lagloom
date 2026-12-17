///|
const MAX_CLIP : Int32 = 262144

///|
/// Interpolate a finite, continuous interval only. Windowed sinc with a
/// radius of eight samples, normalized per output point for DC preservation.
/// Scale down the cutoff when the source advances faster than the destination.
fn AlignmentSpan::interpolate(
  self : AlignmentSpan,
  b : Array[Double],
  position : Double,
  cutoff : Double,
) -> Double? {
  let center = position.to_int()
  if cutoff == 1.0 && position == center.to_double() {
    if center < 0 || center >= b.length() || !b[center].is_finite() {
      return None
    }
    return Some(b[center])
  }
  // For a non-integer center the filter uses floor(x)-7 through floor(x)+8.
  // Refuse the entire request if any tap reaches across a gap.
  if center < 7 ||
    center >= b.length() - 8 ||
    (center - 7).to_double() < self.b_start ||
    (center + 8).to_double() > self.b_end {
    return None
  }
  // Normalize before multiplication: a Hann weight can approach two
  // even when the final normalized sample fits in a finite Double.
  let mut peak = 0.0
  for i in (center - 7)..<(center + 9) {
    let magnitude = b[i].abs()
    if !magnitude.is_finite() {
      return None
    }
    if magnitude > peak {
      peak = magnitude
    }
  }
  if peak == 0.0 {
    return Some(0.0)
  }
  let mut total = 0.0
  let mut norm = 0.0
  for i in (center - 7)..<(center + 9) {
    let distance = @math.PI * (position - i.to_double())
    let phase = distance * cutoff
    let sinc = if phase == 0.0 { 1.0 } else { @math.sin(phase) / phase }
    let weight = sinc * (1.0 + @math.cos(distance / 8.0))
    total += weight * (b[i] / peak)
    norm += weight
  }
  let value = total / norm * peak
  if value.is_finite() {
    Some(value)
  } else {
    None
  }
}

///|
/// Resample B onto integer coordinates [start, start + count) in A.
/// Refuse discontinuities and out-of-bounds taps. B must be the track
/// used in the fit or another synchronous channel of the same recording.
/// This corrects time only, leaving polarity and amplitude unchanged.
pub fn Trend::align(
  self : Trend,
  b : Array[Double],
  start : Int32,
  count : Int32,
) -> Array[Double]? {
  if start < 0 || count <= 0 || count > MAX_CLIP {
    return None
  }
  let first = start.to_double()
  let last = first + (count - 1).to_double()
  let scale = 1.0 + self.clock.numerator / self.clock.denominator
  let cutoff = if scale > 1.0 { 1.0 / scale } else { 1.0 }
  for span in self.spans {
    if first < span.a_start || last > span.a_end {
      continue
    }
    let output = Array::make(count, 0.0)
    for i in 0..<count {
      let position = self.clock.forward(first + i.to_double())
      guard span.interpolate(b, position, cutoff) is Some(value) else {
        return None
      }
      output[i] = value
    }
    return Some(output)
  }
  None
}

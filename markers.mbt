///|
/// The two origins are the centers of the first search windows.
/// For x relative to origin_a, the extra delay is
/// (bias + numerator * x) / denominator. Use Trend for range checks.
#derive(ToJson, Debug)
pub struct ClockMap {
  origin_a : Double
  origin_b : Double
  bias : Double
  numerator : Double
  denominator : Double
}

///|
/// Keep the bulk translation separate from the fractional delay. A
/// rounded rate times a large absolute sample can lose an exact integer.
fn ClockMap::forward(self : ClockMap, sample : Double) -> Double {
  let x = sample - self.origin_a
  self.origin_b + x + (self.bias + self.numerator * x) / self.denominator
}

///|
fn ClockMap::inverse(self : ClockMap, sample : Double) -> Double {
  let y = sample - self.origin_b
  self.origin_a +
  y -
  (self.bias + self.numerator * y) / (self.denominator + self.numerator)
}

///|
/// Closed intervals of fitted sample positions. Only adjacent inliers are
/// connected. No interpolation across a dropout or a rejected local lag.
#derive(ToJson, Debug)
pub struct AlignmentSpan {
  a_start : Double
  a_end : Double
  b_start : Double
  b_end : Double
  // Suggested first block on A, with room for the interpolation taps.
  // A zero count means the span only supports marker conversion.
  clip_start : Int32
  clip_count : Int32
}

///|
fn aligned_spans(
  indices : Array[Int32],
  clock : ClockMap,
  window : Int32,
  b_length : Int32,
) -> Array[AlignmentSpan] {
  let origin = clock.origin_a
  let offset = clock.bias / clock.denominator
  let scale = 1.0 + clock.numerator / clock.denominator
  let spans = []
  if scale <= 0.0 {
    return spans
  }
  // Integer translations read a single sample. Otherwise leave eight
  // samples of support on B at each end, expressed in A coordinates.
  let padding = if scale == 1.0 && offset == offset.floor() {
    0.0
  } else {
    (8.0 / scale).ceil()
  }
  let mut j = 0
  while j < indices.length() {
    let start = j
    j += 1
    while j < indices.length() && indices[j] == indices[j - 1] + 1 {
      j += 1
    }
    if j - start < 2 {
      continue
    }
    let a_start = origin + (indices[start] * window).to_double()
    let a_end = origin + (indices[j - 1] * window).to_double()
    let b_start = clock.forward(a_start)
    let b_end = clock.forward(a_end)
    if b_start >= 0.0 && b_end <= (b_length - 1).to_double() {
      let first = a_start.ceil() + padding
      let last = a_end.floor() - padding
      let (clip_start, clip_count) = if last < first {
        (a_start.ceil().to_int(), 0)
      } else {
        let count = (last - first).to_int() + 1
        (first.to_int(), if count > MAX_CLIP { MAX_CLIP } else { count })
      }
      spans.push({ a_start, a_end, b_start, b_end, clip_start, clip_count, })
    }
  }
  spans
}

///|
/// Map a marker between tracks without extrapolation. Samples can be
/// fractional. Exact endpoints are returned unchanged on either round trip.
pub fn Trend::to_b(self : Trend, sample : Double) -> Double? {
  for span in self.spans {
    if sample >= span.a_start && sample <= span.a_end {
      return Some(self.clock.forward(sample))
    }
  }
  None
}

///|
pub fn Trend::to_a(self : Trend, sample : Double) -> Double? {
  for span in self.spans {
    if sample == span.b_start {
      return Some(span.a_start)
    }
    if sample == span.b_end {
      return Some(span.a_end)
    }
    if sample > span.b_start && sample < span.b_end {
      return Some(self.clock.inverse(sample))
    }
  }
  None
}

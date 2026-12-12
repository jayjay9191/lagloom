///|
/// Fit a clock trend over non-overlapping windows. Positive ppm means B falls
/// further behind over time. The first and last inlier centers are in original
/// A sample coordinates, including any crop from a negative baseline.
#derive(ToJson, Debug)
pub struct Trend {
  median_error : Double
  skipped_windows : Array[Int32]
  outlier_windows : Array[Int32]
  spans : Array[AlignmentSpan]
  first_center : Double
  last_center : Double
  inlier_span : Int32
  max_error : Double
  span : Int32
  ppm : Double
  // Closed range of slopes satisfying all inlier delays within one sample.
  min_ppm : Double
  max_ppm : Double
  offset : Double
  accepted : Int32
  inliers : Int32
  windows : Int32
}

///|
fn median(values : Array[Double]) -> Double {
  values.sort()
  let n = values.length()
  (values[n / 2] + values[(n - 1) / 2]) / 2.0
}

///|
/// Theil-Sen fit of integer delays at window centers. The maximum tolerated
/// residual is one sample. A trailing partial window is ignored.
pub fn trend(
  a : Array[Double],
  b : Array[Double],
  window : Int32,
  limit : Int32,
  baseline~ : Int32 = 0,
) -> Trend? {
  if window < 16 ||
    window > 262144 ||
    baseline <= -a.length() ||
    baseline >= b.length() ||
    limit <= 0 ||
    limit > window / 2 {
    return None
  }
  // Crop only the non-overlap. Keep the fit in original A coordinates
  // and add the coarse delay back to every local residual.
  let a0 = if baseline < 0 { -baseline } else { 0 }
  let b0 = if baseline > 0 { baseline } else { 0 }
  let a_left = a.length() - a0
  let b_left = b.length() - b0
  let shared = if a_left < b_left { a_left } else { b_left }
  let windows = shared / window
  if windows < 5 || windows > 128 {
    return None
  }
  let skipped_windows = []
  let outlier_windows = []
  let indices = []
  let delays = []
  for i in 0..<windows {
    let start = i * window + a0
    let other = i * window + b0
    if estimate(
        a[start:start + window].to_owned(),
        b[other:other + window].to_owned(),
        limit,
      )
      is Some(r) &&
      r.reliable {
      delays.push(r.lag)
      indices.push(i)
    } else {
      skipped_windows.push(i)
    }
  }
  let accepted = delays.length()
  if accepted < 4 || accepted * 2 <= windows {
    return None
  }
  // Fit in window indices with integer sample delays. Rounding a slope
  // before classification can turn an exact one-sample inlier into an outlier.
  // Cross products are bounded by 262144 * 127, so Int32 is sufficient.
  let slopes = []
  for j in 1..<accepted {
    for i in 0..<j {
      slopes.push((delays[j] - delays[i], indices[j] - indices[i]))
    }
  }
  slopes.sort_by((a, b) => (a.0 * b.1).compare(b.0 * a.1))
  let l = slopes[(slopes.length() - 1) / 2]
  let r = slopes[slopes.length() / 2]
  // p/q is the average of the two middle ratios. Scaled intercepts
  // are below 2^34, so Double stores them and their half-integer median exactly.
  let p = (l.0 * r.1 + r.0 * l.1).to_double()
  let q = (2 * l.1 * r.1).to_double()
  let levels = Array::makei(accepted, i => {
    delays[i].to_double() * q - indices[i].to_double() * p
  })
  let center = median(levels.copy())
  let slope = p / q / window.to_double()
  let origin = a0.to_double() + (window - 1).to_double() / 2.0
  let offset = baseline.to_double() + center / q - origin * slope
  let errors = []
  let good = []
  let good_delays = []
  let mut max_error = 0.0
  for i in 0..<accepted {
    let residual = (levels[i] - center).abs()
    let error = residual / q
    errors.push(error)
    max_error = if error > max_error { error } else { max_error }
    if residual <= q {
      good.push(indices[i])
      good_delays.push(delays[i])
    } else {
      outlier_windows.push(indices[i])
    }
  }
  let inliers = good.length()
  if inliers * 2 <= windows || inliers * 3 < accepted * 2 {
    return None
  }
  // For a candidate slope, each inlier allows an intercept interval
  // [delay - slope * index - 1, delay - slope * index + 1]. All intersect
  // iff every pair overlaps. Work in samples/window until the final scale.
  let mut lower = -window.to_double()
  let mut upper = window.to_double()
  for j in 1..<inliers {
    for i in 0..<j {
      let gap = (good[j] - good[i]).to_double()
      let delta = good_delays[j] - good_delays[i]
      let lo = (delta - 2).to_double() / gap
      let hi = (delta + 2).to_double() / gap
      if lo > lower {
        lower = lo
      }
      if hi < upper {
        upper = hi
      }
    }
  }
  let first = good[0]
  let last = good[inliers - 1]
  let ppm = slope * 1000000.0
  Some({
    spans: aligned_spans(
      good,
      origin,
      window,
      offset,
      1.0 + ppm / 1000000.0,
      b.length(),
    ),
    skipped_windows,
    outlier_windows,
    median_error: median(errors),
    first_center: origin + (first * window).to_double(),
    last_center: origin + (last * window).to_double(),
    inlier_span: (last - first) * window,
    max_error,
    span: (indices[accepted - 1] - indices[0]) * window,
    ppm,
    min_ppm: lower / window.to_double() * 1000000.0,
    max_ppm: upper / window.to_double() * 1000000.0,
    offset,
    accepted,
    inliers,
    windows,
  })
}

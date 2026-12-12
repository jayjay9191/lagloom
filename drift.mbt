///|
/// Fit a clock trend over non-overlapping windows. Positive ppm means B falls
/// further behind over time. None when there are too few consistent windows.
#derive(ToJson, Debug)
pub struct Trend {
  median_error : Double
  skipped_windows : Array[Int32]
  outlier_windows : Array[Int32]
  inlier_span : Int32
  max_error : Double
  span : Int32
  ppm : Double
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
  let xs = []
  let ys = []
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
      xs.push(start.to_double() + (window - 1).to_double() / 2.0)
      ys.push((r.lag + baseline).to_double())
      indices.push(i)
    } else {
      skipped_windows.push(i)
    }
  }
  let accepted = xs.length()
  if accepted < 4 || accepted * 2 <= windows {
    return None
  }
  let slopes = []
  for j in 1..<accepted {
    for i in 0..<j {
      slopes.push((ys[j] - ys[i]) / (xs[j] - xs[i]))
    }
  }
  let slope = median(slopes)
  let offset = median(Array::makei(accepted, i => ys[i] - xs[i] * slope))
  let errors = []
  let mut first = 0.0
  let mut last = 0.0
  let mut max_error = 0.0
  let mut inliers = 0
  for i in 0..<accepted {
    let error = (ys[i] - offset - slope * xs[i]).abs()
    errors.push(error)
    max_error = if error > max_error { error } else { max_error }
    if error <= 1.0 {
      if inliers == 0 {
        first = xs[i]
      }
      last = xs[i]
      inliers += 1
    } else {
      outlier_windows.push(indices[i])
    }
  }
  if inliers * 2 <= windows || inliers * 3 < accepted * 2 {
    return None
  }
  Some({
    skipped_windows,
    outlier_windows,
    median_error: median(errors),
    inlier_span: (last - first).to_int(),
    max_error,
    span: (xs[accepted - 1] - xs[0]).to_int(),
    ppm: slope * 1000000.0,
    offset,
    accepted,
    inliers,
    windows,
  })
}

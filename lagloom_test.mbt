///|
fn noise(n : Int32, seed : Int32) -> Array[Double] {
  let mut x = seed
  Array::makei(n, _ => {
    x = x * 48271 % 32749
    x.to_double() / 16374.0 - 1.0
  })
}

///|
test "lag direction, offset, gain and inverted polarity on unequal shift signs" {
  let a = noise(503, 19)
  let hiss = noise(503, 97)
  for shift in [-90, -7, 0, 1, 87] {
    let b = Array::makei(503, i => {
      let j = i - shift
      1.5 + 0.05 * hiss[i] - (if j < 0 || j >= 503 { 0.0 } else { 0.45 * a[j] })
    })
    let result = @lagloom.estimate(a, b, 90).unwrap()
    assert_eq(result.lag, shift)
    assert_eq(result.overlap, 503 - shift.abs())
    assert_true(result.rho < -0.95 && result.reliable)
    assert_eq(@lagloom.estimate(b, a, 90).unwrap().lag, -shift)
  }
}

///|
test "silence, DC, tiny inputs, invalid ranges, and non-finite input" {
  let a = noise(32, 31)
  for b in [Array::make(32, 1.0), Array::make(32, 0.0), noise(31, 19)] {
    assert_true(@lagloom.estimate(a, b, 8) is None)
  }
  assert_true(@lagloom.estimate(a, a, 17) is None)
  assert_true(@lagloom.estimate(a, a, -1) is None)
  assert_true(@lagloom.estimate([0.0], [0.0], 0) is None)
  a[4] = 0.0 / 0.0
  assert_true(@lagloom.estimate(a, a, 0) is None)
}

///|
test "a repeated waveform must not suggest automatic alignment" {
  let a = Array::makei(512, i => (i % 16).to_double())
  let r = @lagloom.estimate(a, a, 64).unwrap()
  assert_true(!r.reliable && r.rival > 0.99)
}

///|
test "quiet tracks, zero range and unrelated tracks" {
  let a = noise(512, 42)
  let b = a.map(v => v * 1.0e-150)
  assert_true(@lagloom.estimate(a, b, 0).unwrap().reliable)
  assert_true(!@lagloom.estimate(a, noise(512, 111), 128).unwrap().reliable)
}

///|
test "half-window boundary and shifts outside the search range" {
  let a = noise(512, 3)
  let b = Array::makei(512, i => if i < 256 { 0.0 } else { a[i - 256] })
  assert_eq(@lagloom.estimate(a, b, 256).unwrap().lag, 256)
  assert_true(!@lagloom.estimate(a, b, 100).unwrap().reliable)
}

///|
test "fit drift despite a silent window and a misplaced clip" {
  let a = noise(9 * 1024, 37)
  let b = Array::makei(a.length(), i => {
    let block = i / 1024
    let delay = if block == 3 { 80 } else { 12 + block }
    if block == 5 || i < delay {
      0.0
    } else {
      a[i - delay]
    }
  })
  let r = @lagloom.trend(a, b, 1024, 96).unwrap()
  assert_eq(r.inliers, 7)
  assert_eq(r.accepted, 8)
  assert_eq(r.span, 8192)
  assert_true(r.median_error < 1.0e-9)
  assert_true((r.ppm - 976.5625).abs() < 1.0e-6)
  assert_true(@lagloom.trend(a, b, 0, 10) is None)
  assert_true(@lagloom.trend(a, b, 4096, 10) is None)
  assert_true(@lagloom.trend(a, Array::make(a.length(), 0.0), 1024, 10) is None)
}

///|
test "a drift search cannot infer zero drift without a lag range" {
  let a = noise(512, 12)
  assert_true(@lagloom.trend(a, a, 64, 0) is None)
}

///|
test "fractional lag is signed, symmetric and stays in the search window" {
  let a = noise(1024, 12)
  let b = Array::makei(1024, i => {
    if i < 4 {
      0.0
    } else {
      -0.75 * a[i - 3] - 0.25 * a[i - 4]
    }
  })
  let x = @lagloom.estimate(a, b, 64).unwrap()
  let y = @lagloom.estimate(b, a, 64).unwrap()
  assert_true(x.fractional > 3.0 && x.fractional <= 3.5)
  assert_true((x.fractional + y.fractional).abs() < 1.0e-8)
  assert_eq(@lagloom.estimate(a, b, 3).unwrap().fractional, 3.0)
}

///|
test "a neighbouring equal peak is ambiguous even in a short range" {
  let a = Array::makei(256, i => if i % 2 == 0 { 1.0 } else { -1.0 })
  for limit in [1, 2] {
    let r = @lagloom.estimate(a, a, limit).unwrap()
    assert_true(!r.reliable && r.rival > 0.999)
  }
}

///|
test "a high-confidence but misplaced endpoint must not widen the fitted baseline" {
  let a = noise(8 * 512, 7)
  let b = Array::makei(a.length(), i => {
    let k = i / 512
    let shift = if k == 0 || k == 7 { 45 } else { 4 }
    if i % 512 < shift {
      0.0
    } else {
      a[i - shift]
    }
  })
  let r = @lagloom.trend(a, b, 512, 80).unwrap()
  assert_eq(r.outlier_windows, [0, 7])
  assert_eq(r.skipped_windows, [])
  assert_eq(r.inliers, 6)
  assert_eq(r.span, 7 * 512)
  assert_eq(r.inlier_span, 5 * 512)
  assert_eq(r.first_center, 767.5)
  assert_eq(r.last_center, 3327.5)
  assert_eq(r.max_error, 41.0)
}

///|
test "large signed delays use overlap windows in the original reference frame" {
  let a = noise(24576, 31)
  for delay in [-864, 864] {
    let b = Array::makei(a.length(), i => {
      let j = i - delay
      if j < 0 || j >= a.length() {
        0.0
      } else {
        -a[j]
      }
    })
    assert_true(@lagloom.trend(a, b, 2048, 256) is None)
    let f = @lagloom.trend(a, b, 2048, 256, baseline=delay + 11).unwrap()
    assert_eq(f.offset, delay.to_double())
    assert_eq(f.ppm, 0.0)
    assert_eq(f.inliers, 11)
    let crop = if delay < 0 { -(delay + 11) } else { 0 }
    assert_eq(f.first_center, crop.to_double() + 1023.5)
    assert_eq(f.last_center, f.first_center + 20480.0)
  }
  for d in [2147483647, -2147483648, 24576, -24575] {
    assert_true(@lagloom.trend(a, a, 2048, 256, baseline=d) is None)
  }
}

///|
test "quiet echoes can be just as correlated as the loud first clip" {
  let clip = noise(512, 19)
  for gain in [0.04, -0.04] {
    let a = clip + clip.map(x => x * gain) + clip.map(x => x * gain * gain)
    let b = a.map(x => 0.2 - 0.6 * x)
    let r = @lagloom.estimate(a, b, 600).unwrap()
    assert_eq(r.lag, 0)
    assert_true(!r.reliable && r.rival > 0.99999)
    assert_true(r.rival_lag is Some(d) && d.abs() == 512)
    let narrow = @lagloom.estimate(a, b, 511).unwrap()
    assert_true(!narrow.reliable)
    assert_true(narrow.outside_lag is Some(d) && d.abs() == 512)
  }
}

///|
test "a restricted lag search must not promote leakage over the main signal" {
  let a = noise(4096, 19)
  for delay in [-320, 320] {
    let b = Array::makei(a.length(), i => {
      let j = i - delay
      0.85 * a[i] + (if j < 0 || j >= a.length() { 0.0 } else { a[j] })
    })
    let r = @lagloom.estimate(a, b, 256).unwrap()
    assert_eq(r.lag, 0)
    assert_true(r.peak > 1.5 * r.runner && r.rho > 0.6)
    assert_eq(r.outside_lag, Some(delay))
    assert_true(!r.reliable)
    let wide = @lagloom.estimate(a, b, 320).unwrap()
    assert_eq(wide.lag, delay)
    assert_true(wide.outside_lag is None)
  }
}

///|
test "short recording entirely after the old common prefix, both directions" {
  let a = noise(4096, 19)
  let b = Array::make(4800, 0.0) + a
  assert_true(@lagloom.estimate(a, b, 2048) is None)
  for (x, y, d) in [(a, b, 4800), (b, a, -4800)] {
    let r = @lagloom.estimate_clip(x, y, 5000).unwrap()
    assert_eq(r.lag, d)
    assert_eq(r.overlap, a.length())
    assert_true(r.reliable && r.rho > 0.9999)
    let narrow = @lagloom.estimate_clip(x, y, 2048).unwrap()
    assert_eq(narrow.outside_lag, Some(d))
    assert_true(!narrow.reliable)
    assert_true(@lagloom.estimate_clip(x, y, 6849) is None)
    let fit = @lagloom.trend(x, y, 512, 64, baseline=d).unwrap()
    assert_eq(fit.windows, 8)
    assert_eq(fit.offset, d.to_double())
    let x = fit.first_center + 1024.0
    assert_eq(fit.to_b(x), Some(x + d.to_double()))
    assert_eq(fit.to_a(x + d.to_double()), Some(x))
    assert_eq(fit.ppm, 0.0)
  }
  assert_true(@lagloom.trend(a, b, 512, 64, baseline=8896) is None)
  assert_true(@lagloom.trend(b, a, 512, 64, baseline=4096) is None)
}

///|
test "odd clip at the final legal half-overlap" {
  let a = noise(257, 91)
  let b = Array::make(500, 0.0) + a[:129].to_owned()
  for (x, y, d) in [(a, b, 500), (b, a, -500)] {
    let r = @lagloom.estimate_clip(x, y, 500).unwrap()
    assert_eq(r.lag, d)
    assert_eq(r.overlap, 129)
    assert_eq(r.fractional, d.to_double())
    assert_true(@lagloom.estimate_clip(x, y, 501) is None)
  }
}

///|
test "a residual of exactly one sample counts toward the consensus" {
  let a = noise(5 * 512, 7)
  let delays = [1, 3, 2, 0, 0]
  let b = Array::makei(a.length(), i => {
    let delay = delays[i / 512]
    if i % 512 < delay {
      0.0
    } else {
      a[i - delay]
    }
  })
  let fit = @lagloom.trend(a, b, 512, 50).unwrap()
  // The median delay slope is -2/3 sample per window. The five
  // absolute residuals are 5/3, 1, 2/3, 2/3 and 0.
  assert_eq(fit.outlier_windows, [0])
  assert_eq(fit.inliers, 4)
  assert_eq(fit.inlier_span, 3 * 512)
  assert_eq(fit.spans.length(), 1)
  let span = fit.spans[0]
  assert_true(fit.to_b(span.a_start - 1.0) is None)
  assert_true(fit.to_a(span.b_end + 1.0) is None)
  for x in [span.a_start, 1500.25, span.a_end] {
    let y = fit.to_b(x).unwrap()
    assert_true((fit.to_a(y).unwrap() - x).abs() < 1.0e-9)
  }
  assert_true(fit.to_b(0.0 / 0.0) is None)
  assert_true(fit.to_a(1.0 / 0.0) is None)
}

///|
test "a silent overlap cannot have perfect correlation" {
  let a = Array::make(63, 0.0)
  let b = Array::make(63, 0.0)
  a[62] = 1.0
  b[0] = 1.0
  let r = @lagloom.estimate(a, b, 31).unwrap()
  assert_true(r.lag > 0)
  assert_eq(r.rho, 0.0)
  assert_true(!r.reliable)
}

///|
test "resample a synchronous channel, reject missing taps and preserve DC" {
  let a = noise(512 * 7, 3)
  let b = Array::makei(a.length(), i => {
    let delay = 6 + i / 512
    if i % 512 < delay {
      0.0
    } else {
      a[i - delay]
    }
  })
  let fit = @lagloom.trend(a, b, 512, 50).unwrap()
  let part = fit.spans[0]
  assert_true(part.clip_count > 0)
  assert_eq(
    fit.align(b, part.clip_start, part.clip_count).unwrap().length(),
    part.clip_count,
  )
  let channel = Array::make(b.length(), 0.75)
  let samples = fit.align(channel, 750, 1000).unwrap()
  assert_eq(samples.length(), 1000)
  for value in samples {
    assert_true((value - 0.75).abs() < 1.0e-12)
  }
  // A finite output can have a non-representable unnormalized sum.
  for level in [1.0e308, -1.0e308, 1.0e-310, 0.0] {
    let dc = Array::make(b.length(), level)
    for v in fit.align(dc, 750, 1000).unwrap() {
      assert_eq(v, level)
    }
  }
  channel[800] = 0.0 / 0.0
  assert_true(fit.align(channel, 750, 1000) is None)
  assert_true(fit.align(b, 256, 1) is None)
  assert_true(fit.align(b, 256, 0) is None)
  assert_true(fit.align(b, 2147483647, 32) is None)
  assert_true(fit.align([], 512, 128) is None)
}

///|
test "a one-sample tolerance includes both endpoints and an uncertain sign" {
  let a = noise(5 * 512, 7)
  for sign in [1, -1] {
    for delta in [2, 3] {
      let b = Array::makei(a.length(), i => {
        let lag = sign * ((i / 512 * delta + 2) / 4)
        let k = i - lag
        if k >= 0 && k < a.length() {
          a[k]
        } else {
          0.0
        }
      })
      let fit = @lagloom.trend(a, b, 512, 16).unwrap()
      assert_eq(fit.inliers, 5)
      assert_true(fit.min_ppm <= fit.ppm && fit.ppm <= fit.max_ppm)
      let bound = if sign > 0 { fit.min_ppm } else { -fit.max_ppm }
      assert_eq(bound, (delta - 2).to_double() * 1000000.0 / 2048.0)
    }
  }
}

///|
test "competing lines can include zero or straddle it without allowing zero" {
  let a = noise(6 * 512, 17)
  for
    (steps, fixed, verdict) in [
      ([0, 1, 0, 2, 0, 3], 5, "static_possible"),
      ([0, 0, 4, 5, 2, 3], 3, "ambiguous"),
      ([0, 1, 2, 3, 4, 5], 3, "positive"),
      ([5, 4, 3, 2, 1, 0], 3, "negative"),
    ] {
    let b = Array::makei(a.length(), i => {
      let k = i - steps[i / 512]
      if k < 0 {
        0.0
      } else {
        a[k]
      }
    })
    let fit = @lagloom.trend(a, b, 512, 32).unwrap()
    assert_eq(fit.direction, verdict)
    assert_eq(fit.static_inliers, fixed)
    if verdict == "ambiguous" {
      assert_eq(fit.inliers, 4)
      assert_true(fit.min_ppm > 0.0)
      assert_eq(fit.consensus_min_ppm, -1000000.0 / 512.0)
      assert_eq(fit.consensus_max_ppm, 2000000.0 / 512.0)
    }
  }
}

///|
test "a noisy second playback just beyond the limit still competes" {
  let a = noise(1024, 9)
  let hiss = noise(1024, 77)
  let b = a +
    Array::make(48, 0.0) +
    Array::makei(1024, i => -0.08 * (a[i] + 0.1 * hiss[i]))
  for (x, y, d) in [(a, b, 1072), (b, a, -1072)] {
    let narrow = @lagloom.estimate_clip(x, y, 1071).unwrap()
    let wide = @lagloom.estimate_clip(x, y, 1072).unwrap()
    assert_eq(narrow.outside_lag, Some(d))
    assert_eq(wide.rival_lag, Some(d))
    assert_true(!narrow.reliable && !wide.reliable)
  }
}

///|
test "a periodic offset is not a unique alignment" {
  let a = Array::makei(256, i => ((i * i * 17 + i * 7) % 101).to_double())
  let b = Array::makei(256, i => if i < 19 { 0.0 } else { -a[i - 19] * 0.4 })
  let r = @lagloom.estimate(a, b, 60).unwrap()
  assert_eq(r.lag, 19)
  assert_true(!r.reliable)
}

///|
test "closed fit endpoints at sample zero and the last sample survive" {
  let a = noise(5 * 95, 81)
  for shifts in [[39, 41, 43, 45, 47], [-47, -43, -39, -35, -31]] {
    let b = Array::makei(a.length(), i => {
      let k = i % 95 - shifts[i / 95]
      if k >= 0 && k < 95 {
        a[i / 95 * 95 + k]
      } else {
        0.0
      }
    })
    let fit = @lagloom.trend(a, b, 95, 47).unwrap()
    assert_eq(fit.spans.length(), 1)
    let span = fit.spans[0]
    assert_eq(span.b_start, (47 + shifts[0]).to_double())
    assert_eq(span.b_end, (427 + shifts[4]).to_double())
    for (x, y) in [(span.a_start, span.b_start), (span.a_end, span.b_end)] {
      assert_eq(fit.to_b(x), Some(y))
      assert_eq(fit.to_a(y), Some(x))
    }
    assert_true(fit.align(b, 95, 8) is Some(_))
  }
}

///|
test "an exact interior translation near the edge uses a single tap" {
  let a = noise(5 * 127, 51)
  let steps = [0, -5, -10, -16, -21]
  let b = Array::makei(a.length(), i => {
    let j = i % 127 - steps[i / 127]
    if j < 127 {
      a[i / 127 * 127 + j]
    } else {
      0.0
    }
  })
  let fit = @lagloom.trend(a, b, 127, 63).unwrap()
  assert_eq(fit.to_b(67.0), Some(67.0))
  assert_eq(fit.to_a(67.0), Some(67.0))
  assert_eq(fit.align(b, 67, 1), Some([b[67]]))
  // Next sample needs interpolation that would cross the span boundary.
  assert_true(fit.align(b, 68, 1) is None)
}

///|
test "a loud opening edit cannot authorize a whole-track shift" {
  let a = noise(6 * 2048, 101)
  for i in 0..<2048 {
    a[i] *= 8.0
  }
  for
    (intro, rest, first, expected) in [
      (200, 200, 1, "shift"),
      (200, 199, 1, "shift"),
      (200, 198, 1, "offset_conflict"),
      (200, -80, 1, "offset_conflict"),
      (-80, 200, 1, "offset_conflict"),
      (200, -80, 3, "inconsistent"),
    ] {
    let b = Array::makei(a.length(), i => {
      let k = i - (if i < first * 2048 { intro } else { rest })
      if k < 0 || k >= a.length() {
        0.0
      } else {
        a[k]
      }
    })
    let r = @lagloom.review(a, b, 4000).unwrap()
    assert_eq(r.result.lag, intro)
    assert_true(r.result.reliable)
    assert_eq(r.windows, 6)
    assert_eq(r.advice, expected)
  }
}

///|
test "a fixed shift has to satisfy every closed window interval" {
  let a = noise(9 * 512, 13)
  for
    (steps, possible) in [
      ([1, 0, 0, 0, 0, -1, 0, 0, 0], Some((0, 0))),
      ([1, 0, 0, 0, 0, 0, 0, 0, 0], Some((0, 1))),
      ([5, 0, 0, 0, 0, 0, 0, 0, 0], None),
    ] {
    let b = Array::makei(a.length(), i => {
      let k = i - steps[i / 512]
      if k < 0 {
        0.0
      } else {
        a[k]
      }
    })
    let fit = @lagloom.trend(a, b, 512, 16).unwrap()
    assert_eq(fit.ppm, 0.0)
    assert_true(fit.shift_range == possible)
  }
}

///|
test "an edit outside the local search cannot disappear as a skipped window" {
  let a = noise(6 * 2048, 701)
  for i in 0..<(4 * 2048) {
    a[i] *= 4.0
  }
  for d in [256, 257, -256, -257, 400] {
    let b = Array::makei(a.length(), i => {
      let k = i - (if i < 4 * 2048 { 100 } else { d })
      if k < 0 || k >= a.length() {
        0.0
      } else {
        a[k]
      }
    })
    let r = @lagloom.review(a, b, 4000).unwrap()
    assert_eq(r.result.lag, 100)
    assert_true(r.result.reliable)
    assert_false(r.advice == "shift")
  }
}

///|
test "a conflicting edit need not start at a multiple of the window size" {
  for (extra, at) in [(0, 3 * 2048 + 1024), (1536, 6 * 2048 + 1536)] {
    let a = noise(7 * 2048 + extra, 623)
    for i in 0..<2048 {
      a[i] *= 4.0
    }
    for late in [100, -80] {
      let b = Array::makei(a.length(), i => {
        let k = i - (if i >= at && i < at + 2048 { late } else { 100 })
        if k < 0 || k >= a.length() {
          0.0
        } else {
          a[k]
        }
      })
      let check = @lagloom.review(a, b, 4000).unwrap()
      assert_eq(check.result.lag, 100)
      assert_eq(check.advice == "shift", late == 100)
      if late != 100 && check.advice == "window_conflict" {
        let c = check.conflict.unwrap()
        assert_eq(c.lag, late)
        assert_true(c.start_a >= 0 && c.start_a + 2048 <= a.length())
      }
    }
  }
}

///|
test "lack of drift evidence must not hide a conflicting short tail" {
  for n in [4096, 6144, 8192, 10239, 10240] {
    let a = noise(n, 321)
    for i in 0..<(n - 2048) {
      a[i] *= 8.0
    }
    for tail in [100, -80] {
      let b = Array::makei(n, i => {
        let j = i - (if i < n - 2048 { 100 } else { tail })
        if j < 0 || j >= n {
          0.0
        } else {
          a[j]
        }
      })
      let r = @lagloom.review(a, b, 1024).unwrap()
      assert_eq(r.result.lag, 100)
      assert_eq(r.advice == "shift", tail == 100)
      if tail == -80 && n < 10240 {
        assert_true(r.trend is None)
        assert_eq(r.advice, "window_conflict")
        assert_eq(r.conflict.unwrap().lag, tail)
      }
    }
  }
  let brief = noise(2047, 77)
  assert_eq(@lagloom.review(brief, brief, 128).unwrap().advice, "shift")
}

///|
test "a complete conflicting edit can lie beyond both search radii" {
  let a = noise(16384, 116)
  for i in 0..<2048 {
    a[i] *= 5.0
  }
  for base in [100, 350] {
    for extra in [0, 1, 1024, 1025, 2048, 4096, 4097, 10240] {
      let b = Array::makei(a.length(), i => {
        let j = i - base - (if i >= 12288 { extra } else { 0 })
        if j < 0 {
          0.0
        } else {
          a[j]
        }
      })
      if base == 350 && extra == 10240 {
        for gain in [1.0e-100, 1.0e100] {
          let t = @lagloom.review(
            a.map(v => v * gain),
            b.map(v => v * gain),
            6000,
          ).unwrap()
          assert_eq(t.advice, "window_conflict")
          assert_eq(t.conflict.unwrap().lag, base + extra)
        }
      }
      for (x, y, sign) in [(a, b, 1), (b, a, -1)] {
        let r = @lagloom.review(x, y, 6000).unwrap()
        assert_eq(r.result.lag, sign * base)
        if extra <= 1 {
          assert_eq(r.advice, "shift")
        } else {
          assert_eq(r.advice, "window_conflict")
          assert_eq(r.conflict.unwrap().lag, sign * (base + extra))
        }
      }
    }
  }
}

///|
test "another PHAT peak can mask a shorter verified edit" {
  let mut seed = 38
  let a = Array::makei(24576, _ => {
    seed = (seed * 1664525 + 1013904223) & 0x7fffffff
    seed.to_double() / 1073741824.0 - 1.0
  })
  for edit in [false, true] {
    let b = Array::makei(a.length(), i => {
      if i >= 12288 && i < 16384 {
        a[i] + a[i - 5400]
      } else if edit && i >= 20480 && i < 22528 {
        a[i - 9216]
      } else {
        a[i]
      }
    })
    for (x, y, sign) in [(a, b, 1), (b, a, -1)] {
      let t = @lagloom.review(x, y, 8000).unwrap()
      assert_eq(t.result.lag, 0)
      if edit {
        assert_eq(t.advice, "window_conflict")
        let c = t.conflict.unwrap()
        assert_eq(c.lag, sign * 9216)
        assert_eq(c.start_a, if sign > 0 { 11264 } else { 20480 })
        assert_true(!c.reliable)
      } else {
        assert_eq(t.advice, "shift")
      }
    }
  }
}

///|
test "distant edits report a full matching block or two certified short halves" {
  let mut seed = 38
  let a = Array::makei(24576, _ => {
    seed = (seed * 1664525 + 1013904223) & 0x7fffffff
    seed.to_double() / 1073741824.0 - 1.0
  })
  for
    (width, delay) in [
      (64, 9216),
      (192, 9216),
      (1024, 9216),
      (2048, 1025),
      (2048, 4096),
      (2048, 9216),
    ] {
    let start = if delay == 1025 { 20864 } else { 20867 }
    let b = Array::makei(a.length(), i => {
      if i >= start && i < start + width {
        -2.0 * a[i - delay] + 0.35
      } else {
        a[i]
      }
    })
    for (x, y, sign) in [(a, b, 1), (b, a, -1)] {
      let r = @lagloom.review(x, y, 8000).unwrap()
      assert_eq(r.result.lag, 0)
      if width == 2048 {
        assert_eq(r.advice, "window_conflict")
        let c = r.conflict.unwrap()
        assert_eq(c.lag, sign * delay)
        assert_eq(c.start_a, if sign > 0 { start - delay } else { start })
      } else if width == 1024 || width == 192 {
        assert_eq(r.advice, "window_conflict")
        let c = r.conflict.unwrap()
        assert_eq(c.lag, sign * delay)
        let y0 = if sign > 0 { c.start_a + c.lag } else { c.start_a }
        assert_true(
          y0 >= start &&
          y0 + (if width == 192 { 128 } else { 384 }) <= start + width,
        )
      } else {
        assert_true(r.conflict is None)
      }
    }
  }
}

///|
test "a plausible local alignment must not mask a stronger distant copy" {
  let mut seed = 1213
  let src = Array::makei(32768, _ => {
    seed = (seed * 1664525 + 1013904223) & 0x7fffffff
    seed.to_double() / 1073741824.0 - 1.0
  })
  for offset in [0, 387] {
    let a = src.copy()
    for i in 0..<2048 {
      a[12288 + offset + i] = 0.7 * src[3072 + offset + i] +
        0.714 * src[12288 + offset + i]
    }
    let b = a.copy()
    for i in 0..<2048 {
      b[12288 + offset + i] = src[3072 + offset + i]
    }
    // An unchanged repeated passage alone must not veto a correct alignment.
    assert_eq(@lagloom.review(b, b, 256).unwrap().advice, "shift")
    for (x, y, sign) in [(a, b, 1), (b, a, -1)] {
      let r = @lagloom.review(x, y, 256).unwrap()
      assert_eq(r.result.lag, 0)
      assert_eq(r.advice, "window_conflict")
      let c = r.conflict.unwrap()
      assert_eq(c.lag, sign * 9216)
      assert_eq(c.start_a, offset + (if sign > 0 { 3072 } else { 12288 }))
    }
  }
}

///|
test "short echo masks an off-grid replacement in either direction" {
  let mut seed = 1215
  let a = Array::makei(16384, _ => {
    seed = (seed * 1664525 + 1013904223) & 0x7fffffff
    seed.to_double() / 1073741824.0 - 1.0
  })
  let delay = 1024
  for i in delay..<a.length() {
    a[i] += 0.76 * a[i - delay]
  }
  let b = a.copy()
  let start = 8704
  for i in start..<(start + 2048) {
    b[i] = a[i - delay]
  }
  assert_eq(@lagloom.review(a, a, 256).unwrap().advice, "shift")
  for (x, y, sign) in [(a, b, 1), (b, a, -1)] {
    let r = @lagloom.review(x, y, 256).unwrap()
    assert_eq(r.result.lag, 0)
    assert_eq(r.advice, "window_conflict")
    let c = r.conflict.unwrap()
    assert_eq(c.lag, sign * delay)
    assert_eq(c.start_a, if sign > 0 { start - delay } else { start })
  }
}

///|
test "quiet off-grid splice needs a displaced match in either direction" {
  let mut seed = 1217
  let a = Array::makei(16384, _ => {
    seed = (seed * 1664525 + 1013904223) & 0x7fffffff
    seed.to_double() / 1073741824.0 - 1.0
  })
  let start = 8704
  for (gain, delay) in [(0.01, 3072), (-0.03, 4096), (0.01, 0), (0.0, 0)] {
    let b = a.copy()
    for i in start..<(start + 2048) {
      b[i] = gain * a[i - delay]
    }
    for (x, y, sign) in [(a, b, 1), (b, a, -1)] {
      let r = @lagloom.review(x, y, 256).unwrap()
      if delay == 0 {
        assert_eq(r.advice, "shift")
      } else {
        assert_eq(r.advice, "window_conflict")
        let c = r.conflict.unwrap()
        assert_eq(c.lag, sign * delay)
        assert_eq(c.start_a, if sign > 0 { start - delay } else { start })
      }
    }
  }
}

///|
test "quiet splice beyond local radius retains exact lag" {
  let mut seed = 91217
  let a = Array::makei(16384, _ => {
    seed = (seed * 1664525 + 1013904223) & 0x7fffffff
    seed.to_double() / 1073741824.0 - 1.0
  })
  for
    (start, delay) in [
      (8704, 4097),
      (8704, 8704),
      (8192, 6144),
      (0, -8192),
      (14336, 8192),
      (1, -4097),
      (14335, 4097),
    ] {
    let b = a.copy()
    for i in start..<(start + 2048) {
      b[i] = -0.01 * a[i - delay]
    }
    for (x, y, sign) in [(a, b, 1), (b, a, -1)] {
      let r = @lagloom.review(x, y, 256).unwrap()
      assert_eq(r.advice, "window_conflict")
      let c = r.conflict.unwrap()
      assert_eq(c.lag, sign * delay)
      assert_eq(c.start_a, if sign > 0 { start - delay } else { start })
    }
  }
}

///|
test "quiet replacement after unrelated troughs is not lost to the FFT cap" {
  let mut seed = 91218
  let a = Array::makei(32768, _ => {
    seed = (seed * 1664525 + 1013904223) & 0x7fffffff
    seed.to_double() / 1073741824.0 - 1.0
  })
  // A flat center gives hundreds of identical slope signatures.
  for i in (4608 + 900)..<(4608 + 1150) {
    a[i] = 0.0
  }
  let b = a.copy()
  for x in [2560, 6656, 10752] {
    for i in x..<(x + 2048) {
      seed = (seed * 1664525 + 1013904223) & 0x7fffffff
      b[i] = 0.01 * (seed.to_double() / 1073741824.0 - 1.0)
    }
  }
  for delay in [0, 20480] {
    for i in 25088..<27136 {
      b[i] = -0.01 * a[i - delay]
    }
    for (x, y, sign) in [(a, b, 1), (b, a, -1)] {
      let r = @lagloom.review(x, y, 256).unwrap()
      if delay == 0 {
        assert_eq(r.advice, "polarity_conflict")
        assert_eq(r.conflict.unwrap().lag, 0)
      } else {
        assert_eq(r.advice, "window_conflict")
        let c = r.conflict.unwrap()
        assert_true(!c.reliable)
        assert_eq(c.lag, sign * delay)
        assert_eq(c.start_a, if sign > 0 { 4608 } else { 25088 })
      }
    }
  }
}

///|
test "dense anchor collisions do not evict a late inverted replacement" {
  let mut seed = 231219
  let a = Array::makei(32768, _ => {
    seed = (seed * 1664525 + 1013904223) & 0x7fffffff
    seed.to_double() / 1073741824.0 - 1.0
  })
  for k, off in [256, 1017, 1776] {
    for j in 0..<36 {
      for i in 0..<15 {
        a[j * 60 + k * 16 + i] = a[4608 + off + i]
      }
    }
  }
  let b = a.copy()
  for x in [2560, 6656, 10752] {
    for i in x..<(x + 2048) {
      seed = (seed * 1664525 + 1013904223) & 0x7fffffff
      b[i] = 0.01 * (seed.to_double() / 1073741824.0 - 1.0)
    }
  }
  for delay in [0, 20480] {
    for i in 25088..<27136 {
      b[i] = -0.01 * a[i - delay]
    }
    for (x, y, sign) in [(a, b, 1), (b, a, -1)] {
      let r = @lagloom.review(x, y, 256).unwrap()
      if delay == 0 {
        assert_eq(r.advice, "polarity_conflict")
        assert_eq(r.conflict.unwrap().lag, 0)
      } else {
        assert_eq(r.advice, "window_conflict")
        let c = r.conflict.unwrap()
        assert_eq(c.lag, sign * delay)
        assert_true(!c.reliable)
      }
    }
  }
}

///|
test "alternating decoys saturate full slope hashes before the real splice" {
  for period in [2, 3, 4, 5, -3] {
    let mut seed = 5
    fn sample() -> Double {
      seed = (seed * 1664525 + 1013904223) & 0x7fffffff
      seed.to_double() / 2147483648.0
    }
    let a = Array::makei(32768, _ => sample() * 2.0 - 1.0)
    for (x, size) in [(0, 2220), (4608, 2048)] {
      for i in 0..<size {
        a[x + i] = if period == 2 {
          (if i % 2 == 0 { 1.0 } else { -1.0 }) * (0.001 + sample())
        } else if period == -3 {
          [-0.8, -0.25, 0.8][i % 3] + 0.15 * sample()
        } else {
          ((i % period).to_double() + 0.85 * sample()) / period.to_double() -
          0.5
        }
      }
    }
    let b = a.copy()
    for x in [2560, 6656, 10752] {
      for i in x..<(x + 2048) {
        b[i] = 0.01 * (sample() * 2.0 - 1.0)
      }
    }
    for delay in [0, 20480] {
      for i in 25088..<27136 {
        b[i] = -0.01 * a[i - delay]
      }
      for (u, v, sign) in [(a, b, 1), (b, a, -1)] {
        let r = @lagloom.review(u, v, 256).unwrap()
        if delay == 0 {
          assert_eq(r.advice, "polarity_conflict")
          assert_eq(r.conflict.unwrap().lag, 0)
        } else {
          assert_eq(r.advice, "window_conflict")
          assert_eq(r.conflict.unwrap().lag, sign * delay)
        }
      }
    }
  }
}

///|
test "impulses across all fixed anchors do not hide a quiet splice" {
  check_quiet_splice(false)
}

///|
test "step magnitudes distinguish repeating ramps with damaged anchors" {
  check_quiet_splice(true)
}

///|
test "level changes distinguish ramps with identical step directions" {
  check_quiet_splice(true, levels=true)
}

///|
fn check_quiet_splice(ramp : Bool, levels~ : Bool = false) -> Unit raise {
  let mut seed = 281
  fn sample() -> Double {
    seed = (seed * 1664525 + 1013904223) & 0x7fffffff
    seed.to_double() / 1073741824.0 - 1.0
  }
  let a = Array::makei(32768, _ => sample())
  if ramp {
    let mut level = 0.0
    for i in 4608..<6656 {
      if !levels || i % 8 == 0 {
        level = 0.4 * sample()
      }
      a[i] = ((i % 8).to_double() + level) / 4.0 - 1.0
    }
  }
  let b = a.copy()
  for x in [2560, 6656, 10752] {
    for i in x..<(x + 2048) {
      b[i] = 0.01 * sample()
    }
  }
  for delay in [0, 20480] {
    for i in 25088..<27136 {
      b[i] = -0.01 * a[i - delay]
    }
    for off in [256, 512, 768, 1017, 1280, 1536, 1776] {
      b[25089 + off] = 0.04
      b[25088 + off] = 0.04
    }
    for (x, y, sign) in [(a, b, 1), (b, a, -1)] {
      let r = @lagloom.review(x, y, 256).unwrap()
      if delay == 0 {
        assert_eq(r.advice, "polarity_conflict")
        assert_eq(r.conflict.unwrap().lag, 0)
      } else {
        assert_eq(r.advice, "window_conflict")
        assert_eq(r.conflict.unwrap().lag, sign * delay)
      }
    }
  }
}

///|
test "local polarity changes block export at fixed lag, including the tail" {
  let mut seed = 181
  let a = Array::makei(16391, _ => {
    seed = (1664525 * seed + 1013904223) & 0x7fffffff
    seed.to_double() / 1073741824.0 - 1.0
  })
  for lag in [-73, 73] {
    for gain in [-0.5, 0.5] {
      let b = Array::makei(a.length(), i => {
        if i - lag < 0 || i - lag >= a.length() {
          0.0
        } else {
          gain * a[i - lag]
        }
      })
      assert_eq(@lagloom.review(a, b, 256).unwrap().advice, "shift")
      for start in [4187, a.length() - 512 - lag.max(0)] {
        let v = b.copy()
        for i in start..<(start + 512) {
          v[i + lag] = v[i + lag] * 0.01
        }
        assert_eq(@lagloom.review(a, v, 256).unwrap().advice, "shift")
        for i in start..<(start + 512) {
          v[i + lag] = -b[i + lag]
        }
        let r = @lagloom.review(a, v, 256).unwrap()
        assert_eq(r.advice, "polarity_conflict")
        assert_eq(r.conflict.unwrap().lag, lag)
        assert_true(@lagloom.review_wav(a, v, 256, 48000) is None)
      }
    }
  }
}

///|
test "two short blocks confirm local polarity without treating a single spike as a splice" {
  let mut seed = 271
  let a = Array::makei(8192, _ => {
    seed = seed * 48271 % 32749
    seed.to_double() / 16374.0 - 1.0
  })
  for
    (start, width) in [
      (0, 256),
      (2049, 224),
      (2079, 224),
      (4095, 256),
      (7936, 256),
      (7968, 224),
    ] {
    let b = a.copy()
    b[start + 96] = -8.0 * a[start + 96]
    assert_eq(@lagloom.review(a, b, 128).unwrap().advice, "shift")
    for i in start..<(start + width) {
      b[i] = -a[i]
    }
    let r = @lagloom.review(a, b, 128).unwrap()
    assert_eq(r.advice, "polarity_conflict")
    assert_eq(r.conflict.unwrap().lag, 0)
    assert_true(@lagloom.review_wav(a, b, 128, 8000) is None)
  }
}

///|
test "short local delay changes veto shifting and WAV export in both directions" {
  let mut seed = 43
  let a = Array::makei(8192, _ => {
    seed = (seed * 1664525 + 1013904223) & 0x7fffffff
    seed.to_double() / 1073741824.0 - 1.0
  })
  for (start, width) in [(3072, 512), (3090, 512), (3101, 1024)] {
    let b = Array::makei(a.length(), i => {
      if i < 17 {
        0.0
      } else if i >= start && i < start + width {
        a[i - 98]
      } else {
        a[i - 17]
      }
    })
    for (x, y, sign) in [(a, b, 1), (b, a, -1)] {
      let r = @lagloom.review(x, y, 128).unwrap()
      assert_eq(r.result.lag, sign * 17)
      assert_eq(r.advice, "window_conflict")
      assert_eq(r.conflict.unwrap().lag, sign * 98)
      assert_true(@lagloom.review_wav(x, y, 128, 48000) is None)
    }
  }
  let b = a.copy()
  for i in 3072..<3264 {
    b[i] = a[i - 81]
  }
  assert_eq(@lagloom.review(a, b, 128).unwrap().advice, "window_conflict")
  for i in 3072..<3584 {
    b[i] = if i < 3328 { a[i - 81] } else { -a[i - 81] }
  }
  for (x, y) in [(a, b), (b, a)] {
    assert_eq(@lagloom.review(x, y, 128).unwrap().advice, "window_conflict")
    assert_true(@lagloom.review_wav(x, y, 128, 48000) is None)
  }
}

///|
test "silent lead-in cannot exhaust the budget before a distant 512-sample edit" {
  let mut seed = 197
  let a = Array::makei(16384, i => {
    seed = (seed * 1664525 + 1013904223) & 0x7fffffff
    if i < 2048 {
      0.0
    } else {
      seed.to_double() / 1073741824.0 - 1.0
    }
  })
  assert_eq(@lagloom.review(a, a, 128).unwrap().advice, "shift")
  for d in [1025, 9216] {
    let b = a.copy()
    for i in 12293..<12805 {
      b[i] = 0.02 - 0.7 * a[i - d]
    }
    for (x, y, sign) in [(a, b, 1), (b, a, -1)] {
      let r = @lagloom.review(x, y, 128).unwrap()
      assert_eq(r.advice, "window_conflict")
      assert_eq(r.conflict.unwrap().lag, sign * d)
      assert_true(@lagloom.review_wav(x, y, 128, 48000) is None)
    }
  }
}

///|
test "off-grid edits and one reversed slope must not permit WAV export" {
  let mut seed = 772
  let a = Array::makei(8192, _ => {
    seed = (seed * 1664525 + 1013904223) & 0x7fffffff
    seed.to_double() / 1073741824.0 - 1.0
  })
  a[2100] = 0.0001
  a[2101] = -0.0001
  for width in [160, 192] {
    let b = a.copy()
    for i in 4097..<(4097 + width) {
      b[i] = a[i - 2048]
    }
    if width == 160 {
      b[4149] = 0.0002
    }
    for (x, y, d) in [(a, b, 2048), (b, a, -2048)] {
      let r = @lagloom.review(x, y, 128).unwrap()
      assert_eq(r.advice, "window_conflict")
      assert_eq(r.conflict.unwrap().lag, d)
      assert_true(@lagloom.review_wav(x, y, 128, 48000) is None)
    }
  }
}

///|
test "noisy splices veto WAV export only with sustained displaced evidence" {
  let mut seed = 629
  fn sample() -> Double {
    seed = (seed * 1664525 + 1013904223) & 0x7fffffff
    seed.to_double() / 1073741824.0 - 1.0
  }
  let a = Array::makei(8192, _ => sample() * 0.25)
  let noise = Array::makei(8192, _ => sample() * 0.005)
  for (delay, width) in [(97, 0), (97, 512), (3072, 1024)] {
    let b = Array::makei(a.length(), i => {
      let v = if i >= 3500 && i < 3500 + width { a[i - delay] } else { a[i] }
      v + noise[i]
    })
    for (x, y, d) in [(a, b, delay), (b, a, -delay)] {
      let r = @lagloom.review(x, y, 128).unwrap()
      assert_eq(r.result.lag, 0)
      if width == 0 {
        assert_eq(r.advice, "shift")
        assert_true(@lagloom.review_wav(x, y, 128, 8000) is Some(_))
      } else {
        assert_eq(r.advice, "window_conflict")
        assert_eq(r.conflict.unwrap().lag, d)
        assert_true(@lagloom.review_wav(x, y, 128, 8000) is None)
      }
    }
  }
}

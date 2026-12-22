///|
test "FFT forward and inverse on asymmetric complex inputs" {
  for n in [2, 16, 1024, 8192] {
    let x = Array::makei(n, i => (i % 13).to_double())
    let y = Array::makei(n, i => (i % 7).to_double())
    fft(x, y, false)
    fft(x, y, true)
    for i in 0..<n {
      assert_true((x[i] - (i % 13).to_double()).abs() < 1.0e-9)
      assert_true((y[i] - (i % 7).to_double()).abs() < 1.0e-9)
    }
  }
}

///|
test "rounding a long plateau cannot manufacture usable energy" {
  for level in [1.0, -1.0] {
    let a = Array::make(262144, level * (1.0 - 5.0e-12))
    a[0] = level
    assert_true(centered(a, a.length()) is None)
    a[0] = level * 0.99999
    assert_true(centered(a, a.length()) is Some(_))
  }
}

///|
test "packed cross spectrum agrees with separate transforms including DC and Nyquist" {
  for n in [2, 16, 256, 4096, 65536] {
    let mut state = 143
    fn sample() {
      state = state * 1664525 + 1013904223
      state.to_double() / 2147483648.0
    }
    let a = Array::makei(n, _ => sample())
    let b = Array::makei(n, i => if i < n / 2 { sample() } else { 0.0 })
    let r = a.copy()
    let t = b.copy()
    let high = cross_spectrum(r, t)
    let ai = Array::make(n, 0.0)
    let bi = Array::make(n, 0.0)
    fft(a, ai, false)
    fft(b, bi, false)
    let mut expected = 0.0
    for k in 0..<n {
      let re = a[k] * b[k] + ai[k] * bi[k]
      let im = a[k] * bi[k] - ai[k] * b[k]
      let mag = (re * re + im * im).sqrt()
      if mag > expected {
        expected = mag
      }
      assert_true((r[k] - re).abs() <= 1.0e-11 * high)
      assert_true((t[k] - im).abs() <= 1.0e-11 * high)
    }
    assert_true(high > 0.0 && (high - expected).abs() <= 1.0e-11 * expected)
    assert_true(t[0] == 0.0 && t[n / 2] == 0.0)
  }
}

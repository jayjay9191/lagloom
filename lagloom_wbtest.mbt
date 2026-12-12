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

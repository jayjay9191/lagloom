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

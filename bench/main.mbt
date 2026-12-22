///|
fn main {
  println("samples,median_ms")
  for n in [4096, 32768, 131072, 262144] {
    let mut seed = 73
    let a = Array::makei(n, _ => {
      seed = seed * 1664525 + 1013904223
      seed.to_double() / 2147483648.0
    })
    let b = Array::makei(n, i => if i < 19 { 0.0 } else { -a[i - 19] * 0.4 })
    let times = []
    for i in 0..<14 {
      let start = @timer.monotonic_clock_start()
      let hit = @lib.estimate(a, b, 1024)
      let us = @timer.monotonic_clock_end(start)
      guard hit is Some(r) && r.lag == 19 && r.rho < -0.999 && r.reliable else {
        abort("unexpected estimate")
      }
      if i >= 3 {
        times.push(us)
      }
    }
    times.sort()
    println("\{n},\{times[5]/1000.0}")
  }
}

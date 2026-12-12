///|
fn main {
  let a = Array::makei(256, i => ((i * i * 17 + i * 7) % 101).to_double())
  let b = Array::makei(256, i => if i < 19 { 0.0 } else { -a[i - 19] * 0.4 })
  println(
    @lib.estimate(a, b, 60)
    .map(v => @json.to_json(v).stringify())
    .unwrap_or("null"),
  )
}

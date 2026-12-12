///|
fn main {
  // A periodic source would have several equally good alignments.
  let mut seed = 73
  let a = Array::makei(256, _ => {
    seed = seed * 48271 % 32749
    seed.to_double() / 16374.0 - 1.0
  })
  let b = Array::makei(256, i => if i < 19 { 0.0 } else { -a[i - 19] * 0.4 })
  println(
    @lib.estimate(a, b, 60)
    .map(v => @json.to_json(v).stringify())
    .unwrap_or("null"),
  )
}

///|
#derive(FromJson)
priv struct Input {
  a : Array[Double]
  b : Array[Double]
  limit : Int32
}

///|
pub fn run(input : String) -> String {
  let request : Input = @json.from_json(
    @json.parse(input, reject_duplicate_keys=true),
  ) catch {
    _ => return "null"
  }
  @lib.estimate(request.a, request.b, request.limit)
  .map(v => @json.to_json(v).stringify())
  .unwrap_or("null")
}

///|
pub fn drift(input : String, window : Int32) -> String {
  let request : Input = @json.from_json(
    @json.parse(input, reject_duplicate_keys=true),
  ) catch {
    _ => return "null"
  }
  @lib.trend(request.a, request.b, window, request.limit)
  .map(v => @json.to_json(v).stringify())
  .unwrap_or("null")
}

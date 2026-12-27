///|
#derive(FromJson)
priv struct Input {
  a : Array[Double]
  b : Array[Double]
  limit : Int32
}

///|
fn decode(input : String) -> Input? {
  let data = @json.parse(input, reject_duplicate_keys=true) catch {
    _ => return None
  }
  guard data is Object(fields) && fields.length() == 3 else { return None }
  Some(@json.from_json(data) catch { _ => return None })
}

///|
#export_name("run")
pub fn run(input : String) -> String {
  guard decode(input) is Some(request) else { return "null" }
  @lib.estimate(request.a, request.b, request.limit)
  .map(v => @json.to_json(v).stringify())
  .unwrap_or("null")
}

///|
#export_name("clip")
pub fn clip(input : String) -> String {
  guard decode(input) is Some(request) else { return "null" }
  @lib.estimate_clip(request.a, request.b, request.limit)
  .map(v => @json.to_json(v).stringify())
  .unwrap_or("null")
}

///|
#export_name("review")
pub fn review(input : String) -> String {
  guard decode(input) is Some(request) else { return "null" }
  @lib.review(request.a, request.b, request.limit)
  .map(v => @json.to_json(v).stringify())
  .unwrap_or("null")
}

///|
#export_name("drift")
pub fn drift(input : String, window : Int32) -> String {
  drift_at(input, window, 0)
}

///|
#export_name("drift_at")
pub fn drift_at(input : String, window : Int32, baseline : Int32) -> String {
  guard decode(input) is Some(request) else { return "null" }
  @lib.trend(request.a, request.b, window, request.limit, baseline~)
  .map(v => @json.to_json(v).stringify())
  .unwrap_or("null")
}

///|
#export_name("align")
pub fn align(
  input : String,
  window : Int32,
  baseline : Int32,
  start : Int32,
  count : Int32,
) -> String {
  guard decode(input) is Some(request) else { return "null" }
  guard @lib.trend(request.a, request.b, window, request.limit, baseline~)
    is Some(fit) else {
    return "null"
  }
  fit
  .align(request.b, start, count)
  .map(v => @json.to_json(v).stringify())
  .unwrap_or("null")
}

///|
#export_name("wav")
pub fn wav(input : String, rate : Int32) -> Bytes {
  guard decode(input) is Some(req) else { return b"" }
  @lib.review_wav(req.a, req.b, req.limit, rate).unwrap_or(b"")
}

///|
#export_name("preview")
pub fn preview(bytes : Bytes) -> String {
  match @lib.decode_pcm16(bytes) {
    Ok(clip) => @json.to_json(clip).stringify()
    Err("unsupported") => "null"
    Err(_) => "false"
  }
}

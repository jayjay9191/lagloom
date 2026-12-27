///|
/// Export only a reviewed static shift. Rate is the common analysis clock.
/// B is polarity-corrected onto A's timeline, with silence outside overlap.
/// Output is a mono PCM16 RIFF file. No drift correction or mixing is applied.
pub fn review_wav(
  a : Array[Double],
  b : Array[Double],
  limit : Int32,
  sample_rate : Int32,
) -> Bytes? {
  guard sample_rate >= 8000 && sample_rate <= 96000 else { return None }
  guard review(a, b, limit) is Some(r) && r.advice == "shift" else {
    return None
  }
  Some(
    shifted_pcm(b, a.length(), sample_rate, r.result.lag, r.result.rho < 0.0),
  )
}

///|
/// The reviewer bounds both input lengths to 262144. Do not normalize
/// the file by its peak: the exported gain remains independent of A.
fn shifted_pcm(
  b : Array[Double],
  frames : Int32,
  rate : Int32,
  lag : Int32,
  invert : Bool,
) -> Bytes {
  let size = frames * 2
  let buf = Buffer(capacity=44 + size)
  buf.write_bytesview(b"RIFF")
  buf.write_int_le(36 + size)
  buf.write_bytesview(b"WAVEfmt ")
  buf.write_int_le(16)
  buf.write_uint16_le(1)
  buf.write_uint16_le(1)
  buf.write_int_le(rate)
  buf.write_int_le(rate * 2)
  buf.write_uint16_le(2)
  buf.write_uint16_le(16)
  buf.write_bytesview(b"data")
  buf.write_int_le(size)
  for i in 0..<frames {
    let j = i + lag
    let v = if j < 0 || j >= b.length() {
      0.0
    } else if invert {
      -b[j]
    } else {
      b[j]
    }
    let q = if v <= -1.0 {
      -32768
    } else if v >= 1.0 {
      32767
    } else {
      (v * 32768.0).round().to_int().min(32767)
    }
    buf.write_uint16_le(q.to_uint16())
  }
  buf.to_bytes()
}

///|
/// First channel, capped at two seconds. frames counts the entire source.
#derive(ToJson)
pub struct PcmPreview {
  rate : Int32
  frames : Int32
  samples : Array[Double]
}

///|
/// Read conventional little-endian PCM16 without browser gain conversion.
/// "unsupported" delegates other encodings to the host audio decoder.
/// Reject malformed chunks before reading any samples.
pub fn decode_pcm16(bytes : Bytes) -> Result[PcmPreview, String] {
  fn u16(i : Int32) {
    bytes[i].to_int() | (bytes[i + 1].to_int() << 8)
  }
  fn i32(i : Int32) {
    u16(i) | (u16(i + 2) << 16)
  }
  if bytes.length() < 12 || bytes[0:4] != b"RIFF" || bytes[8:12] != b"WAVE" {
    return Err("header")
  }
  let size = i32(4)
  if size < 4 || size > bytes.length() - 8 {
    return Err("size")
  }
  let end = size + 8
  let mut pos = 12
  let mut fmt = -1
  let mut data = -1
  let mut length = 0
  while pos < end {
    if end - pos < 8 {
      return Err("chunk")
    }
    let n = i32(pos + 4)
    let start = pos + 8
    if n < 0 || n > end - start - (n & 1) {
      return Err("chunk")
    }
    if bytes[pos:pos + 4] == b"fmt " {
      if fmt >= 0 || n < 16 {
        return Err("format")
      }
      fmt = start
    } else if bytes[pos:pos + 4] == b"data" {
      if data >= 0 {
        return Err("data")
      }
      data = start
      length = n
    }
    pos = start + n + (n & 1)
  }
  if fmt < 0 || data < 0 || length == 0 {
    return Err("missing")
  }
  let rate = i32(fmt + 4)
  if u16(fmt) != 1 || u16(fmt + 14) != 16 {
    return Err("unsupported")
  }
  let channels = u16(fmt + 2)
  let stride = u16(fmt + 12)
  if rate <= 0 ||
    channels == 0 ||
    stride != 2 * channels ||
    length % stride != 0 ||
    i32(fmt + 8).to_int64() != rate.to_int64() * stride.to_int64() {
    return Err("layout")
  }
  // Validate PCM layout even when the host will resample the stream.
  if rate < 8000 || rate > 96000 {
    return Err("unsupported")
  }
  let frames = length / stride
  let samples = Array::makei(frames.min(rate * 2), i => {
    let raw = u16(data + i * stride)
    (if raw >= 32768 { raw - 65536 } else { raw }).to_double() / 32768.0
  })
  Ok({ rate, frames, samples, })
}

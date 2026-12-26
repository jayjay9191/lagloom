///|
test "WAV uses signed PCM endpoints, exact frame count and opposite padding directions" {
  let b = [-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0]
  let wav = shifted_pcm(b, 7, 8000, 1, false)
  assert_eq(wav.length(), 58)
  assert_eq(wav[0:4].to_owned(), b"RIFF")
  assert_eq(wav[8:16].to_owned(), b"WAVEfmt ")
  assert_eq(wav[36:40].to_owned(), b"data")
  assert_eq(
    wav[44:].to_owned(),
    b"\x00\x80\x00\xc0\x00\x00\x00\x40\xff\x7f\xff\x7f\x00\x00",
  )
  let inv = shifted_pcm(b, 4, 96000, -1, true)
  assert_eq(inv[44:].to_owned(), b"\x00\x00\xff\x7f\xff\x7f\x00\x40")
}

///|
test "WAV export refuses ambiguous audio and invalid sample rates" {
  let periodic = Array::makei(2048, i => (i % 4).to_double())
  assert_true(review_wav(periodic, periodic, 128, 48000) is None)
  let a = Array::makei(1024, i => if i == 50 { 1.0 } else { 0.0 })
  assert_true(review_wav(a, a, 256, 7999) is None)
  assert_true(review_wav(a, a, 256, 96001) is None)
  assert_true(review_wav(a, a, 256, 48000) is Some(_))
}

///|
test "host resampling cannot hide inconsistent PCM byte rates" {
  for rate in [4000, 192000] {
    let bytes = shifted_pcm([0.25], 1, rate, 0, false)
    assert_true(decode_pcm16(bytes) is Err("unsupported"))
    let bad = Bytes::makei(bytes.length(), i => {
      if i == 28 {
        1
      } else {
        bytes[i]
      }
    })
    assert_true(decode_pcm16(bad) is Err("layout"))
  }
}

///|
test "PCM16 first channel retains signed samples and rejects broken RIFF sizes" {
  let bytes = shifted_pcm([-1.0, 0.75, 0.0, 1.0], 4, 16000, 0, false)
  guard decode_pcm16(bytes) is Ok(clip) else { fail("decode") }
  assert_eq(clip.frames, 4)
  assert_eq(clip.samples, [-1.0, 0.75, 0.0, 32767.0 / 32768.0])
  for i in 0..<bytes.length() {
    assert_true(decode_pcm16(bytes[:i].to_owned()) is Err(_))
  }
  for field in [4, 16, 28, 32, 40] {
    let bad = Bytes::makei(bytes.length(), i => {
      if i == field {
        255
      } else {
        bytes[i]
      }
    })
    assert_true(decode_pcm16(bad) is Err(_))
  }
}

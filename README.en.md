# LagLoom

Estimate delay, polarity and clock drift for two recordings of the same content. The MoonBit library uses only the standard library.

[Try the demo](https://jayjay9191.github.io/lagloom/) | [Chinese guide](README.md) | [Examples](quickstart.mbt.md)

## Listen and check

The first two playback buttons compare the original mix with the corrected mix. The default second track is late by 864 samples (18 ms at 48 kHz). Corrected playback uses integer shifts and corrects inverted polarity. It stays disabled unless review recommends a shift. Both previews use the first track's duration and mix to mono. Files stay in the browser.

The demo reads the first two seconds of channel one of each WAV (12 MB per file). A match there cannot rule out a later cut. For the library, use a common sample rate and 16 to 262,144 samples per input. A positive lag means B is late. Negative rho indicates inverted polarity. Use review before applying any shift.

## Export the reviewed B clip

Use the WAV button after a static shift recommendation. The export contains B alone on A’s analysis timeline, with integer shift, zero padding or trimming, polarity correction and PCM16 saturation. It uses the analysis rate. It does not include a mix or correct drift. The browser preview is limited to the first two seconds. Standard PCM16 at a shared 8–96 kHz rate uses the MoonBit first-channel reader. Other supported formats use browser decoding.

## Reproduce locally

```sh
moon run cmd/main
moon test --target wasm,wasm-gc,js,native --release
moon build --target js --release
node demo/build.cjs
moon run bench --target native --release
```

The CLI example reports lag 19 and rho near -1. Open demo.html offline. For numerical checks install NumPy and run python verify.py and python align_reference.py. The benchmark prints median milliseconds across 11 timed estimates after three warmups. See [the benchmark source](bench/main.mbt).

Apache-2.0. AI-assisted implementation and documentation. See [LICENSE](LICENSE).

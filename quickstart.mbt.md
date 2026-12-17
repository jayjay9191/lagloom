# 两个剪辑点能否对齐

执行 `moon test -f 'quickstart*'`。这四个例子只依赖 MoonBit 的公共接口，不需要下载音频。

## B 轨比短片段晚 4,800 个采样点

同采样率下取 48 kHz，相当于晚 100 ms。比较完整短轨与长轨的真实重叠。交换 A、B 后，偏移符号也应反转。

```mbt check
///|
test "quickstart locate both directions" {
  let mut seed = 17
  let clip = Array::makei(4096, _ => {
    seed = seed * 48271 % 32749
    seed.to_double() / 16374.0 - 1.0
  })
  let long = Array::make(4800, 0.0) + clip
  let result = @lagloom.estimate_clip(clip, long, 5000).unwrap()
  assert_true(result.reliable)
  assert_eq(result.lag, 4800)
  assert_eq(result.overlap, 4096)
  assert_eq(@lagloom.estimate_clip(long, clip, 5000).unwrap().lag, -4800)
}
```

## 掉音中间的剪辑点必须留空

下面两轨同步，但第 4 个窗口完全静音。两侧可以插值，中间不作推测。

```mbt check
///|
test "quickstart never bridge a dropout" {
  let mut seed = 73
  let a = Array::makei(7 * 512, _ => {
    seed = seed * 48271 % 32749
    seed.to_double() / 16374.0 - 1.0
  })
  let b = Array::makei(a.length(), i => if i / 512 == 3 { 0.0 } else { a[i] })
  let fit = @lagloom.trend(a, b, 512, 64).unwrap()
  assert_eq(fit.spans.length(), 2)
  assert_eq(fit.spans[0].clip_start, 256)
  assert_eq(fit.spans[0].clip_count, 1024)
  assert_eq(fit.to_b(512.0), Some(512.0))
  assert_eq(fit.to_a(2559.5), Some(2559.5))
  assert_true(fit.to_b(1792.0) is None)
  assert_true(fit.to_a(1792.0) is None)
  assert_eq(fit.align(b, 512, 256).unwrap(), a[512:768].to_owned())
  assert_true(fit.align(b, 512, 2048) is None)
}
```

## 斜率为正，仍可能是固定延迟

五个窗口分别延后 0、1、1、2、2 点。以一采样点为容差，固定延后 1 点也完全符合记录。

```mbt check
///|
test "quickstart zero is a feasible endpoint" {
  let mut seed = 73
  let a = Array::makei(5 * 512, _ => {
    seed = seed * 48271 % 32749
    seed.to_double() / 16374.0 - 1.0
  })
  let delays = [0, 1, 1, 2, 2]
  let b = Array::makei(a.length(), i => a[i - delays[i / 512]])
  let fit = @lagloom.trend(a, b, 512, 32).unwrap()
  assert_true(fit.ppm > 0.0)
  assert_eq(fit.min_ppm, 0.0)
  assert_true(fit.max_ppm >= fit.ppm)
}
```

## 固定延迟能解释更多窗口

下例原拟合使用 4 个窗口，漂移下界为正。允许从全部 6 窗重新选择后，固定滞后 1 点能解释其中 5 窗。此时不应据斜率断言设备时钟有偏差。

```mbt check
///|
test "quickstart challenge the initial inlier choice" {
  let mut seed = 73
  let a = Array::makei(6 * 512, _ => {
    seed = seed * 48271 % 32749
    seed.to_double() / 16374.0 - 1.0
  })
  let delays = [0, 1, 0, 2, 0, 3]
  let b = Array::makei(a.length(), i => a[i - delays[i / 512]])
  let fit = @lagloom.trend(a, b, 512, 32).unwrap()
  assert_true(fit.min_ppm > 0.0)
  assert_eq(fit.inliers, 4)
  assert_eq(fit.static_inliers, 5)
  assert_eq(fit.static_offset, 1.0)
  assert_eq(fit.direction, "static_possible")
}
```

## 独立录音中的错位片段

将一段录音反相、降低音量后插入另一处。先检查整轨平移建议，再将两轨样点坐标分别交给剪辑软件。发生冲突时保留原文件，不执行整轨平移。

```mbt check
///|
test "quickstart locate an inverted replacement on both timelines" {
  let mut seed = 31
  let a = Array::makei(32768, _ => {
    seed = (seed * 1664525 + 1013904223) & 0x7fffffff
    seed.to_double() / 1073741824.0 - 1.0
  })
  let b = a.copy()
  for i in 0..<2048 {
    b[25088 + i] = -0.01 * a[4608 + i]
  }
  let r = @lagloom.review(a, b, 256).unwrap()
  assert_eq(r.advice, "window_conflict")
  let c = r.conflict.unwrap()
  assert_eq(c.start_a, 4608)
  assert_eq(c.start_a + c.lag, 25088)
}
```

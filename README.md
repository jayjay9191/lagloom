# LagLoom · 双轨音频同步与漂移估计

**Audio delay, polarity and drift estimation in pure MoonBit.** 给录屏、播客和多机位剪辑提供样点级时间校准建议。两个输入必须来自同一内容、采样率一致。可按连续片段校准时钟漂移，保留原音频。

[![verify](https://github.com/jayjay9191/lagloom/actions/workflows/verify.yml/badge.svg)](https://github.com/jayjay9191/lagloom/actions/workflows/verify.yml)

[在线试听](https://jayjay9191.github.io/lagloom/) · [English](README.en.md) · [性能基准](#性能基准) · [版本记录与故障复现](CHANGELOG.md)

## 先听一遍

0.18.9 在带噪剪辑复核中增加一组间隔 19 点的指纹，改变取样位置，减少局部噪声导致的候选遗漏。相关性门槛保持不变。弱信号或重复片段仍可能漏检，请在导出前试听。

0.18.8 增加带噪错位复制段复核。若近乎无噪的匹配未成立，短窗候选还可以通过三个连续、不重叠的 64 点块确认。三块须支持相同偏移和极性，相关绝对值均不低于 0.97，合并后的同极性相关强度至少为 0.985，原建议位置的绝对相关低于 0.80。备用指纹比较间隔 11 点的采样值，减少噪声破坏相邻斜率的影响。检测到冲突时返回 `window_conflict` 并阻止 WAV 导出。仍可能漏掉弱信号、重复或过短的编辑，导出前请试听。

0.18.7 将 128 点复核的步长缩至 32 点，并用两组位置互不重叠的斜率指纹提名候选。连续 160 点的错位片段能容纳完整短窗，单处细小扰动破坏一组指纹时仍可用另一组复核。相关阈值保持不变。多处扰动、短于窗口的剪辑或候选过多仍可能漏检。

0.18.6 在长窗未确认错位时，追加步长 64 点的 128 点双向复核。连续 192 点的复制段可以容纳一个完整短窗。两个 64 点半窗各需至少四次相邻值变化，相关同号，且半窗和整窗相关绝对值均至少为 0.9999。可复现用例包括 192 点错位复制，以及 512 点复制到一半时反相。证据不足、重复过密或带噪时仍可能漏检，平移前请试听。

0.18.5 将短剪辑复核扩展到整个可搜索的音轨。整轨本可平移时，工具按 128 点步长扫描 384 点窗口，用两段相邻样点的升降方向筛选候选位置，再用两个独立的 192 点块确认。两块相关系数同号且绝对值都至少为 0.9999、与建议延迟相差至少 2 点时，可返回 `window_conflict` 并阻止 WAV 导出。例如 B 轨晚 17 点，中间 512 点实际晚 98 点。相对错位超过 1024 点的片段也能触发阻断。任一半窗为常量时无法确认反向或同向相关，候选在占用指纹桶或校验次数之前就会跳过。短窗只检查原对齐相关绝对值低于 0.90 的位置，候选按指纹限量，噪声、重复或更短剪辑仍可能漏检。

局部反相也会阻止导出。若整段本可平移，`review` 会按候选延迟检查重叠区，每 128 点检查一个 384 点窗口，并补查尾窗。局部相关系数绝对值至少 0.80 且符号与全局相反时，返回 `polarity_conflict`，`conflict.start_a` 标出命中的复核窗口。整轨一致反相仍允许校正。若长窗没有发现反相，0.18.3 会再按 32 点步长检查相邻两个 96 点短窗，二者都要达到 0.95 且符号均与全局相反。224 点连续反相能覆盖一次完整短窗检查，但静音、弱信号、强噪声或更短编辑仍可能漏检。冲突坐标指向检查窗，不能当作精确剪辑点。在演示中点「短时反相」，可观察延迟为零时为何仍须暂停导出。

打开演示，依次点「试听原混音」和「试听对齐后」。默认示例中 B 轨晚了 864 点，也就是 48 kHz 下的 18 毫秒。换成反相示例，对齐试听会同时修正极性。遇到重复、漂移或局部剪辑等需要复核的情况，对齐试听不可用。

试听以 A 轨为时间轴，按整数采样点移动 B 轨，越界补零，两轨等增益混成单声道。只在本地播放，不会上传或覆写文件。导入 WAV 仅检查首声道前 2 秒，不能据此确认整段录音同步。核心估计每轨最多 262,144 点。

## 导出对齐后的 B 轨片段

在[在线演示](https://jayjay9191.github.io/lagloom/)导入两段 WAV，确认顺序后点击「导出对齐 B 轨片段」。只在复核建议为 shift 时开放。导出文件使用分析采样率，保留 B 轨增益，按整数延迟裁切或补零到 A 的分析长度，负相关时自动反相。导出单声道 PCM16，超出量程时饱和。试听是两轨混音，导出只含 B。不会覆盖源文件。

网页仅取首声道前 2 秒。标准 PCM16 在重采样前也会校验帧布局和字节率。分析使用两轨共同的 8–96 kHz 采样率，否则使用 48 kHz。与分析采样率一致的标准 PCM16 由 MoonBit 直接读取，需要重采样或其他支持的编码由浏览器解码。库函数 `decode_pcm16` 返回首声道预览和原始帧数，`review_wav` 对同采样率的输入重新复核，不接受外部指定的位移。漂移、冲突和弱信号不导出。该功能不能替代长录音的全程检查。

## 作为 MoonBit 库使用

使用 `moonc 1.0.0-rc3` 或更高版本，先用 `moon version --all` 确认编译器版本。在已有 MoonBit 模块根目录安装 [jayjay9191/lagloom](https://mooncakes.io/docs/jayjay9191/lagloom)。

```sh
moon add jayjay9191/lagloom
```

新建子目录 `try_lagloom`，将以下内容保存为该目录的 `moon.pkg`。

```moonbit
import {
  "jayjay9191/lagloom",
}

pkgtype(kind: "executable")
```

同目录的 `main.mbt` 只调用公开接口。

```moonbit
///|
fn main {
  let mut seed = 73
  let a = Array::makei(256, _ => {
    seed = seed * 48271 % 32749
    seed.to_double() / 16374.0 - 1.0
  })
  let b = Array::makei(256, i => if i < 19 { 0.0 } else { -a[i - 19] * 0.4 })
  let r = @lagloom.estimate(a, b, 60).unwrap()
  println(r.lag)
}
```

在模块根目录执行 `moon run try_lagloom`，应输出 `19`。B 轨比 A 轨晚 19 个采样点。示例用固定种子生成信号，不需要音频文件。

## 从源码运行

在项目根目录用 MoonBit 执行下面两条命令，无需下载样本。第一条应输出 JSON，`lag` 为 19，`rho` 接近 −1，`reliable` 为 true，表示 B 轨晚 19 点且反相。第二条运行[五个可执行示例](quickstart.mbt.md)。

```sh
moon run cmd/main
moon test -f 'quickstart*'
```

本地交互演示另需 Node.js。执行 `moon build --target js --release` 和 `node demo/build.cjs`，双击根目录生成的 `demo.html`。选「固定延迟胜出」，查看为什么固定延迟能解释 5 窗，而当前斜线只解释 4 窗。

![离线演示](demo/preview.png)

[完整构建和独立对照](#从源代码复跑) · [固定版本公开样本](#可复现的实测)

## 性能基准

同一台 Windows 机器（Ryzen 9 8940HX，moon 0.1.20261117，Node 24.19.0），固定种子生成两轨信号，延迟 19 点、反相，搜索半径 1024。每个长度预热 3 次，取 11 次完整 `estimate` 的中位毫秒数。每次校验延迟、极性与可靠性。不含文件读取、信号生成和启动时间。

| 每轨样点 | JS 旧 → 新 | Wasm GC 旧 → 新 | Native 旧 → 新 |
|---:|---:|---:|---:|
| 4096 | 1.37 → 1.04 | 0.90 → 0.73 | 0.77 → 0.62 |
| 32768 | 9.21 → 6.86 | 9.47 → 7.44 | 9.91 → 7.11 |
| 131072 | 37.71 → 28.44 | 39.73 → 30.41 | 33.49 → 24.73 |
| 262144 | 82.60 → 60.22 | 86.88 → 70.80 | 62.88 → 49.87 |

旧版为 `32c3373` 加相同的 [bench](bench/main.mbt) 目录。新版将两路实信号打包在同一复数 FFT 的实部和虚部，按共轭频点恢复互谱，省去两个长度为 FFT 点数的浮点数组。测量结果随设备和运行时变化。

```sh
moon run bench --target js --release
moon run bench --target wasm-gc --release
moon run bench --target native --release
```

## 从源代码复跑

使用 MoonBit 工具链，命令行桥接和演示构建另需 Node.js 20+。核心库只依赖 MoonBit 标准库。Linux CI 使用稳定版工具链，对源码和解压后的包分别执行检查、四端测试和 JS 构建。原生目标需要本机 C 工具链。

```sh
moon check --deny-warn --target wasm,wasm-gc,js,native
moon run cmd/main
moon test --target wasm,wasm-gc,js
moon test --target native
moon build --target js --release
node demo/build.cjs
python -m pip install numpy
python verify.py
```

双击生成的 `demo.html`，无需服务器。源模板 `demo/index.html` 需要经过构建。只用库时，将本地模块接入 MoonBit workspace，按 `cmd/main/moon.pkg` 导入，示例调用见 `cmd/main/main.mbt`。

命令行读取 JSONL，一行一个请求。未知字段、重复键和额外命令行参数均按错误处理。PowerShell 示例为 `Get-Content example.jsonl | node cli.cjs`，POSIX 终端用 `node cli.cjs < example.jsonl`。

独立对照需要 Python 3.10+ 与 NumPy（`python -m pip install numpy`）。演示可导入两个浏览器能解码的 WAV 文件，每个上限 12 MB。按 RIFF/WAVE 块长度与偶数字节对齐读取 fmt，允许前置 JUNK、LIST 等元数据块。两轨相同且在 8–96 kHz 范围内时保留原采样率。混合或超出此范围时尝试统一解码到 48 kHz。按文件选择器给出的 A、B 顺序取首声道，各自读取前 2 秒，默认搜索最多 ±0.5 秒。较长素材请先剪出同一次拍手或讲话所在区间。

## 30 秒复现

1. 默认示例注入 +864 点，48 kHz 下应显示 B 滞后 18 ms。勾选预览，两轨瞬态对齐。
2. 切换反相录音并把滑杆移到负值。符号随时间方向变化，极性仍显示反相。
3. 切换循环纯音。多个错位都能高度相关，因此不提供自动对齐预览。无关录音同样需要复核。

## 接口约定

- `estimate(a, b, limit)` 返回可选的 Estimate。A、B 是等长 Double 数组，16–262144 点，limit 为 0 到半窗长的整数。拒绝非有限值、静音、近似常量和无共同频谱。JSONL 字段为 `a`、`b`、`limit`。非法请求或无估计输出 null，进程退出码为 2。
- `lag > 0` 表示 B 晚到。若复核允许整移，在分析采样率下将 B 向左移动 lag 个采样点。毫秒数等于 lag × 1000 / 采样率。rho 是在实际重叠段重算的 Pearson 相关系数，负值提示反相。peak、runner 是 PHAT 主次峰绝对值，rival 是竞争位置的相关系数绝对值。相隔超过 2 点时按重叠段的相关系数绝对值排序，近邻在该值达到 0.9999 或达到 0.6 且超过主峰绝对相关度 1e−9 以上时参与。
- `trend(a, b, window, limit)` 或 `node cli.cjs --drift 1024` 要求 limit > 0，使用 5–128 个不重叠完整窗口，不计尾部残片。返回零时刻截距 offset（点）、ppm、可靠窗数 accepted、内点数 inliers 和总窗数 windows。span 表示首末可靠窗中心的采样点距离，median_error 是可靠窗拟合残差绝对值的中位数。正 ppm 表示 B 越来越晚。至少 4 个可靠窗且占多数，以窗中心为时间轴，对两两斜率取中位数，再取截距中位数。残差不超过 1 点的窗口必须占全部窗口过半、可靠窗至少三分之二，否则无估计。无效或静音窗跳过。窗口太短会产生量化误差，窗内明显变速也可能导致拒判。
- 核心先按峰值缩放和去直流，零填充到至少 M + N − 1 点（M、N 为各轨长度），计算共轭交叉谱，抑制低于相对阈值的频点并做相位归一化。将 PHAT 谱与缩放的普通互谱作为两个厄米对称谱合并，一次复数逆变换的实部和虚部分别给出两条曲线。按绝对峰值估计整数延迟。令 L = M + N，每窗时间 O(L log L)，空间 O(L)。漂移拟合另需 O(W² log W) 时间和 O(W²) 空间。
- fractional 用有符号的三点 sinc 峰插值，修正限制在 ±0.5 点，搜索边界保留整数值。窄带信号可能偏离 sinc 假设。漂移拟合、波形平移和可靠性判断仍用整数延迟。
- reliable 是经验筛选（峰值 ≥ 0.12，超过次峰的 1.5 倍，|rho| ≥ 0.6，rival < 0.95 × |rho|，且无范围外竞争告警）。它不能保证消除混响、超出范围、纯音或节拍重复引起的全部误判，也不表示概率。仅显式调用 align 才返回重采样样点，不改写原始文件。

## 可复现的实测

在上述 JS 构建后运行 `python field.py`，需要已登录的 GitHub CLI 与网络。CI 使用相同入口。测试数据固定到公开提交，不会上传用户文件。

- [Free Spoken Digit Dataset](https://github.com/Jakobovski/free-spoken-digit-dataset/tree/26eb9aaf76e81b692f806f9140c2d2777410d7a1) 的 6 位说话人，每人取数字 0、3、7 的第 0 段。录音沿用数据集的 [CC BY-SA 4.0](https://github.com/Jakobovski/free-spoken-digit-dataset/blob/26eb9aaf76e81b692f806f9140c2d2777410d7a1/README.md#L76-L77) 许可，不随库分发。离线已有这 18 个 WAV 时可用 `python field.py recordings`。
- 18 段真人录音分别施加 +137 点延迟、−89 点反相增益与直流偏置、+41 点并叠加回声、+118 点并加噪。新增硬削波、局部掉音与第二人声串入三档，共 126/126 组恢复了注入的整数延迟，18 组不同录音均未建议对齐。这是已知变换的回放实验，不能外推到现场双设备同步。
- `python verify.py` 还覆盖 25 组傅里叶小数移位（本地最大误差 0.0078 点）、84 组周期歧义和 5 组连续线性重采样（−120 至 +120 ppm，最大误差 2.071 ppm 以内）。固定种子合成数据，不代表普适精度。

## 验证与来源

`verify.py` 经 CLI 发送固定随机种子的 240 对加噪信号，用 NumPy 实 FFT 独立计算峰值和相关系数，并检查 64 对无关信号、3 组含静音窗及离群窗的分段漂移、3 组退化输入。漂移样本用分段整数移位构造。真实设备录音表现仍需现场验证。

算法背景见 [GCC-PHAT](https://www.mathworks.com/help/phased/ref/gccphat.html) 和 [Theil–Sen](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.theilslopes.html)。自主实现，未移植这些工具的源代码。AI 辅助代码、测试与文档撰写。Apache-2.0，详见 LICENSE。

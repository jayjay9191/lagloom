# LagLoom · 双轨音频同步与漂移估计

**Audio delay, polarity and drift estimation in pure MoonBit.** 给录屏、播客和多机位剪辑提供样点级时间校准建议。两个输入必须来自同一内容、采样率一致。演示只预览波形，不写回源音频。

## 从源代码复跑

使用 MoonBit 工具链，命令行桥接和演示构建另需 Node.js 20+。核心库只依赖 MoonBit 标准库。已在 Windows 的 moon 0.1.20261117、moonc 0.10.21、Node.js 24 下验证。原生目标需要本机 C 工具链。

```sh
moon run cmd/main
moon test --target wasm,wasm-gc,js
moon test --target native
moon build --target js --release
node demo/build.cjs
python verify.py
```

双击生成的 `demo.html`，无需服务器。源模板 `demo/index.html` 需要经过构建。只用库时，将本地模块接入 MoonBit workspace，按 `cmd/main/moon.pkg` 导入，示例调用见 `cmd/main/main.mbt`。

命令行读取 JSONL，一行一个请求。PowerShell 示例为 `Get-Content example.jsonl | node cli.cjs`，POSIX 终端用 `node cli.cjs < example.jsonl`。

独立对照需要 Python 3.10+ 与 NumPy（`python -m pip install numpy`）。演示可导入两个浏览器能解码的 WAV 文件，每个上限 12 MB。浏览器解码到 48 kHz，按文件选择器给出的 A、B 顺序取首声道，截取共同起点起最多 2 秒，搜索半窗以内、最多 ±0.5 秒。较长素材请先剪出同一次拍手或讲话所在区间。

## 30 秒复现

1. 默认示例注入 +864 点，48 kHz 下应显示 B 滞后 18 ms。勾选预览，两轨瞬态对齐。
2. 切换反相录音并把滑杆移到负值。符号随时间方向变化，极性仍显示反相。
3. 切换循环纯音。多个错位都能高度相关，因此不提供自动对齐预览。无关录音同样需要复核。

## 接口约定

- `estimate(a, b, limit)` 返回可选的 Estimate。A、B 是等长 Double 数组，16–262144 点，limit 为 0 到半窗长的整数。拒绝非有限值、静音、近似常量和无共同频谱。JSONL 字段为 `a`、`b`、`limit`。非法请求或无估计输出 null，进程退出码为 2。
- `lag > 0` 表示 B 晚到，需把 B 向左移动 lag 个采样点。毫秒数等于 lag × 1000 / 采样率。rho 是在实际重叠段重算的 Pearson 相关系数，负值提示反相。peak、runner 是 PHAT 主次峰绝对值，rival 是与主峰相隔超过 2 点的最强平均互乘候选的相关系数绝对值。
- `trend(a, b, window, limit)` 或 `node cli.cjs --drift 1024` 使用 5–128 个不重叠完整窗口，不计尾部残片。返回零时刻截距 offset（点）、ppm、可靠窗数 accepted、内点数 inliers 和总窗数 windows。正 ppm 表示 B 越来越晚。至少 4 个可靠窗且占多数，以窗中心为时间轴，对两两斜率取中位数，再取截距中位数。残差不超过 1 点的窗口必须占全部窗口过半、可靠窗至少三分之二，否则无估计。无效或静音窗跳过。窗口太短会产生量化误差，窗内明显变速也可能导致拒判。
- 核心先按峰值缩放和去直流，零填充到至少 2N−1 点，计算共轭交叉谱，抑制低于相对阈值的频点并做相位归一化。反变换后按绝对峰值估计整数延迟。每窗时间 O(N log N)，空间 O(N)。漂移拟合另需 O(W² log W) 时间和 O(W²) 空间。
- reliable 是经验筛选（峰值 ≥ 0.12，超过次峰的 1.5 倍，|rho| ≥ 0.6，rival < 0.95 × |rho|）。它不能保证消除混响、超出范围、纯音或节拍重复引起的全部误判，也不表示概率。不做亚采样估计、音频重采样输出或自动剪辑。

## 验证与来源

`verify.py` 经 CLI 发送固定随机种子的 240 对加噪信号，用 NumPy 实 FFT 独立计算峰值和相关系数，并检查 64 对无关信号、3 组含静音窗及离群窗的分段漂移、3 组退化输入。漂移样本用分段整数移位构造。真实设备录音表现仍需现场验证。

算法背景见 [GCC-PHAT](https://www.mathworks.com/help/phased/ref/gccphat.html) 和 [Theil–Sen](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.theilslopes.html)。自主实现，未移植这些工具的源代码。AI 辅助代码、测试与文档撰写。Apache-2.0，详见 LICENSE。

# LagLoom · 双轨音频同步与漂移估计

**Audio delay, polarity and drift estimation in pure MoonBit.** 给录屏、播客和多机位剪辑提供样点级时间校准建议。两个输入必须来自同一内容、采样率一致。演示只预览波形，不写回源音频。

[![verify](https://github.com/jayjay9191/lagloom/actions/workflows/verify.yml/badge.svg)](https://github.com/jayjay9191/lagloom/actions/workflows/verify.yml)

## 0.5.0 · 识别渐弱的重复片段

选“渐弱重复”。同一段声音重复三次，每次振幅降至前一次的 15%。整段对齐和错开一段后，重叠部分的绝对相关系数都达到 1，因此暂停自动对齐。可缩小搜索范围，或改选带唯一瞬态的片段。

之前按平均互乘挑选竞争位置，容易漏掉音量很小的重复段。现在沿正负方向增量计算每段重叠区的均值和离差平方和，用已有的互相关曲线估算 Pearson 绝对值，再对最强候选逐点复核。额外工作量为 O(N)，只用常数个累加器。为避免放大 FFT 舍入误差，相关分母不超过最大互谱幅值的十亿分之一时跳过该远端候选。极弱回声仍可能漏检。

`python field.py` 将 18 条 FSDD 录音分别按 4%、15%、40% 的振幅比例重复衰减，生成 54 组含多解的合成测试。旧版有 52 组提示可靠，新版全部提示复核。`python verify.py` 另用 NumPy 逐偏移检查 24 组候选排名。

![离线演示](demo/preview.png)

## 0.4.0 · 先估延迟，再测漂移

点“大偏移与漂移”。合成的 B 轨起始落后 864 点，时钟还相差 +120 ppm。直接在 ±256 点内分窗搜索会错过初始延迟。演示先用整段估计的 869 点作搜索中心，再靠重叠窗口分别验证，拟合得到约 863.88 点和 +122.07 ppm。整段候选只决定搜索位置，不能直接当作起始偏移。

- 调用 `trend(a, b, 2048, 256, baseline=869)` 或 `node cli.cjs --drift 2048 869`。JSONL 的 `limit` 是局部残差范围。省略中心仍从零开始。导入 WAV 时，若整段候选超出 ±256 点，演示自动移动分窗搜索中心。
- 正中心裁去 B 的开头，负中心裁去 A 的开头。窗口编号从重叠起点计，截距始终回推到原始 A 轨的第 0 点。重叠不足五窗时不输出拟合。若粗估落在错误的周期或回声上，仍需人工核对。
- `python verify.py` 对 −8192 和 +864 点各测 5 种连续重采样速率，搜索中心故意偏 9 点。10 组中最大截距误差小于 0.23 点，最大漂移误差小于 5.75 ppm。`python field.py` 另测 6 位说话人的拼接语音，分别注入 ±600 点，12 组零漂移对照均恢复原偏移。以上均为人工施加的变换。

**0.3.0 更新**　新增竞争偏移、有效内点跨度和异常窗口定位。选择“掉音与错剪”可复现第 3 窗静音、第 15 窗错位，导出结果可区分未参与拟合和参与后偏离拟合的窗口。

- `rival_lag` 为竞争位置，无候选时为 null。额外检查主峰附近 ±2 点内绝对相关度达到 0.9999 的候选，降低极短周期误判。搜索半径为零时没有竞争位置，结果仅描述同位置相似性。
- `skipped_windows` 和 `outlier_windows` 使用从 0 开始的窗口号，界面从 1 起算。`max_error` 为参与拟合窗口的最大绝对残差，含离群窗。`inlier_span` 只取首末内点中心间距，单位为采样点。漂移预览按这段跨度判断。
- `node cli.cjs --check` 按行输出同一估计。全部可靠退出 0，存在需复核项退出 1，无结果、输入错误或空流退出 2，错误优先。
- 长直流平台用补偿求和，避免微小取整误差跨过能量阈值。测试含 262144 点正负平台以及可测量扰动对照。

**0.2.0 更新**　分数延迟与双谱打包、漂移诊断、真实语音回放、新增时钟漂移演示。

## 从源代码复跑

使用 MoonBit 工具链，命令行桥接和演示构建另需 Node.js 20+。核心库只依赖 MoonBit 标准库。已在 Windows 的 moon 0.1.20261117、moonc 0.10.21、Node.js 24 下验证。原生目标需要本机 C 工具链。

```sh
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

独立对照需要 Python 3.10+ 与 NumPy（`python -m pip install numpy`）。演示可导入两个浏览器能解码的 WAV 文件，每个上限 12 MB。浏览器解码到 48 kHz，按文件选择器给出的 A、B 顺序取首声道，截取共同起点起最多 2 秒，搜索半窗以内、最多 ±0.5 秒。较长素材请先剪出同一次拍手或讲话所在区间。

## 30 秒复现

1. 默认示例注入 +864 点，48 kHz 下应显示 B 滞后 18 ms。勾选预览，两轨瞬态对齐。
2. 切换反相录音并把滑杆移到负值。符号随时间方向变化，极性仍显示反相。
3. 切换循环纯音。多个错位都能高度相关，因此不提供自动对齐预览。无关录音同样需要复核。

## 接口约定

- `estimate(a, b, limit)` 返回可选的 Estimate。A、B 是等长 Double 数组，16–262144 点，limit 为 0 到半窗长的整数。拒绝非有限值、静音、近似常量和无共同频谱。JSONL 字段为 `a`、`b`、`limit`。非法请求或无估计输出 null，进程退出码为 2。
- `lag > 0` 表示 B 晚到，需把 B 向左移动 lag 个采样点。毫秒数等于 lag × 1000 / 采样率。rho 是在实际重叠段重算的 Pearson 相关系数，负值提示反相。peak、runner 是 PHAT 主次峰绝对值，rival 是竞争位置的相关系数绝对值。相隔超过 2 点时按重叠段的相关系数绝对值排序，近邻仅在该值达到 0.9999 时参与。
- `trend(a, b, window, limit)` 或 `node cli.cjs --drift 1024` 要求 limit > 0，使用 5–128 个不重叠完整窗口，不计尾部残片。返回零时刻截距 offset（点）、ppm、可靠窗数 accepted、内点数 inliers 和总窗数 windows。span 表示首末可靠窗中心的采样点距离，median_error 是可靠窗拟合残差绝对值的中位数。正 ppm 表示 B 越来越晚。至少 4 个可靠窗且占多数，以窗中心为时间轴，对两两斜率取中位数，再取截距中位数。残差不超过 1 点的窗口必须占全部窗口过半、可靠窗至少三分之二，否则无估计。无效或静音窗跳过。窗口太短会产生量化误差，窗内明显变速也可能导致拒判。
- 核心先按峰值缩放和去直流，零填充到至少 2N−1 点，计算共轭交叉谱，抑制低于相对阈值的频点并做相位归一化。将 PHAT 谱与缩放的普通互谱作为两个厄米对称谱合并，一次复数逆变换的实部和虚部分别给出两条曲线。按绝对峰值估计整数延迟。每窗时间 O(N log N)，空间 O(N)。漂移拟合另需 O(W² log W) 时间和 O(W²) 空间。
- fractional 用有符号的三点 sinc 峰插值，修正限制在 ±0.5 点，搜索边界保留整数值。窄带信号可能偏离 sinc 假设。漂移拟合、波形平移和可靠性判断仍用整数延迟。
- reliable 是经验筛选（峰值 ≥ 0.12，超过次峰的 1.5 倍，|rho| ≥ 0.6，rival < 0.95 × |rho|）。它不能保证消除混响、超出范围、纯音或节拍重复引起的全部误判，也不表示概率。不输出重采样音频，也不自动剪辑。

## 可复现的实测

在上述 JS 构建后运行 `python field.py`，需要已登录的 GitHub CLI 与网络。CI 使用相同入口。测试数据固定到公开提交，不会上传用户文件。

- [Free Spoken Digit Dataset](https://github.com/Jakobovski/free-spoken-digit-dataset/tree/26eb9aaf76e81b692f806f9140c2d2777410d7a1) 的 6 位说话人，每人取数字 0、3、7 的第 0 段。原始录音不随库分发。离线已有这 18 个 WAV 时可用 `python field.py recordings`。
- 18 段真人录音分别施加 +137 点延迟、−89 点反相增益与直流偏置、+41 点并叠加回声、+118 点并加噪。新增硬削波、局部掉音与第二人声串入三档，共 126/126 组恢复了注入的整数延迟，18 组不同录音均未建议对齐。这是已知变换的回放实验，不能外推到现场双设备同步。
- `python verify.py` 还覆盖 25 组傅里叶小数移位（本地最大误差 0.0078 点）、84 组周期歧义和 5 组连续线性重采样（−120 至 +120 ppm，最大误差 2.071 ppm 以内）。固定种子合成数据，不代表普适精度。

## 验证与来源

`verify.py` 经 CLI 发送固定随机种子的 240 对加噪信号，用 NumPy 实 FFT 独立计算峰值和相关系数，并检查 64 对无关信号、3 组含静音窗及离群窗的分段漂移、3 组退化输入。漂移样本用分段整数移位构造。真实设备录音表现仍需现场验证。

算法背景见 [GCC-PHAT](https://www.mathworks.com/help/phased/ref/gccphat.html) 和 [Theil–Sen](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.theilslopes.html)。自主实现，未移植这些工具的源代码。AI 辅助代码、测试与文档撰写。Apache-2.0，详见 LICENSE。

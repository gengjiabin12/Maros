# AMPT：分批中心度刻度与 h–V0 角关联

直接读取当前 AMPT 2.51 的 `ana/ampt.dat`，无需先转成事件 ROOT 树，也不依赖 O2。需要 Python 3、ROOT 和已编译的 AMPT。

分箱来自用户指定的 `/home/mima/alice/compare/amptnd.json`，已写入 `config.json`。按后续要求去掉了顶点轴。

## 输出和物理定义

主输出 `AnalysisResults.root` 中包含真正的 **THnF**（不是 THnSparse）：

```text
h-strange-correlation/sameEvent/Signal/K0Short
h-strange-correlation/sameEvent/Signal/Lambda
h-strange-correlation/sameEvent/Signal/AntiLambda
h-strange-correlation/mixedEvent/Signal/K0Short
h-strange-correlation/mixedEvent/Signal/Lambda
h-strange-correlation/mixedEvent/Signal/AntiLambda
```

五个轴的顺序：

| 索引 | 变量 | 分箱 |
|---|---|---|
| 0 | Δφ = φ_trigger − φ_assoc | 36 格，−π/2 到 3π/2（保留原 JSON 浮点边界） |
| 1 | Δη = η_trigger − η_assoc | 32 格，−1.6 到 1.6 |
| 2 | pT_assoc，GeV/c | 1、1.5、2、2.5、3、3.5、4、5、6、8，共 9 格 |
| 3 | pT_trigger，GeV/c | 8–15，共 1 格 |
| 4 | 中心度百分位 | 0、5、10、20、30、40、50、70、100 |

- 触发粒子：所有带电强子（`abs(PDG)>100` 且电荷非零），排除电子、μ子；`8 <= pT < 15`，`|η| < 0.8`。
- 关联粒子：直接使用生成的 K0Short（310）、Lambda（3122）、AntiLambda（−3122），`1 <= pT < 8`，`|η| < 0.8`。
- 每个触发粒子与同事件的全部相应关联粒子配对。没有额外要求 `pT_assoc < pT_trigger`；当前 pT 区间本身已满足。
- 混合：当前事件触发粒子 × 同中心度池中先前至多 **100** 个事件的关联粒子。没有触发或没有 V0 的事件也进入池，避免按稀有粒子选择混合样本。池在批次间和重启后保留。
- 同事件、混合事件均按每对 **权重 1** 保存原始计数；没有预先除混合深度，也没有做接受度校正或每触发粒子归一化。`QA/hTriggers` 是二维 `pT_trigger × 中心度`，可用于后续归一化；`QA/hMixPartners` 记录实际混合事件数。
- 每批另外更新 `plots/K0Short.png`、`Lambda.png`、`AntiLambda.png`，显示积分后的原始同事件和混合事件二维图；图中不是最终校正后的产额。
- **没有 vtxz 轴**。现有 `MixingCorrectionNotExpand.C` 按六维直方图写成，不能原样用于此五维输出；中心度现在是 `GetAxis(4)`，需要省略顶点循环。这里没有修改你原来的数据分析宏。

`ampt.dat` 不包含祖先/母粒子和 physical-primary 标签，Lambda 结果包含原有馈入，不能严格实施 ALICE 的初级粒子选择、母女排除、探测器重建或效率修正。K0Short 使用未衰变的 310；生成前检查输入的 K0Short 弱衰变开关为 0。

## 第一步：生成中心度刻度样本

```bash
cd /home/mima/下载/Macros/Macros/ampt_correlation
python3 run_ampt.py calibrate --events 10000 --batch-size 1000 --output results/calibration
```

每生成完一批 1000 个事件，读取并保存它们的 `b` 和 FT0C 覆盖区的带电粒子数，然后覆盖工作目录里的原始输出，继续下一批。最后一批成功后冻结刻度。第一轮只做刻度，不填依赖冻结刻度的关联图。

默认至少 **10000 个事件**才允许冻结；这是可运行的初步刻度，不代表外围和极中心尾部已经充分统计。可以根据精度需要在开始前将 `--events` 设为 100000 或更多。你之前 10 个事件约需 7 分钟，因此完整刻度可能耗时数天；这里只完成了程序与小样本验证，未自动开始这个长任务。

后台运行示例：

```bash
mkdir -p results
nohup python3 -u run_ampt.py calibrate --events 10000 --batch-size 1000 --output results/calibration > results/calibration.log 2>&1 &
tail -f results/calibration.log
```

刻度文件：`results/calibration/centrality.root`，含：

- `samples`：逐事件 `b`、`ft0c`。
- `hB`、`hFT0C`、`hFT0CVsB`：刻度样本的分布和响应关系。
- `gBCentrality`、`gFT0CCentrality`：样本经验累积分布的可视化。实际分类使用原始样本的排序查询，而不是图上的线性插值。
- `finalized=1`：刻度已冻结，允许用于关联；`events` 是刻度事件数。

中心度定义：

```text
b 中心度 = 100 × [N(b_sample < b) + 0.5 N(b_sample = b)] / N_total
FT0C 中心度 = 100 × [N(M_sample > M) + 0.5 N(M_sample = M)] / N_total
M = 最终态带电粒子数，−3.3 < η < −2.1，不加 pT 阈值
```

粒子级 FT0C 是 **ALICE 相同覆盖区和百分位方法的近似**，不是 ALICE 官方 FT0C 探测器标定：没有探测器信号、效率、触发响应和 CCDB 数据。最终粒子缺少祖先信息，因此前向计数也不是严格的 charged physical primaries。要复现官方事件迁移，需要经过验证的探测器响应/参数模型和对应标定；仅 `ampt.dat` 无法精确恢复这些信息。

前向 FT0C 统计**不使用**关联粒子的 `|η|<0.8` 限制，否则会把前向信号全部去掉。相同 M 的事件使用同一个中秩百分位，不人为随机打散；外围 M 很小时中心度分辨率有限。超出刻度样本的最大/最小值会落在最中心/最外围端，百分位限制在 `[0,100)`。

`b` 刻度也来自接受事件样本的经验 CDF，**不使用 `b²/25²`**。刻度适用于相同碰撞体系、能量、生成模型和事件接受条件。

## 第二步：先按 b 填关联图

```bash
python3 run_ampt.py analyze --events 10000 --batch-size 1000 \
  --calibration results/calibration/centrality.root \
  --centrality b --output results/correlation_b
```

得到 `results/correlation_b/AnalysisResults.root`。每 1000 个事件累积保存一次。中断后重跑**同一命令**即可续跑，`--events` 是包含已完成批次的总目标数。

## 第三步：按 FT0C 填关联图

```bash
python3 run_ampt.py analyze --events 10000 --batch-size 1000 \
  --calibration results/calibration/centrality.root \
  --centrality ft0c --output results/correlation_ft0c
```

两种中心度放在不同输出目录，不能混入同一个直方图。两条生成命令会产生独立随机样本；若要在**相同事件**上比较两种中心度，可保存一个样本文件，然后分别用下述 `--input` 模式处理。当前默认仅保留最后一批原始数据，不保存全部事件。

刻度一旦冻结不能追加事件。若要增大刻度样本，重新选择输出目录建立新刻度，并用新的关联输出目录分析，避免不同刻度的结果混合。

## 已有 ampt.dat 的用法

已有足够的最小偏置事件时，可不重新生成：

```bash
python3 run_ampt.py calibrate --input /home/mima/下载/ampt-v1_51-v2_51/Ampt-v1.51-v2.51/ana/ampt.dat \
  --output results/existing_calibration --finalize
python3 run_ampt.py analyze --input /home/mima/下载/ampt-v1_51-v2_51/Ampt-v1.51-v2.51/ana/ampt.dat \
  --calibration results/existing_calibration/centrality.root \
  --centrality ft0c --output results/existing_ft0c
```

可以多次给 `calibrate --input` 传入不同文件，最后一次加 `--finalize`。同一个文件再次提交不会重复计数；也可以对已经提交的最后一个文件补加 `--finalize` 来冻结刻度。`--input` 假设该文件与指定 `--ampt-dir/input.ampt` 的物理设置一致；文件本身不携带完整生成配置，请自行确认来源。不能反复提交内容不同但物理事件重复的子文件，这种重叠无法仅凭文件哈希识别。

小样本测试可用 `--min-calibration-events 10` 降低门槛，**这种刻度只能测试程序**。

## 文件覆盖、种子和校验点

- 默认 AMPT 路径为原来的 `/home/mima/下载/ampt-v1_51-v2_51/Ampt-v1.51-v2.51`；也可指定 `--ampt-dir`。
- 生成发生在每个输出目录的 `work/`，可执行文件和数据表链接到 AMPT 目录。只覆盖 `work/ana/` 内上一批数据，原 AMPT 的 `ana/` 和 `input.ampt` 保留。
- 工作输入沿用原模型物理参数；设置批次事件数、runtime seed 开关和各批次不同的随机种子。默认将反应平面方向随机化（输入第 30 行设 1），避免固定平面导致混合事件携带人为方位结构；不修改原输入文件。
- `logs/batch_000001.log` 等保存每批生成日志；种子、数据哈希、进度在 `state.json`；`input.original.ampt`、`input.template.ampt`、`config.snapshot.json`、`physics.json` 记录配置。
- 先生成、完整解析、原子替换 ROOT 校验点、提交批次状态，最后才能开始下一批。ROOT 内也保留批次账本，重试不会重复填图。
- 在生成过程中中断：续跑时以该批次相同种子重新生成；在分析中断：保留上一有效 ROOT 文件，重试当前批次。
- 为输出目录加进程锁。输入截断、列数错误、事件数不符或相关覆盖区出现未知 PDG ID 时明确报错并停止，不用错误批次覆盖有效图。
- 不要在同一输出目录修改物理参数、分箱、混合深度、中心度类型、刻度文件或后端实现。程序会拒绝配置不一致的续跑。
- 无需先 `sh exec &`，脚本会自行运行 AMPT；不要在它管理的 `work/` 中手工另起生成进程。

## 更改配置与验证

`config.json` 可直接编辑。若要从新 O2 配置重新导入：

```bash
python3 run_ampt.py import-config /home/mima/alice/compare/amptnd.json --output config.json
```

只导入五个物理轴、触发 pT 和混合深度，不导入无法在纯生成级实现的重建选择。所有粒子的关联接受度按本次要求设为 `|η|<0.8`。

集成测试：

```bash
python3 test_workflow.py
```

测试用可精确计数的人工粒子检查：同事件/混合事件配对、五维坐标、边界选择、两种 CDF、跨批和跨进程混合池、重复提交、ROOT 已提交而 JSON 未提交的恢复、坏文件不覆盖原结果，以及配置不一致的拒绝。

另用替代生成器实际执行两批各 1000 事件的调度，验证不同种子、只保留最后一批原始文件和续跑。替代生成器仅用于流程测试，不是 AMPT 物理验证。`validation/` 下的 10 事件真实 AMPT 测试文件也不应作为生产刻度。

当前这 10 个真实事件在 `|η|<0.8` 内没有满足 `8<=pT<15` 的触发强子，因此 `validation/smoke_b` 和 `validation/smoke_ft0c` 的关联图为空。这是小样本和触发阈值导致的，非配对代码未执行；人工样本的非零配对数已逐格验证。

# RF3 批量校验：top40 设计 + 20 条已知环肽（2026-12-24）

RF3（RoseTTAFold3）原生支持 `cyclic_chains`，是所有预测器里唯一"知道环"的。
本次批量任务（`~/rf3_batch/`，2026-12-22 22:40 → 12-23 01:08，`ALL DONE`）跑了两组：

| 组 | 数量 | 参照 | 指标 |
|---|---|---|---|
| **top40** | 40 条正式设计（c001–c040） | 各自的**设计模型**（design） | 自洽性：核心 Cα RMSD、ipTM、pLDDT、iPAE |
| **panel20** | 20 条 PDB 已知环肽 | 各自**晶体结构** | 预测准确度：核心 Cα RMSD、ipTM、pLDDT、iPAE |

## 方法

```bash
rf3 fold inputs=<json> out_dir=<out> 'cyclic_chains=[A]'
# 靶点链 B：GABARAP 115 aa（top40 复用 c001B.a3m；panel20 用 UniRef30 新搜）
# 肽链 A：单序列 a3m（de novo 序列无同源）
# 5 个扩散样本，取 rank_001 model.cif
```

## panel20：RF3 vs 晶体，对比 AF2（同为"把环当线性"的旧结果）

| | RF3 | AF2（20-panel 旧结果） |
|---|---|---|
| 核心 Cα RMSD 均值 / 中位 | **3.08 / 1.55 Å** | 6.90 / 4.89 Å |
| ≤2.0 Å | **14/20（70%）** | 3/20（15%） |
| 配对 Wilcoxon | **p = 0.0083** | — |
| Fisher（≤2 Å，OR） | **OR = 13.22, p = 0.0011** | — |
| RF3 与 AF2 核心误差排序相关 | ρ = 0.056, p = 0.82 | — |

**结论：知道环的 RF3 在已知环肽上显著优于"把环当线性"的 AF2**（中位误差 4.89 → 1.55 Å；判据内比例 15% → 70%）。

RF3 自身置信度与误差相关（panel20）：
- 肽段 pLDDT vs core：ρ = −0.755（p = 1.2e−4）
- ipTM vs core：ρ = −0.692（p = 7.3e−4）
- iPAE_n vs core：ρ = +0.687（p = 8.2e−4）

即**对已知体系，RF3 的置信度能很好地区分对错**。

## top40：RF3 vs 设计（自洽性），对比 AF2

| | RF3 | AF2 |
|---|---|---|
| 核心 Cα RMSD 均值 / 中位 | **5.58 / 3.41 Å** | 6.91 / 6.24 Å |
| ≤2.0 Å | **17/40（42%）** | 3/40（8%） |
| 配对 Wilcoxon | p = 0.128 | — |
| Fisher（≤2 Å） | **OR = 9.12, p = 5.5e−4** | — |
| RF3 与 AF2 核心误差相关 | ρ = 0.098, p = 0.55 | — |

**四判据（ipTM≥0.70 & pepLDDT≥80 & iPAE_n≤0.25 & rms_core≤2.0）用 RF3 重判，4/40 全过：**

| 候选 | 序列 | RF3 core | RF3 ipTM | RF3 pepLDDT | RF3 iPAE_n | AF2 原判 |
|---|---|---|---|---|---|---|
| **c001** | DGYYDIVTGEII | **0.48** | 0.948 | 82.4 | 0.095 | **A / PASS** |
| **c005** | RDGPILILEDGS | 1.17 | 0.943 | 81.8 | 0.109 | D |
| **c017** | ELMPGVLDFNGN | 1.04 | 0.953 | 80.5 | 0.096 | D |
| **c027** | GPIISLEDDTTI | 1.18 | 0.936 | 80.3 | 0.132 | D |

（≥3 项通过的有 18/40。）

**c040**（AF2 曾给 ipTM 0.900 / pepLDDT 90.7 的"陷阱"）：RF3 给 core **8.65 Å**、ipTM 0.870 —— 两个预测器一致判定它"核心不符"，支持原先 C 级判定的保守性。

## 解读

1. **c001 被两个独立预测器交叉支持**：AF2 core 0.81 Å、RF3 core 0.48 Å；两边的 ipTM/pLDDT/iPAE 都在高置信区。这是目前最强的 in silico 证据。
2. **RF3 对"环张开"更宽容但不放过错设计**：它依然常把 C–N 留在 2.4–4.2 Å（不是 1.33 Å），但核心误差显著下降；且对 top40 的排序与 AF2 几乎无关（ρ=0.098）→ 两者是互补而非重复的证据。
3. **对 top40 的置信度-准确度关系弱于 panel**：top40 上只有 ipTM 与核心误差弱相关（ρ=−0.318, p=0.046），pLDDT/iPAE 不显著。**已知体系上校准好的置信度，在 de novo 设计上不一定同样可靠**——这本身是值得写进报告的一条发现。
4. **候选池可以扩到 4 条**：c001、c005、c017、c027 是 RF3 判四判据全过的四条。其中 c001 同时是 AF2 唯一 A 级。
5. 残留限制：RF3 自己也没把环几何闭合到 1.33 Å；"环闭合"仍以 Rosetta PeptideCyclizeMover（800/800 @1.327–1.330 Å）为准。

## 复现

- 服务器产物：`~/rf3_batch/{top40,panel}/{in,out,logs}`、`~/rf3_batch/run.log`、`ALL_DONE`
- 本机分析：`_rf3/analyze_rf3.py` → `_rf3/tables/rf3_top40.tsv`、`rf3_panel20.tsv`；`_rf3/stats_rf3.py` → `_rf3/tables/stats_rf3.txt`
- 表格已复制进 `results/tables/rf3_*.tsv`

# RF3 阴性对照（A 打乱序列 + B 界面丙氨酸突变）

日期：2026-12-25 ・ 服务器 `~/rf3_batch/neg/`（ALL_DONE 16:42:49，12/12 rc=0，4 路并行约 27 分钟）

## 设计

| 组 | tag | 序列 | 说明 |
|---|---|---|---|
| A 打乱 | sc1 | `IGYIDVTGEYDI` | 与 c001 组成完全相同（D2 G2 Y2 I3 V T E），顺序打乱 |
| | sc2 | `IDYIGVETGYDI` | |
| | sc3 | `TGIYEDVIGYID` | |
| | sc4 | `YIGVIDTGEYDI` | |
| B 突变 | d1a | `AGYYDIVTGEII` | 界面 D1→A |
| | y3a | `DGAYDIVTGEII` | 界面 Y3→A |
| | y4a | `DGYADIVTGEII` | 界面 Y4→A |
| | y3a4a | `DGAADIVTGEII` | Y3A/Y4A 双突变 |
| | d5a | `DGYYAIVTGEII` | 界面 D5→A |
| | d5r | `DGYYRIVTGEII` | D5→R 电荷反转 |
| | i6a | `DGYYDAVTGEII` | 界面 I6→A |
| | v7a | `DGYYDIATGEII` | 界面 V7→A |

- 参照结构：c001 设计模型（`results/structures/top2/c001_design.pdb`）
- 计算：RF3（`rf3 fold ... 'cyclic_chains=[A]'`，同 top40 设置）；靶点 GABARAP MSA 复用 `~/rf3_c001/msa/c001B.a3m`
- 判据沿用 top40：`ipTM>=0.70 & pepLDDT>=80 & iPAE_n<=0.25 & rms_core<=2.0 Å`
- 数据：`results/tables/rf3_neg.tsv`；脚本 `_rf3/analyze_neg.py`

## 结果

| tag | 组 | rms_core | rms_all | rms_term | ipTM | pepLDDT | iPAE_n | 四判据 |
|---|---|---|---|---|---|---|---|---|
| d1a | B | 0.72 | 0.89 | 1.24 | 0.935 | 81.4 | 0.119 | PASS |
| d5a | B | 0.61 | 0.74 | 1.03 | 0.946 | 81.8 | 0.101 | PASS |
| d5r | B | 1.29 | 1.44 | 1.88 | 0.934 | 79.8 | 0.136 | fail（pepLDDT） |
| i6a | B | 0.71 | 0.78 | 1.01 | 0.949 | 81.9 | 0.102 | PASS |
| v7a | B | 1.41 | 1.42 | 1.52 | 0.952 | 83.2 | 0.090 | PASS |
| y3a | B | 1.14 | 1.22 | 1.47 | 0.937 | 81.8 | 0.116 | PASS |
| y3a4a | B | 1.01 | 1.06 | 1.18 | 0.940 | 80.9 | 0.114 | PASS |
| y4a | B | 0.51 | 0.65 | 0.98 | 0.946 | 82.3 | 0.098 | PASS |
| sc1 | A | 3.77 | 3.59 | 3.22 | 0.911 | 79.5 | 0.175 | fail（core+pepLDDT） |
| sc2 | A | 1.65 | 1.66 | 1.69 | 0.787 | 73.2 | 0.363 | fail（pepLDDT+iPAE） |
| sc3 | A | 10.12 | 10.51 | 11.00 | 0.720 | 72.5 | 0.415 | fail（core+pepLDDT+iPAE） |
| sc4 | A | 9.94 | 10.41 | 10.70 | 0.708 | 71.1 | 0.420 | fail（core+pepLDDT+iPAE） |

### 统计

| 指标 | B 突变 中位 | A 打乱 中位 | Mann-Whitney p |
|---|---|---|---|
| rms_core | 0.863 | 6.854 | 0.0040 |
| rms_all | 0.976 | 6.998 | 0.0040 |
| rms_term | 1.207 | 6.961 | 0.0081 |
| ipTM | 0.943 | 0.754 | 0.0084 |
| pepLDDT | 81.84 | 72.85 | 0.0040 |
| iPAE_n | 0.108 | 0.389 | 0.0040 |

- 四判据通过：B 组 **7/8**，A 组 **0/4**；Fisher 精确检验 **p=0.0101**。
- 12 条 RF3 预测的环 C–N 在 2.46–3.02 Å（与 top40 中位 2.83 一致）→ RF3 同样未把环合到 1.33 Å；环闭合仍以 Rosetta 为准。

## 解读

1. **A 组（打乱序列）被成功拦下**：0/4 通过四判据，核心 RMSD 3/4 条 >2 Å，iPAE_n、pepLDDT 显著变差 → 四判据对「序列顺序被破坏」有特异性（不是只认组成或长度）。
2. **B 组（单点/双点丙氨酸突变）几乎全部通过**（7/8）：核心 RMSD 0.51–1.41 Å、ipTM 0.93–0.95，和 c001（0.48/0.81）同档 → 单点侧链替换不改变「序列能否折成设计骨架」，四判据**测的是折叠自洽性，不是亲和力**。
3. ipTM 单独不具鉴别力：A 组 4/4 的 ipTM 也都 ≥0.70（0.708–0.911）。必须联合 pepLDDT / iPAE_n / rms_core。
4. 推论：c005、c017、c027 与 c001 的「四判据通过」应表述为「自洽性通过」，不能表述为「这一定是强结合物」。要回答亲和力问题需实验（SPR/ITC）或能量类计算（ddG 等）。

## 后续可选

- C 组：交叉靶点（panel20 环肽 vs GABARAP）——真「不结合」阴性；
- D 组：Rosetta ddG>0 设计（每骨架取 1）——「物理阴性」；
- 更激进 B 组：多位点联突（Y3A/Y4A/D5A）、界面整体敲除，再检验指标是否才掉。

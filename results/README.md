# 结果文件说明

所有表都是 **tab 分隔（TSV）**、UTF-8、第一行为表头。生成它们的是 `pipeline/run_target.sh` 的第 3–7 阶段。

---

## tables/

### `metrics_800.tsv` — 800 条设计的物理打分（Stage 3）

800 行。一条设计一行（200 骨架 × 4 轮）。

| 列 | 含义 |
|---|---|
| `file` | relaxed PDB 文件名（= 设计 ID，`<骨架>_w<k>_r<轮>_b0_d0.pdb`） |
| `peptide` / `chain_ids` | 肽链号（A）/ 全部链（AB） |
| `n_res` / `seq` | 肽长（12）/ 序列 |
| `ring_CN` | 首残基 N ↔ 末残基 C 距离（Å），环闭合判据：**1.327–1.330**，800/800 通过 |
| `dG_separated` | `InterfaceAnalyzerMover` 界面结合能估计（REU ≈ kcal/mol）。**越负越强，只用于条间排序**，不要拿绝对值和论文阈值比（SI 没给完整协议） |
| `dG_centroid` | 未启用（恒 0.000），忽略 |
| `dSASA_int` | 界面埋藏面积（Å²），典型 1000–1200；越大界面越大 |
| `nres_interface` | 界面残基数，典型 35–40（靶点 115 残基中） |
| `dhbond_unsat` | 界面未满足氢键数（越少越好） |
| `packstat` | 未计算（恒 0.000），忽略 |
| `complex_sasa` | 复合物总 SASA |
| `note` | 空 = 该条正常 |

分布：均值 **−13.29**，标准差 13.24，范围 **−32.33 … +54.55**；
**745 条 dG < 0**，55 条 ≥ 0 视为不可信/阴性，不进入候选。

### `summary_800.tsv` — 序列/结构汇总（Stage 2 产物）

800 行。

| 列 | 含义 |
|---|---|
| `target` / `round` / `backbone` / `design` | 靶点 / 第几轮 MPNN-FastRelax / 骨架名 / `b0_d0` |
| `peptide` / `n_res` | 序列 / 长度 |
| `ring_CN_A` | 环闭合 C–N 距离（Å） |
| `atoms_total` | 该 relaxed PDB 总原子数（含氢，典型 2100–2165） |
| `confidence` | 取自 ProteinMPNN fasta 头的 `confidence`（平均 log 概率，越高越好） |
| `recovery` | 取自 MPNN fasta 头的 `recovery`（与输入序列的残基相同比例） |
| `path` | 服务器原始路径，前缀已脱敏为 `<RFP_ROOT>/` |

### `clusters_342.tsv` — 聚类结果（Stage 4）

342 行 = 342 簇（簇按代表 dG 从好到差排序）。

| 列 | 含义 |
|---|---|
| `cluster` | 簇号 1–342 |
| `n_members` | 成员数（176 个单例簇、最大簇 **30** 条） |
| `rep_file` / `rep_dG` / `rep_seq` | 代表（该簇 dG 最好的设计） |
| `best_member_dG` / `worst_member_dG` | 簇内 dG 范围 |
| `max_rmsd_in_cluster` | 簇内与代表的最大 Cα RMSD（< 0.5 Å 阈值） |
| `members` | 成员骨架名，`;` 分隔 |

算法：靶点链 B 的 Cα 做 Kabsch 叠合把 800 条搬到同一参考系 → 肽链 Cα 比较时**枚举全部 12 种循环排列取最小 RMSD**（环肽没有固定起点）→ 按 dG 从好到差贪心，若与已有代表 RMSD < 0.5 Å 则归入，否则新建簇。因此**每簇代表天然是该簇 dG 最好的那条**。

### `members_800.tsv` — 800 条与簇的对应

| 列 | 含义 |
|---|---|
| `cluster` / `file` / `dG_separated` / `seq` / `cluster_size` | 同上 |

### `af2_top40.tsv` — 40 条簇代表的 AF2 置信度（Stage 5）

40 行（`--top 40`），列由 `af2_report.py` 产出。

| 列 | 含义 |
|---|---|
| `name` | `c<簇号>_<骨架>_dG<dG>_n<簇大小>` |
| `n_res` | AF2 复合物总残基数 = 131（肽 12 + 靶点 119；AF2 用的靶点是全长 GABARAP + N 端 GS） |
| `plddt` / `pep` / `tgt` | 复合物整体 / 肽段 / 靶点段的平均 pLDDT（0–100） |
| `ptm` / `iptm` | AF2 的 pTM / ipTM（0–1） |
| `ipae_A` | 肽×靶点区块 PAE 均值（Å） |
| `ipae_n` | 归一化 iPAE = `ipae_A / 32`（0–1，越小越好） |
| `verdict` | 三项判据（ipTM≥0.70 & 肽 pLDDT≥80 & iPAE 归一≤0.25）的 PASS/空 |
| `dG` / `size` | 来自聚类的 dG 与簇大小 |
| `rank_iptm` / `rank_dG` | 两个榜的排名（用以说明两榜正交） |

> Stage 5 用的是 `--num-models 1 --num-recycle 1`（CPU 省时 3–5 倍），置信度可能偏乐观；
> 只为**相对排序**足够。生产环境建议 `--num-models 5 --num-recycle 3`。

### `geom_top40.tsv` — 设计与 AF2 预测的几何一致性（Stage 6）

40 行。

| 列 | 含义 |
|---|---|
| `tag` | `c001` … `c040` |
| `rms_all12` | 靶点叠合后，肽 12 个 Cα 的 RMSD（Å） |
| `rms_no_res1` | 去掉首残基后的 RMSD |
| `rms_core` | 核心 6 个残基（3–10）Cα RMSD —— **判据用这个** |
| `res1_share_pct` | 首残基误差占总平方误差的比例（%）；高 = 偏差主要来自"线性肽表示把环拆开"的假象 |
| `max_dev` / `max_res` | 最大偏差（Å）及所在残基 |

### `final_candidates.tsv` — 最终 40 条排名（Stage 7）

| 列 | 含义 |
|---|---|
| `tag` `seq` | 簇代表 ID / 序列 |
| `dG` `ipTM` `pepLD` `iPAE_n` `rms_core` `rms_all12` `res1_share` `max_dev` `max_res` | 合并后的全部指标 |
| `cluster_n` | 簇大小 |
| `rank_*` | 各种排序名次 |
| `passed` | 过了哪几项（如 `ipTM+pepLD+iPAE+rms`） |
| `grade` | A = 四项全过；B = 三项过且 rms_core ≤ 3；C = 两项过；D = 其余 |
| `verdict` | PASS / 空 |

**唯一 A 级 = c001**：

| tag | seq | dG | ipTM | pepLD | iPAE_n | rms_core |
|---|---|---|---|---|---|---|
| c001 | DGYYDIVTGEII | −32.33 | 0.880 | 88.49 | 0.1814 | 0.81 |
| c040 | EGILDLETGEIY | −23.27 | 0.900 | 90.68 | 0.1558 | 8.74 |

### 阳性对照：20 条已知环肽（`panel20_*`）

与方法学验证相关，不是 800 条设计的一部分。

| 文件 | 内容 |
|---|---|
| `panel20_list.tsv` | 20 条 PDB ID / 肽长 / 肽序列 / 靶点长 / 靶点序列 / 晶体 C–N |
| `panel20.fa` | 喂给 AF2 的 FASTA（`>id` + `肽序列:靶点序列`，不含环信息） |
| `panel20_geom.tsv` | 逐条几何与置信度：`cryst_CN`/`af2_CN`、`rms_all`/`rms_core`/`rms_term`、`max_dev`、`pepLDDT`/`ipTM`/`iPAE_n`、`note` |
| `panel20_stats.txt` | `stats_panel.py` 的完整输出（描述统计 + 全部检验） |

详见 [docs/positive_control_20_cyclic_peptides.md](../docs/positive_control_20_cyclic_peptides.md)。

### 其他

- `final40_map.tsv` — `tag ↔ design_pdb ↔ seq`（`design_pdb` 列留空，服务器路径已去掉；要还原用 `clusters_342.tsv` 的 `rep_file`）。
- `final40_candidates.fa` — 唯一 PASS 的 c001 的 FASTA。
- `scoring_evaluation_zh.md` — 面向人的完整评价（26 KB）：总体分级、最佳候选画像、逐条理由。

---

## figures/

PyMOL 渲染（1600×1200），`c001_*` / `c040_*` 各三张：

| 文件 | 内容 |
|---|---|
| `*_1_overlay.png` | 设计模型（紫）vs AF2 预测（黄）叠合；靶点灰色卡通 |
| `*_2_surface.png` | 加了靶点分子表面 |
| `*_3_iface.png` | 结合界面放大 |

c001 的两模型几乎完全重叠；c040 明显错位（就是 `rms_core = 8.74 Å` 的直观体现）。

---

## structures/top2/

| 文件 | 说明 |
|---|---|
| `c001_design.pdb` / `c040_design.pdb` | FastRelax 后的设计模型（含氢，2125 原子；链 A = 12 肽，链 B = GABARAP 115 残基 auth 1–115） |
| `c001_af2.pdb` / `c040_af2.pdb` | AF2 预测复合物（无氢，1093 原子；链 A = 12 肽，链 B = 119 残基 = GABARAP 117 + N 端 GS） |

**两份文件的链 B 编号不同**：设计 115（auth 1–115），AF2 119（含 GS，从 1 开始）。
做 PyMOL 选择器时别混用；`geom_rmsd.py` 里用 `find_offset()` 做序列对齐，不用手工对。

800 条全量 PDB 太大（≈136 MB），未入库；在服务器 `$RFP_ROOT/pipeline/runs/gabarap/` 下，或重跑 Stage1–2。

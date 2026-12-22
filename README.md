# RFpeptides 复现：GABARAP 环肽从头设计（计算部分）

对 *De novo design of macrocyclic peptide binders*
（Rettie, Juergens, Adebomi et al., **Nature Chemical Biology** 2025, 21, 1948–1956,
doi: [10.1038/s41589-025-01929-w](https://doi.org/10.1038/s41589-025-01929-w)）
中 **RFpeptides** 流程的独立计算复现。

以人 **GABARAP**（自噬相关蛋白，PDB [7ZKR](https://www.rcsb.org/structure/7ZKR) 链 A）为靶点，从靶点结构出发，
走完 7 个计算阶段：

```
RFD3 骨架生成  →  ProteinMPNN 序列设计 ↔ FastRelax 环化精修 ×4 轮  →  PyRosetta 物理打分
      →  结构聚类  →  ColabFold / AlphaFold2 自洽性验证  →  几何一致性  →  最终候选评价
```

> ⚠️ **本仓库只做到"计算候选"。没有湿实验**（合成 / SPR / 晶体学）。
> 通过全部判据只代表"自洽 + 看起来合理"，**不等于这条肽真的能结合**。

---

## 结果一览

| 阶段 | 内容 | 规模 | 结果 |
|---|---|---|---|
| 0 靶点准备 | GABARAP，PDB 7ZKR 链 A，删去链 B 订书肽 | 115 残基（label 3–117） | 6 个 hotspot 位点 |
| 1 骨架生成 | RFD3 1.0.0（内置环形相对位置编码） | 200 个 12-肽环状骨架 + GABARAP 复合物 | 单条 5–7 分钟（28 核 CPU） |
| 2 序列设计 | ProteinMPNN ↔ FastRelax ×4 轮 | 200 × 4 = **800 条设计** | 环闭合 **800/800**，C–N = 1.327–1.330 Å |
| 3 物理打分 | PyRosetta `InterfaceAnalyzerMover` | 800 条 | 745 条 dG < 0（55 条非负剔除） |
| 4 聚类去冗余 | 靶点叠合后肽链 Cα RMSD，贪心 0.5 Å | 800 → **342 簇** | 最大簇 30 条，单例 176 个 |
| 5 自洽性验证 | ColabFold AF2-multimer v3（局部 UniRef30 MSA） | 40 个簇代表 | 2 条过 ipTM / 肽 pLDDT / iPAE 三项 |
| 6 几何一致性 | 靶点叠合后设计 vs AF2 的肽链 Cα 偏差 | 40 条 | 1 条 `rms_core ≤ 2 Å` |
| 7 最终评价 | 四项判据 + 排序 | 40 条 | **1 条 PASS（c001）**：`DGYYDIVTGEII` |

**唯一通过四条判据的候选**（[final_candidates.tsv](results/tables/final_candidates.tsv)）：

| tag | 序列 | dG (kcal/mol) | ipTM | 肽 pLDDT | iPAE 归一 | 核心 rmsd (Å) | 级别 |
|---|---|---|---|---|---|---|---|
| **c001** | `DGYYDIVTGEII` | **−32.33** | 0.880 | 88.49 | 0.1814 | 0.81 | **A（PASS）** |
| c040 | `EGILDLETGEIY` | −23.27 | 0.900 | 90.68 | 0.1558 | 8.74 | C |

> c040 说明了**为什么不能只看 AlphaFold 置信度**：它的 ipTM / pLDDT / iPAE 都比 c001 好，
> 但 AF2 预测出来的肽和设计构象差了 8.74 Å。必须叠加几何一致性这一关。
> 同时，dG 排名与 ipTM 排名在 40 条上 **Spearman ρ = −0.05**：两套指标几乎正交，谁也不能替代谁。

判据：

| 指标 | 判据 | 含义 |
|---|---|---|
| `ipTM` | ≥ 0.70 | AF2 对"界面相对位置"的置信度 |
| 肽段 `pLDDT` | ≥ 80 | 这条肽自身能不能折成确定结构 |
| `iPAE 归一` | ≤ 0.25 | 肽×靶点区块 PAE 均值 ÷ 32（论文 GABARAP 用 0.13） |
| 肽链核心 Cα `rmsd` | ≤ 2.0 Å | 靶点叠合后，AF2 预测 vs 设计构象（残基 3–10） |

---

## 仓库结构

```
.
├── README.md                    本文件
├── LICENSE                      MIT（代码）
├── CITATION.cff                 引用信息
├── pipeline/                    ★ 可执行流程（种子）
│   ├── bootstrap.sh             从零重建环境：3 个 conda env + 权重（可选 UniRef30）
│   ├── install.sh               把脚本部署到工作根 $HOME/rfpeptides
│   ├── run_target.sh            七阶段主控（断点续跑、靶点校验、并行调度）
│   ├── README.md                参数 / 输出目录 / FAQ / 与论文的差距
│   ├── scripts/                 11 个 Python 脚本（见下）
│   ├── targets/                 靶点 JSON + 自带 7ZKR.cif + 换靶点说明
│   └── ...
├── results/                     轻量结果（表格 / 图 / 头条候选结构）
│   ├── README.md                ★ 每张表每一列是什么意思
│   ├── tables/                  800 条打分、聚类、40 条 AF2 与最终排名
│   ├── structures/top2/         c001 / c040 的设计结构 + AF2 预测结构
│   └── figures/                 c001 / c040 的 PyMOL 渲染图
├── docs/                        环境重建手册（KB）、文档索引
├── env/                         3 个 conda 环境的 pip / conda 快照（纯文本）
└── .github/workflows/ci.yml     bash -n + py_compile + JSON 校验
```

`pipeline/scripts/` 一览：

| 脚本 | 作用 |
|---|---|
| `check_target.py` | 靶点 JSON 9 类预检（contig/链/编号/hotspot） |
| `prep_structure.py` | CIF → PDB 清洗（去 OXT、去氢、加 TER） |
| `run_relax.py` | PyRosetta 环化 + FastRelax（`PeptideCyclizeMover` + beta_nov16） |
| `calc_metrics.py` | `InterfaceAnalyzerMover`：dG_separated、dSASA_int、界面残基数等 |
| `cluster_designs.py` | 靶点叠合 + 循环排列枚举 + 0.5 Å 贪心聚类 |
| `af2_report.py` | 汇总 ColabFold 的 pLDDT / PAE / pTM / ipTM → 表 |
| `geom_rmsd.py` | 设计 vs AF2 的肽链 Cα 偏差（rms_all12 / rms_core / res1_share） |
| `final_report.py` | 合并全部指标 → 分级 → `final_candidates.tsv` / `打分评价.md` |
| `collect_final.py` | 汇总各轮 sequence / confidence / recovery |
| `viz_clusters.py` | 聚类结果 HTML 图 |
| `viz_clusters_mpl.py` | 聚类结果 6 张 matplotlib PNG |
| `analyze_panel.py` | 阳性对照 20 条：晶体 vs AF2 的环几何、核心/末端 RMSD、置信度对比 |
| `stats_panel.py` | 阳性对照的统计检验（单样本 t、配对 Wilcoxon、Spearman、Mann-Whitney） |

---

## 快速开始

要求：Linux（在 CentOS 7.6 / glibc 2.17 / 28 物理核 / 1 TB 内存 / **无 GPU** 上实测），
约 15 GB 磁盘（不含数据库；带数据库 ≈ 600 GB），需要外网。

```bash
git clone <repo-url> rfpeptides-gabarap-repro
cd rfpeptides-gabarap-repro/pipeline

# 1) 建环境（Miniconda + PyRosetta + RFD3/torch CPU + ColabFold + 权重）—— 约 1–2 小时
bash bootstrap.sh
#    需要做 AF2 自洽性验证时，连 UniRef30 一起装（102.9 GB 下载 → 580 GB 磁盘，+1–3 小时）
#    bash bootstrap.sh --with-db
#    已有别处的 UniRef30 库（解压+建索引过）可直接复用，不下载：
#    bash bootstrap.sh --with-db --db-src=$HOME/old_root/db
#    已有压缩包（uniref30_2302.tar.gz，102,918,187,842 B）也可放 $RFP_ROOT/db/ 再跑 --with-db，会跳过下载

# 2) 校验靶点
bash run_target.sh gabarap --check

# 3) 冒烟测试（约 15 分钟，验证通路；不跑 AF2）
bash run_target.sh gabarap --n-backbones 4 --rounds 2 --top 8 --to 4

# 4) 正式跑（约 21 小时含 AF2：骨架 6.5 h + 四轮 4.2 h + 打分 18 min + AF2 10 h / 40 条）
nohup bash run_target.sh gabarap --n-backbones 200 --rounds 4 --jobs 4 --threads 7 \
      > output/gabarap.log 2>&1 &
```

- 默认工作根目录 **`$HOME/rfpeptides`**（`export RFP_ROOT=$HOME/your_root` 可改）。
- 输出在 `$HOME/rfpeptides/output/gabarap/`，目录含义见 [pipeline/README.md](pipeline/README.md)。
- 换靶点：写一个 JSON，`bash run_target.sh mdm2 --json ~/my_work/mdm2.json --check`，见
  [pipeline/targets/README.md](pipeline/targets/README.md)。

> **注意**：`7ZKR` 链 A 在 PDBe 中有两套编号：`auth_seq_id` 1–115 与 `label_seq_id` 3–117。
> RFD3 的 contig 用 **label**（`A3-117`），hotspot 也写 label（`A48/A50/A51/A52/A62/A65`）。
> 论文正文用 auth 编号（46/48/49/50/60/63），SI 用 label。写错时 RFD3 **不会报错，只会静默偏移 2 个残基**——
> `check_target.py` 专防这一条。

---

## 复现覆盖度（与论文 Stage 对照）

| 论文 Stage | 本仓库 | 说明 |
|---|---|---|
| 0 靶点准备 | ✅ | GABARAP / 7ZKR 链 A / 6 个 hotspot |
| 1 骨架生成（RFdiffusion + 环形编码） | ✅ 等价 | **RFD3 1.0.0** 内置同一套 cyclic relative-position encoding（官方文档写明 follows RFpeptides） |
| 2 ProteinMPNN + FastRelax ×4 轮 | ✅ 同 | beta_nov16、arg_cation_pi ×3、`PeptideCyclizeMover` + FastRelax repeats=3 |
| 3 AfCycDesign 自洽性验证 | ⚠️ 替代 | **ColabFold / AF2-multimer v3**（线性肽表示，无环形编码）；只验 top 40 簇代表 |
| 4 ddG / SAP / CMS | ⚠️ 部分 | PyRosetta 2024.39 无 `sap`、`contact_molecular_surface` 打分项 → 只有 dG + 界面几何 |
| 5 聚类去冗余（0.5 Å） | ✅ 同 | 靶点叠合 + 12 种循环排列取最小 Cα RMSD，贪心聚类 |
| 6–9 合成 / SPR / 定量 / 晶体 | ❌ | 无实验条件 |
| 10 MSA 回顾性验证 | ❌ | 可用 colabfold_search 的 MSA 补 |

**规模差距**：论文 20,000 骨架 × 4 轮 = 80,000 设计；本仓库 200 × 4 = 800，**恰好 1%**，
漏斗比例与论文一致（论文 80,000 → 335 → 80 簇 → 13 合成 → 6 结合 → 2 高亲和）。

---

## 数据 / 权重 / 数据库（不进 git）

| 项目 | 大小 | 获取方式 |
|---|---|---|
| RFD3 权重 `rfd3_latest.ckpt` | 2.5 GB | `foundry install rfd3 --checkpoint-dir ckpt/`（bootstrap 自动做）；或用 `--ckpt-src=/old/ckpt` 复用旧权重（foundry 下载偶发截断，bootstrap 已加完整性检查） |
| ProteinMPNN 权重 | 6–11 MB | `foundry install proteinmpnn ligandmpnn solublempnn` |
| conda 环境（pyro / rfd3 / cf） | ≈ 11 GB | `bootstrap.sh` 重建（快照见 `env/`） |
| UniRef30 2302（AF2 的 MSA 用） | 102.9 GB 压缩 → ≈ 580 GB | `bootstrap.sh --with-db`（下载并建索引）；或 `--db-src=/old/db` 复用；或把 tar.gz 放到 `$RFP_ROOT/db/` 再跑（跳过下载） |
| 800 条 relaxed PDB | ≈ 136 MB | 在服务器 `$RFP_ROOT/pipeline/runs/gabarap/`，或重跑 Stage1–2 |
| 两个文档 PDF | 0.5 + 0.6 MB | 未随仓库发布（含内部地址，见 docs/README.md） |

**单序列模式的 AF2 不可用**：不下载 MSA 直接 `--msa-mode single_sequence` 时，
真实晶体复合物 9HGD 的 ipTM（0.060）反而低于候选（0.07–0.11），方法毫无区分力。
因此 Stage5 必须带 UniRef30 MSA；`--skip-af2` 可以跳过这一步。

对照组（校准兼负对照，均为同一套 AF2 设置）：

| 样本 | ipTM | 肽 pLDDT | 说明 |
|---|---|---|---|
| POS 9HGD（真实晶体 GAB_D23） | 0.890 | — | 阳性对照 |
| NEG scrambled（打乱序） | 0.820 | — | 只靠 ipTM 不够——打乱序也能 0.82 |
| BAD（差设计） | 0.310–0.350 | 30–38 | 阴性 |
| c001（最终候选） | 0.880 | 88.5 | 单项与阳性相当，但几何 rmsd 0.81 Å |

---

## 阳性对照：AF2 对环肽可靠性的评估（20 条已知环肽）

本仓库用 ColabFold AF2 做 Stage 5 自洽性验证，但 **AF2 的输入是线性序列、不含环信息**。
为量化这一偏差，另从 PDB 取了 **20 条有晶体结构的头尾环肽**（与本设计无关），
同样只给序列跑 AF2、再和晶体结构比：

- 核心 Cα RMSD（去掉首尾各 2 个残基）：**中位 4.89 Å**，仅 **3/20（15%）≤ 2 Å**；
- 20/20 的环都被张开（AF2 预测 C–N 5.5–32.4 Å，晶体 1.31–1.55 Å）；
- 单样本 t 检验（H0：平均核心误差 = 2.0 Å）：t=3.673，**p=0.0016**；
- 开环程度 vs 核心误差：Spearman ρ=0.526，**p=0.017**（控制肽长后 ρ_partial=0.367，p=0.12，趋势）；
- 末端误差 > 核心误差（配对 Wilcoxon p=0.0023）。

**含义**：`rms_core ≤ 2 Å` 这条判据对环肽体系**偏严**，38 条 D 级设计应理解为
「AF2 未能验证」而非「设计失败」；c001 仍是唯一四项判据全过的候选（核心 0.81 Å、
pLDDT 88.5、ipTM 0.88），但其正确性属自洽性证据，需实验验证。
详见 [docs/positive_control_20_cyclic_peptides.md](docs/positive_control_20_cyclic_peptides.md)，
输入与结果在 `results/tables/panel20_*`。

---

## 引用

论文：

> Rettie, S., Juergens, D., Adebomi, V. et al. *De novo design of macrocyclic peptide binders.*
> Nature Chemical Biology **21**, 1948–1956 (2025). https://doi.org/10.1038/s41589-025-01929-w

本仓库的引用见 [CITATION.cff](CITATION.cff)。

## 许可与致谢

- 本仓库代码：MIT（见 [LICENSE](LICENSE)）。
- 第三方工具各有自己的许可：
  - **PyRosetta** —— 学术免费、商用需购买许可（LICENSE.PyRosetta.md）。
  - **RoseTTAFold / RFdiffusion / RF3 / rc-foundry** —— BSD-3（RosettaCommons）。
  - **ProteinMPNN** —— MIT。
  - **ColabFold / AlphaFold** —— Apache 2.0 / CC-BY-4.0。
  - **PDB 7ZKR** —— 结构数据 CC0。
- 论文原文与 SI 未随仓库分发；请通过 DOI 获取。

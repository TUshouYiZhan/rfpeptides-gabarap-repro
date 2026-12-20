# RFpeptides 端到端复现流水线 v2

一个命令，把**一个靶点**跑完 RFpeptides 的完整计算流程：骨架生成 → 序列设计 → 结构精修 → 物理打分 → 聚类去冗余 → 自洽性验证 → 几何一致性 → 候选评价。

对照文献：Rettie, Juergens, Adebomi et al. *De novo design of macrocyclic peptide binders.* Nat. Chem. Biol. 2025, 21, 1948–1956. doi:10.1038/s41589-025-01929-w

---

## 一句话用法

```bash
# 试跑（约 15 分钟，验证通路）
bash run_target.sh gabarap --n-backbones 4 --rounds 2 --top 8 --to 4

# 正式跑（约 3 天，含 AF2）
nohup bash run_target.sh gabarap --n-backbones 200 --rounds 4 --jobs 4 --threads 7 \
      > output/gabarap.log 2>&1 &
```

结果全部落在 `~/rfpeptides/output/gabarap/`。

> ⚠️ **输出目录必须是纯 ASCII 路径。** RFD3 由 Hydra 驱动，override 的值里出现中文（如 `out_dir=.../靶点输出/...`）会直接抛 `OverrideParseException: LexerNoViableAltException`，Stage1 秒退、0 个骨架。脚本现在默认用 `output/`，并在 `ROOT` 下自动建一个名为 `靶点输出` 的软链指向它（只用于查看，不参与任何参数）。若自己改 `RFP_OUT`，请保持纯英文。

---

## 安装 / 升级：一条命令

```bash
git clone <repo-url> rfpeptides-gabarap-repro
cd rfpeptides-gabarap-repro/pipeline
bash install.sh --force          # ★ 全量覆盖，旧文件自动备份为 *.bak.时间戳
```

`--force` 现在是安全的：包内自带靶点结构 `targets/data/7ZKR.cif`，
`install.sh` 会把配置里的占位符 `__RFP_ROOT__` 展开成你 `$ROOT` 的真实路径，
所以覆盖后 `gabarap.json` 立刻可用，不会指向任何外部旧目录。

**它不动**：conda 环境、模型权重、UniRef30 数据库、`output/` 里的历史运行结果。

装完先校验靶点：

```bash
bash ~/rfpeptides/run_target.sh gabarap --check
```

期望看到 `结果: 通过（0 个警告）`，然后才开跑。

### 只想更新代码、保留自己改过的配置

```bash
cd ~/rfpeptides
# 在仓库根目录执行
cp pipeline/run_target.sh ~/rfpeptides/run_target.sh
cp pipeline/scripts/*.py  ~/rfpeptides/scripts/
```

---

## 换靶点：`--json` 入口

```bash
# 用自己的配置文件（任意位置），先校验再跑
bash run_target.sh mdm2 --json ~/my_work/mdm2.json --check
bash run_target.sh mdm2 --json ~/my_work/mdm2.json --n-backbones 200
```

`--check` 会检查 9 类会让 Stage1 白跑几小时的错误，包括两条 RFD3 **自己不会报错**的：
`cyclic_chains` 与 contig 推出来的肽链号不一致（肽静默不环化）、
hotspot 用了 `auth_seq_id` 而不是 `label_seq_id`（静默偏移）。
详见 `targets/README.md`。

---

## 七个阶段

| # | 阶段 | 工具 | 输入 | 输出 | 单条耗时 | 200 条总耗时 |
|---|---|---|---|---|---|---|
| 1 | 骨架生成 | RFD3 | 靶点 `.cif` + JSON | `01_backbone/*.cif.gz` | 298–438 s | ~6.5 h |
| 2 | 序列设计 ×4 轮 | ProteinMPNN + PyRosetta | 上一步 cif | `02..05_roundN/relaxout/*_relaxed.pdb` | MPNN 10 s + relax 75 s | ~4.2 h |
| 3 | 物理打分 | PyRosetta | 800 个 pdb | `06_score/metrics_all.tsv` | 18 s | ~18 min |
| 4 | 聚类去冗余 | 自写 numpy | 800 个 pdb + 打分表 | `07_cluster/clusters.tsv` | — | 30 s |
| 5 | 自洽性验证 | ColabFold (AF2) | top N 簇代表 | `08_af2/fold/*.pdb` | 15 min | 10 h / 40 条 |
| 6 | 几何一致性 | 自写 numpy | 设计 + AF2 预测 | `09_geom/rmsd_all.csv` | <1 s | 30 s |
| 7 | 候选评价 | 自写 | 全部汇总 | `10_final/打分评价.md` | — | 数秒 |

---

## 输出目录

```
output/gabarap/
├── 00_target/          靶点 JSON 副本、运行参数快照
├── 01_backbone/        RFD3 生成的骨架（全原子，含侧链与序列）
├── 02_round1/          第 1 轮
│   ├── mpnnin/         转换好的输入 pdb
│   ├── mpnnout/        MPNN 结果（*.fa + *_b0_d0.cif，只有主链）
│   ├── relaxin/        转换好的 pdb（用完即删）
│   └── relaxout/       FastRelax 结果（含氢、含侧链、环已闭合）
├── 03_round2/ … 05_round4/   同上
├── 06_score/           metrics_all.tsv（每条设计的 ddG 与界面几何）
├── 07_cluster/         clusters.tsv / members.tsv / cluster_reps.fa
├── 08_af2/             msa/ fold/ af2_summary.tsv map.tsv target_seq.txt
├── 09_geom/            rmsd_all.csv / dev_curves.tsv
├── 10_final/           ★ final_candidates.tsv / candidates.fa / 打分评价.md / 运行记录.md
├── logs/               每个阶段的日志
└── .state/             完成标记（用于断点续跑）
```

---

## 参数

| 参数 | 默认 | 说明 |
|---|---|---|
| `--n-backbones N` | 200 | 骨架数量。论文用 20,000 |
| `--rounds R` | 4 | MPNN↔FastRelax 轮数。每轮每条骨架出 1 条序列 |
| `--jobs J` | 4 | 并行进程数 |
| `--threads T` | 7 | 每个进程的线程数。`J×T` 建议 ≤ 物理核数（本机 28） |
| `--top N` | 40 | 送 AF2 的簇代表数 |
| `--from S` / `--to S` | 1 / 7 | 只跑某几段 |
| `--skip-af2` | 关 | 跳过第 5 段（没有 UniRef30 或不想等 10 小时时用） |
| `--force` | 关 | 忽略完成标记重跑 |

总设计数 = `n-backbones × rounds`。默认 200×4 = 800。

---

## 断点续跑

每个阶段完成后在 `.state/` 写一个空文件 `stageN.done`。重跑时自动跳过。

```bash
# 跑到一半断了，直接重跑同一条命令即可
bash run_target.sh gabarap --n-backbones 200 --rounds 4

# 只想重跑打分之后的
bash run_target.sh gabarap --from 3 --force

# 只想补 AF2
bash run_target.sh gabarap --from 5
```

**注意**：`--force` 会清空该阶段的完成标记但不删已有文件，所以同名产物会被覆盖。

---

## 判据与评价

`10_final/打分评价.md` 里每条候选按四项判据打分：

| 指标 | 判据 | 含义 | 谁算的 |
|---|---|---|---|
| `ipTM` | ≥ 0.70 | 界面置信度：AF2 对自己预测的结合有多大把握 | AlphaFold2 |
| `肽段 pLDDT` | ≥ 80 | 这条肽自己能不能折成一个确定的结构 | AlphaFold2 |
| `iPAE 归一` | ≤ 0.25 | 肽相对靶点的位置有多确定（论文 GABARAP 阈值 0.13） | AlphaFold2（我们算出） |
| `肽链核心 Cα rmsd` | ≤ 2.0 Å | 靶点叠合后，AF2 预测与设计构象的实际差距（残基 3–10） | 自写几何，无模型 |

分级：

| 级 | 含义 |
|---|---|
| **A** | 四项全过，直接列为最终候选 |
| **B** | 三项过且几何优（`rms_core ≤ 3 Å`），列为次选 |
| **C** | 两项过，仅记录 |
| **D** | 一项或零项，淘汰 |

另外两个辅助列：

- `ddG`（kcal/mol，负得越多越好）：Rosetta 界面分析给出的结合能估计。**只能用于条间排序，不要拿绝对值对论文阈值**——论文没给出完整的 ddG 协议命令行。
- `res1_share`（%）：首残基误差占全部平方误差的比例。**偏高说明偏差主要来自"线性肽表示把环拆开"这个假象**，而不是真实的结构分歧。

---

## 耗时预估

| 配置 | 骨架 | 设计 | 四轮 | 打分 | AF2 | 合计 |
|---|---|---|---|---|---|---|
| `--n-backbones 4 --rounds 2` | 10 min | 8 | 6 min | 1 min | 跳过 | **~20 分钟** |
| `--n-backbones 200 --rounds 4`（无 AF2） | 6.5 h | 800 | 4.2 h | 18 min | — | **~11 小时** |
| 同上 + `--top 40`（含 AF2） | — | — | — | — | 10 h | **~21 小时** |

AF2 是最大头，且**必须单进程顺序跑**（每条 15 分钟）。要缩短就减小 `--top`。

---

## 常见问题

**Q：`Stage1 没有产出任何骨架`**
看 `logs/backbone_w1.log`。最常见是 `input` 路径写错或 contig 的链名不存在。

**Q：MPNN 报 `Boolean value expected, got 'True--structure_path'`**
多行命令用 `\` 续行时反斜杠后不能有空格。本脚本内部用单行调用，不会踩这个坑；手动调试时注意。

**Q：relax 报 `Option matching -ignore_missing_residues not found`**
PyRosetta 版本差异，删掉该选项即可。

**Q：AF2 跑到一半整个进程消失，日志有 `XIO: fatal IO error 25`**
MobaXterm 的 X11 转发 + matplotlib GUI 后端所致。本脚本已 `unset DISPLAY` + `MPLBACKEND=Agg` + `setsid`，正常不会出现。手动跑时记得加这三样。

**Q：`colabfold_search` 报 `Database colabfold_envdb_202108_db does not exist`**
本脚本显式传了 `--use-env 0`，只用 UniRef30。若手动跑，加上 `--db2 "" --use-env 0`。

**Q：中文字体缺失，matplotlib 图里是方块**
服务器没装中文字体时 `viz_clusters_mpl.py` 会自动降级成英文标签。想看中文就把 `clusters.tsv` 拉回本机出图。

**Q：想换靶点**
见 `targets/README.md`，写一个 JSON 即可，脚本不用改。

---

## 与论文的差距（写报告时要交代）

| 论文环节 | 本流水线 | 差距 |
|---|---|---|
| Stage 1 RFdiffusion + 环形编码 | RFD3（内置同一套环形编码） | 换用更新的工具，原理一致 |
| Stage 2 ProteinMPNN + FastRelax ×4 | 相同 | 无 |
| Stage 3 AfCycDesign 自洽性 | 通用 AlphaFold2-multimer | **少了环形编码**，iPAE 偏大（最好 0.156 vs 论文 0.13） |
| Stage 4 ddG / SAP / CMS | **只有 ddG + 界面几何** | PyRosetta 2024.39 无 `sap` 与 `contact_molecular_surface` 打分项 |
| Stage 5 聚类 0.5 Å | 相同（枚举循环排列） | 无 |
| Stage 6–9 合成 / SPR / 晶体 | **完全未做** | 无实验条件 |
| Stage 10 MSA 回顾 | 未做 | 可用 `colabfold_search` 补 |

**最重要的一句**：本流水线验证的是"方法能跑通、指标自洽"，**不是"设计出来的肽真的能结合"**。后者只有 SPR 能回答。

---

## 从零重建环境（种子脚本 bootstrap.sh）

若服务器被清空（`~/rfpeptides` 被删），clone 本仓库后**一条命令**即可重建：

```bash
git clone <repo-url> rfpeptides-gabarap-repro
cd rfpeptides-gabarap-repro/pipeline
nohup bash bootstrap.sh > bootstrap.log 2>&1 &

# 想连 UniRef30 数据库一起装（约 100 GB 下载、580 GB 磁盘）：
nohup bash bootstrap.sh --with-db > bootstrap.log 2>&1 &
```

`bootstrap.sh` 做的事（全部幂等，断了重跑会续）：

| 步骤 | 内容 | 耗时 |
|---|---|---|
| 1 | Miniconda3 `py310_24.1.2` → `$ROOT/miniconda3` | ~2 分钟 |
| 2 | `envs/pyro`：Python 3.10 + PyRosetta 2024.39 + PyMOL | ~20 分钟 |
| 3 | `envs/rfd3`：Python 3.12 + torch 2.6.0(cpu) + rc-foundry 1.0.0 + atomworks 3.0.4 | ~30 分钟 |
| 4 | `envs/cf`：Python 3.10 + jax 0.4.30 + colabfold 1.6.2 + mmseqs | ~10 分钟 |
| 5 | 写 `env.sh` / `env_rfd3.sh` / `env_cf.sh` | 秒级 |
| 6 | 下载权重到 `ckpt/`（rfd3_latest.ckpt 2.5 GB + 3 个 MPNN） | 20–40 分钟 |
| 7 | （`--with-db` 才做）下载并索引 UniRef30 2302 | 1–3 小时 |
| 8 | `bash install.sh --force` 部署脚本 | 秒级 |
| 9 | 自检 + 打印下一步命令 | 秒级 |

常用参数：`--root=/path`（改 `$ROOT`）、`--with-db`、`--no-pyro`、`--threads=16`。

> ⚠️ 种子只含脚本和靶点结构（约 1 MB）；**环境、权重、数据库都是联网下载的**，不是离线包。
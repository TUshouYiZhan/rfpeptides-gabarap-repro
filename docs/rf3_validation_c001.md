# RF3 校验 c001（单条，2026-12-22）

> RF3（RoseTTAFold3）是三个结构预测器里**唯一原生理解环肽**的（`cyclic_chains=[A]`，输出 C–N 共价键记录）。
> 这一步只验证了我们唯一的候选 c001（`DGYYDIVTGEII`）。20 条已知环肽阳性对照和 top40 的 RF3 批量校验正在进行，结果待补。

## 输入

| 项 | 值 |
|---|---|
| 肽链 A | c001 序列 `DGYYDIVTGEII`（单序列 a3m） |
| 靶点链 B | GABARAP 115 aa（label 3–117），MSA 来自 `colabfold_search`（UniRef30，`.a3m` 499,468 B） |
| 权重 | `rf3_foundry_01_24_latest_remapped.ckpt` 3,038,876,446 B，sha256 `364EF592FD8042A9CF4176D045015190F8322F961CCCA38D891B20CA578D3BB0` |
| 环境 | rfd3 conda env（torch 2.6.0+cpu、rc-foundry 1.0.0、numba）+ `foundry` 权重 |

## 命令

```bash
source ~/rfpeptides/env_rfd3.sh
rf3 fold inputs=/home/test/rf3_c001/c001.json out_dir=/home/test/rf3_c001/out 'cyclic_chains=[A]'
```

（CPU，约 4 分钟；5 个扩散样本）

## 结果

| 指标 | RF3 | AF2（对照） | 说明 |
|---|---|---|---|
| ipTM | **0.9477** | 0.880 | |
| pTM | **0.9333** | — | |
| overall pLDDT | 0.8381 | 肽段 pLDDT 88.49 | |
| ranking_score | 0.9448 | — | |
| has_clash | false | — | |
| iPAE(A) | 3.01 Å（归一 0.0942） | 0.1814 | 同口径 /32 |
| target align Cα RMSD | 0.805 Å | 0.70 Å | 靶点对齐 |
| 肽段 all-12 Cα RMSD vs 设计 | **1.023 Å** | 2.60 Å | |
| 肽段核心 3–10 Cα RMSD vs 设计 | **0.885 Å** | 0.81 Å | |
| 环 C(last)–N(first) | 2.80 Å | 7.996 Å | 设计 1.328 Å |
| CA1–CA12 | 4.92 Å | 9.25 Å | 设计 3.823 Å |

- 5 个样本的 core RMSD = 0.662 / 0.687 / 0.793 / 0.885 / 0.887 Å（all-12 = 0.873–1.023 Å）。
- 逐残基 Cα 偏差（1→12）：1.23, 1.22, 0.79, 0.70, 0.52, 1.18, 1.30, 0.90, 0.66, 0.74, 1.15, 1.41 Å。
- chain_ptm = [0.82, 0.84]（肽链 / 靶点链），chain_pair_pae = 2.83 Å，chain_pair_pde_min = 0.32 Å。
- RF3 输出的 mmCIF 里有 `_struct_conn`（A1 ASP — A12 ILE，covale），说明它按环肽处理；但 3D 几何 C–N 距离 2.80 Å，并未真正闭环到 1.33 Å。

## 结论（n=1，仅作例证）

1. 两个独立预测器（AF2、RF3）方向一致：c001 的**核心构象与设计模型吻合**（0.81 / 0.885 Å），界面置信度高（ipTM 0.88 / 0.9477）。
2. RF3 因为知道环，iPAE 更低（0.094 vs 0.181）、肽段整体 RMSD 更小（1.02 vs 2.60）——说明 AF2 的误差有一部分来自"把环当线性肽"。
3. 但 RF3 自己也没把 C–N 几何闭合到 1.33 Å（2.80 Å）；**环闭合仍以 Rosetta（PeptideCyclizeMover，800/800 @1.327–1.330 Å）为准**。
4. 统计意义上的结论要等 20 条已知环肽 / top40 的 RF3 批量跑完。

# 文档索引

| 文件 | 内容 |
|---|---|
| [REBUILD.md](REBUILD.md) | 手工重建环境的逐步手册（bootstrap.sh 的"可读版"）：三套 conda env 的包清单与安装顺序、PyRosetta wheel、权重下载、UniRef30 数据库、踩坑表 |
| [positive_control_20_cyclic_peptides.md](positive_control_20_cyclic_peptides.md) | **阳性对照（20 条已知环肽）**：AF2 无环信息时对环肽核心构象的误差分布 + 假设检验（t 检验 p=0.0016、Wilcoxon p=0.0023、Spearman ρ=0.53）。用来评估 `rms_core ≤ 2 Å` 判据对环肽体系的可靠性 |
| [positive_control_9HGD.md](positive_control_9HGD.md) | 单条 9HGD（GAB_D23）阳性对照（n=1，结论已被 20 条面板修正，保留作参考） |
| [rf3_validation_c001.md](rf3_validation_c001.md) | RF3（原生支持 `cyclic_chains`）对 c001 的单条校验（n=1；批量结果见下一行） |
| [rf3_batch_validation.md](rf3_batch_validation.md) | **RF3 批量校验**：panel20（RF3 core 中位 1.55 Å、14/20 ≤2 Å，配对 Wilcoxon p=0.0083，显著优于 AF2 的 4.89 Å / 3/20）+ top40（core 中位 3.41 Å、17/40 ≤2 Å；RF3 四判据全过 4 条：c001/c005/c017/c027） |
| [rf3_negative_controls.md](rf3_negative_controls.md) | **RF3 阴性对照**：A 打乱序列（0/4 通过四判据）+ B 界面丙氨酸突变（7/8 通过），Fisher p=0.0101；说明四判据测「折叠自洽性」不是「亲和力」 |

## 未随仓库发布的两份 PDF

开发过程里生成过两份中文 PDF（都很小，但正文里带着开发时的**内网服务器地址、端口与账号**，未脱敏）：

- `manual_RFD3-MPNN-PyRosetta.pdf`（13 页，三工具操作手册）
- `records_Rosetta_dG.pdf`（11 页，800 条打分的执行记录）

脱敏/重新生成之前先不放进仓库；需要的话可以：

1. 用 `results/tables/scoring_evaluation_zh.md` 看结果摘要（已入库）；
2. 或者在本机改掉地址后重新导出，放到本目录。

## 计划中

- `REPORT.md` — 20–30 页复现报告（研究背景 / 方法 / 流程 / 结果 / 讨论 / 局限 / 结论）

# 文档索引

| 文件 | 内容 |
|---|---|
| [REBUILD.md](REBUILD.md) | 手工重建环境的逐步手册（bootstrap.sh 的"可读版"）：三套 conda env 的包清单与安装顺序、PyRosetta wheel、权重下载、UniRef30 数据库、踩坑表 |

## 未随仓库发布的两份 PDF

开发过程里生成过两份中文 PDF（都很小，但正文里带着开发时的**内网服务器地址、端口与账号**，未脱敏）：

- `manual_RFD3-MPNN-PyRosetta.pdf`（13 页，三工具操作手册）
- `records_Rosetta_dG.pdf`（11 页，800 条打分的执行记录）

脱敏/重新生成之前先不放进仓库；需要的话可以：

1. 用 `results/tables/scoring_evaluation_zh.md` 看结果摘要（已入库）；
2. 或者在本机改掉地址后重新导出，放到本目录。

## 计划中

- `REPORT.md` — 20–30 页复现报告（研究背景 / 方法 / 流程 / 结果 / 讨论 / 局限 / 结论）

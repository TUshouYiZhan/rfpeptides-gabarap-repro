# 环境快照说明

本目录只有**文本快照**（conda list + pip freeze），没有环境本体、权重或数据库——
那些由 [pipeline/bootstrap.sh](../pipeline/bootstrap.sh) 联网重建。

快照导出时间：2026-12-20；来源：实际产出 `results/` 的那台服务器（CentOS 7.6 / glibc 2.17 / 28 物理核 / 1007 GB 内存 / **无 GPU**）。

## 三套环境

| 环境 | 用途 | Python | 关键包 | 快照文件 |
|---|---|---|---|---|
| `pyro` | PyRosetta 打分 / 精修；PyMOL、matplotlib | 3.10.19 | `pyrosetta 2024.39+release.59628fb`、`pymol-open-source 3.1.0`、`numpy 2.2.6` | `pyro.conda.txt` / `pyro.pip.txt` |
| `rfd3` | RFD3 骨架生成 + ProteinMPNN | 3.12.9 | `torch 2.6.0+cpu`、`rc-foundry 1.0.0`、`atomworks 3.0.4`、`biotite 1.6.0`、`lightning 2.6.6`、`hydra-core 1.3.8`、`numpy 2.3.5` | `rfd3.conda.txt` / `rfd3.pip.txt` |
| `cf` | ColabFold（AF2-multimer）+ mmseqs | 3.10.22 | `colabfold 1.6.2`、`alphafold-colabfold 2.3.18`、`jax/jaxlib 0.6.2`、`ml-dtypes 0.5.1`、`mmseqs2 20.ae60e`、`scipy 1.15.3` | `cf.conda.txt` / `cf.pip.txt` |

> `bootstrap.sh` 安装时固定的是 `jax[cpu]==0.4.30` / `ml-dtypes==0.4.1`（当时验证过的组合）；
> 上表取自实测能跑通的服务器环境，**两者都能运行 colabfold 1.6.2**。
> 若遇到依赖冲突，以本目录快照为准手工对齐版本即可。

## 怎么重新导出快照

```bash
for e in pyro rfd3 cf; do
  conda list -n $e                         > env/$e.conda.txt
  $HOME/rfpeptides/miniconda3/envs/$e/bin/python -m pip freeze > env/$e.pip.txt
done
```

快照里 `@ file:///home/conda/feedstock_root/...` 这类条目是 conda-forge 包在 pip 里的元数据，
正常；`<RFP_ROOT>` 是把原路径脱敏后的占位符。

## 为什么版本这么老

CentOS 7 的 **glibc 2.17** 是硬限制：
- Miniconda 只能用 `py310_24.1.2` 版（新版安装器要 glibc ≥ 2.28）；
- **PyRosetta 必须用 `linux` 变体**（`ubuntu` 变体要 `GLIBC_2.27`，装完 import 即报错）；
- gcc 4.8.5 + cmake 3.17.5 编不了任何现代包 → pip 必须 `--only-binary=:all:`，
  C++ 依赖走 `conda-forge`（`biotite`、`pyarrow`、`pillow`、`dm-tree` 等）。

更细的手工步骤与踩坑表见 [docs/REBUILD.md](../docs/REBUILD.md)。

## 本机（Windows 开发侧）

只是写脚本/看结果用，不参与运行：
- Windows 11，Python 3.13（`D:\program\py\python.exe`，有 `fitz`、`numpy`、`pandas`、`matplotlib`）
- PyMOL 3.1.6.1（`D:\program\pymol\bin\`）——**只用于本地看图**（注意：Windows PyMOL 的 PyMOL 3D 渲染较慢）
- Git（建议 `git config core.autocrlf input` 防止 `.sh` 被改成 CRLF）

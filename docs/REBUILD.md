# 环境自动重建手册（REBUILD）

> 目标：在一台干净的 CentOS 7 机器上，从零恢复 `~/rfpeptides/` 的全部运行环境。
> 主机特征（本机实测）：CentOS 7 (Core)、glibc 2.17、gcc 4.8.5、CMake 3.17.5、
> 56 逻辑核 / 28 物理核、1007 GB 内存、无 GPU、无 sudo、外网可达但慢。
> 全部操作在 `~/rfpeptides/` 下，**不使用 `conda init`**（共用账号，避免污染 `~/.bashrc`）。

---

## 0. 总览

| 环境 | Python | 用途 | 体积 |
|---|---|---|---|
| `pyro` | 3.10 | PyRosetta + PyMOL | 4.1 GB |
| `rfd3` | 3.12 | RFD3 生成 + ProteinMPNN + 打分 | 2.1 GB |
| `cf` | 3.10 | ColabFold / AlphaFold2 | 1.0 GB |

**三条铁律：**

1. **glibc 2.17 太旧** → Miniconda 必须用 `py310_24.1.2`，不能用最新版；PyRosetta 必须用 `linux` 变体而非 `ubuntu` 变体。
2. **gcc 4.8.5 编不了新包** → pip 输出里出现 `Downloading xxx.tar.gz` 就是在现场编译，**必失败**。凡是带 C 扩展的包一律走 `conda-forge`。
3. **pip 总是选最新版** → 最新版往往只用新工具链编译。必须主动钉住还提供 `cp310/cp312 manylinux2014` 轮子的旧版本，或用 `pip install --only-binary=:all:` 强制"宁可报错也不编译"。

---

## 1. 安装 Miniconda（一次性）

```bash
cd ~/rfpeptides

# 关键：不能用最新版（要求 glibc 2.28）
curl -O https://mirrors.tuna.tsinghua.edu.cn/anaconda/miniconda/Miniconda3-py310_24.1.2-0-Linux-x86_64.sh

bash Miniconda3-py310_24.1.2-0-Linux-x86_64.sh -b -p ~/rfpeptides/miniconda3

# 验证
~/rfpeptides/miniconda3/bin/python --version
# 期望：Python 3.10.x
```

> ⚠️ 装好后**不要** `conda update -n base conda`——会把 base Python 升到 3.12/3.13，再次触发 glibc 报错。

因为不能 `conda init`，所以每个环境配一个激活脚本。先建公共入口：

```bash
cat > ~/rfpeptides/env.sh <<'EOF'
source ~/rfpeptides/miniconda3/etc/profile.d/conda.sh
conda activate pyro
EOF

cat > ~/rfpeptides/env_rfd3.sh <<'EOF'
source ~/rfpeptides/miniconda3/etc/profile.d/conda.sh
conda activate rfd3
export OMP_NUM_THREADS=16
export LD_LIBRARY_PATH=$CONDA_PREFIX/lib:$LD_LIBRARY_PATH
export FOUNDRY_CHECKPOINT_DIRS=$HOME/rfpeptides/ckpt
EOF

cat > ~/rfpeptides/env_cf.sh <<'EOF'
source ~/rfpeptides/miniconda3/etc/profile.d/conda.sh
conda activate cf
EOF
```

**每次开新终端都要 `source` 一次**（例如 `source ~/rfpeptides/env_rfd3.sh`）。

---

## 2. pyro 环境（PyRosetta + PyMOL）

```bash
source ~/rfpeptides/miniconda3/etc/profile.d/conda.sh

conda create -n pyro python=3.10 -y
conda activate pyro

# PyRosetta：必须用 linux 变体（按 CentOS 7 编译，兼容 glibc 2.17）
# ubuntu 变体需要 GLIBC_2.27，会报 "version 'GLIBC_2.27' not found"
cd ~/rfpeptides
curl -O https://graylab.jhu.edu/download/PyRosetta4/archive/release/PyRosetta4.Release.python310.linux.wheel/pyrosetta-2024.39+release.59628fb-cp310-cp310-linux_x86_64.whl

# 1312 MB，实测 220 KB/s 约 100 分钟；可用 aria2c 16 线程加速到 3.5 MB/s
pip install --no-cache-dir ./pyrosetta-2024.39+release.59628fb-cp310-cp310-linux_x86_64.whl

# PyMOL（开源版，无许可证问题）
conda install -c conda-forge -y pymol-open-source

# 验证
python -c "import pyrosetta; pyrosetta.init('-mute all'); print('PyRosetta OK')"
pymol -cq -d "print('PyMOL OK')"
```

**踩坑记录：**

| 报错 | 原因 | 解法 |
|---|---|---|
| `Could not find PyRosetta wheel for 'windows'` | PyRosetta 无原生 Windows 版 | 只能在 Linux 跑 |
| `GLIBC_2.27 not found` | 装了 `ubuntu` 变体 | 换 `linux` 变体 |
| `CMake 3.24 or higher is required` | 装了源码包 | 只用预编译 whl |

---

## 3. rfd3 环境（RFD3 + ProteinMPNN）

```bash
source ~/rfpeptides/miniconda3/etc/profile.d/conda.sh
conda create -n rfd3 python=3.12 -y
conda activate rfd3
```

### 3.1 先装 torch（唯一需要编译的二进制，走官方 CPU 轮子）

```bash
pip install torch==2.6.0 --index-url https://download.pytorch.org/whl/cpu
python -c "import torch; print(torch.__version__, torch.get_num_threads())"
```

> 注意：`rc-foundry 1.0.0` 的元数据声明 `torch>=2.11`，但 **torch 2.6.0 实测可用**（torch 2.11 没有 glibc 2.17 的轮子）。

### 3.2 再用 conda 装所有带 C 扩展的包

**这一步是整个重建的关键**——把会编译的包全部用 conda 装好，之后 pip 就会认为"已满足"而不去编译。

```bash
conda install -c conda-forge -y \
  "numpy>=2.0,!=2.5.0" \
  "pandas>=2.0" \
  scipy \
  dm-tree \
  "biotite=1.6.0" \
  pyarrow \
  pillow \
  rdkit
```

**为什么必须钉 `biotite=1.6.0`**：`atomworks 3.0.4` 要求 `biotite==1.6.0`；conda-forge 有带 `py312` 的构建，pip 装的 `biotite 2.0.0` 反而会让 atomworks 报错。

### 3.3 装 rc-foundry 与 atomworks

```bash
pip install "rc-foundry[rfd3]"

# atomworks 必须精确钉 3.0.4（rc-foundry 要求 <3.1）
pip install "atomworks[ml]==3.0.4" --no-deps
```

> 不要装 `[rf3]` extra——它会拉 `cuequivariance-ops-cu12`（CUDA 库）+ 要求 `torch>=2.11`，在无 GPU + glibc 2.17 上无解。

### 3.4 权重

```bash
mkdir -p ~/rfpeptides/ckpt

# 方式 A：从官方下（2.5 GB）
foundry install rfd3 --checkpoint-dir ~/rfpeptides/ckpt

# 方式 B：从已备份的机器 scp 过来（快）
# scp -P <SSH_PORT> rfd3_latest.ckpt <USER>@<SERVER>:~/rfpeptides/ckpt/

# ProteinMPNN 三个权重（每个 6.4 MB）
foundry install proteinmpnn --checkpoint-dir ~/rfpeptides/ckpt
foundry install ligandmpnn  --checkpoint-dir ~/rfpeptides/ckpt
foundry install solublempnn --checkpoint-dir ~/rfpeptides/ckpt
```

> `foundry install mpnn` 是**错的**，会报 `Unknown model 'mpnn'`。正确的名字是 `proteinmpnn` / `ligandmpnn` / `solublempnn`。

### 3.5 验证

```bash
cd ~/rfpeptides
python - <<'PY'
import importlib
mods = ["numpy","pandas","scipy","torch","atomworks","hydra","omegaconf",
        "einops","einx","jaxtyping","beartype","assertpy","tree","biotite",
        "lightning","opt_einsum","rich","rootutils","toolz","typer",
        "zstandard","tqdm","loralib","environs","rdkit","rfd3"]
ok, miss = [], []
for m in mods:
    try:
        importlib.import_module(m); ok.append(m)
    except Exception as e:
        miss.append((m, str(e)[:70]))
print("已装 %d / 缺 %d" % (len(ok), len(miss)))
for m, e in miss: print("  缺:", m, e)
PY
```

**期望：26 个全绿，缺 0 个。**

---

## 4. cf 环境（ColabFold / AlphaFold2）

```bash
source ~/rfpeptides/miniconda3/etc/profile.d/conda.sh
conda create -n cf python=3.10 -y
conda activate cf
```

### 4.1 顺序很重要：先钉 jax 的编译依赖

**直接 `pip install colabfold[alphafold]` 会在 4 个包上连续失败**（dm-tree / ml_dtypes / pandas / pillow，全是 CMake 版本或 gcc C99 问题）。

```bash
# 第一步：先把 ml_dtypes 钉在一个有预编译轮子的版本
pip install --only-binary=:all: "ml-dtypes==0.4.1"

# 第二步：装 jax（此时依赖已满足，不会升级 ml_dtypes）
pip install --only-binary=:all: "jax[cpu]==0.4.30"

# 第三步：conda 装会编译的包
conda install -c conda-forge -y dm-tree pillow "pandas>=2.2,<3"

# 第四步：装 colabfold
pip install --only-binary=:all: "colabfold[alphafold]"

# 验证
colabfold_batch --help | head -15
python -c "import jax; print('jax', jax.__version__)"
```

**踩坑记录：**

| 报错 | 原因 | 解法 |
|---|---|---|
| `CMake 3.18 or higher is required`（ml_dtypes） | 源码编译 Eigen 需要新 CMake | 钉 `ml-dtypes==0.4.1` |
| `Compiler cython cannot compile programs`（pandas） | gcc 4.8.5 不支持所需 C 标准 | conda-forge 装 |
| `'for' loop initial declarations are only allowed in C99 mode`（pillow） | gcc 默认 gnu89 | conda-forge 装 |
| `CMake 3.24 or higher is required`（dm-tree） | 同上 | conda-forge 装 |
| `PackagesNotFoundError: jax=0.4.30` | conda-forge 的 jax 版本体系与 PyPI 不同步 | 不带版本号，让 solver 自己挑 |

### 4.2 权重与数据库

```bash
# 模型权重（约 3.9 GB，首次运行时自动下载到 ~/.cache/colabfold）
colabfold_batch --help > /dev/null    # 触发一次

# MSA 数据库（UniRef30，102.9 GB 压缩包）
# 注意：下载文件名**没有** _db 后缀
#   ✅ https://wwwuser.gwdg.de/~compbiol/colabfold/uniref30_2302.tar.gz
#   ❌ https://wwwuser.gwdg.de/~compbiol/colabfold/uniref30_2302_db.tar.gz  → 404
mkdir -p ~/rfpeptides/colabfold_db
cd ~/rfpeptides/colabfold_db
# 服务器直连约 0.5 MB/s（61 小时），建议本地分段下载后上传
tar -xzvf uniref30_2302.tar.gz
```

> **应急替代**：只有少量已知 UniProt 靶点时，可以不下载数据库，直接从
> AlphaFold DB 取预计算 MSA：
> `https://alphafold.ebi.ac.uk/files/msa/AF-<UNIPROT>-F1-msa_v6.a3m`
> （GABARAP 是 `AF-O95166-F1-msa_v6.a3m`）
> 再用 `scripts/build_complex_a3m.py` 拼成复合物 a3m 喂给 colabfold。

---

## 5. 恢复代码

```bash
cd ~/rfpeptides
# 用仓库里的脚本覆盖（在仓库根目录执行）
cp -f pipeline/*.sh . && cp -f pipeline/scripts/*.py scripts/
chmod +x *.sh scripts/*.py pipeline/*.py 2>/dev/null
```

---

## 6. 一键自检

```bash
cat > ~/rfpeptides/selfcheck.sh <<'EOF'
#!/bin/bash
echo "===== 系统 ====="
python3 --version
echo "===== pyro ====="
source ~/rfpeptides/env.sh
python -c "import pyrosetta; pyrosetta.init('-mute all'); print('pyro OK')" 2>&1 | tail -1
which pymol && echo "pymol OK"
echo "===== rfd3 ====="
source ~/rfpeptides/env_rfd3.sh
python -c "import rfd3, atomworks; print('rfd3 OK')"
which rfd3 && which mpnn
ls -lh ~/rfpeptides/ckpt/
echo "===== cf ====="
source ~/rfpeptides/env_cf.sh
colabfold_batch --help > /dev/null && echo "colabfold OK"
echo "===== 磁盘 ====="
du -sh ~/rfpeptides/* 2>/dev/null | sort -h | tail -8
EOF
chmod +x ~/rfpeptides/selfcheck.sh
bash ~/rfpeptides/selfcheck.sh
```

---

## 7. 体积参考（实测）

| 项目 | 大小 |
|---|---|
| `miniconda3/`（base + 3 envs） | **11 GB** |
| └ `envs/pyro` | 4.1 GB |
| └ `envs/rfd3` | 2.1 GB |
| └ `envs/cf` | 1.0 GB |
| └ `base` | ~3.8 GB |
| `ckpt/`（rfd3_latest 2.5 GB + MPNN 三个） | **2.6 GB** |
| `pipeline/`（800 条设计全量） | 542 MB |
| PyRosetta whl（可删） | 1.3 GB |
| Miniconda 安装包（可删） | 342 MB |
| `~/.cache/colabfold`（权重） | 3.9 GB |
| `colabfold_db/`（UniRef30） | 102.9 GB |

**结论：环境约 11 GB，可重建；真正不可替代的只有 `scripts/` + `pipeline/` + 结果表，不到 1 MB。**

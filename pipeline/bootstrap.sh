#!/bin/bash
# =============================================================================
#  bootstrap.sh -- 种子脚本：在一台全新的 Linux 账号上从零重建 RFpeptides 复现环境
#
#   用法:
#     bash bootstrap.sh              # conda 环境 + 权重 + 脚本（不含数据库）
#     bash bootstrap.sh --with-db    # 再加 UniRef30 2302（~100 GB 下载 / 580 GB 磁盘）
#     RFP_ROOT=/some/dir bash bootstrap.sh
#     bash bootstrap.sh --root=/some/dir
#     bash bootstrap.sh --db-src=/old/db  # 直接复用已建好的 UniRef30 数据库（符号链接，不下载）
#     bash bootstrap.sh --ckpt-src=/old/ckpt  # 从旧 root 直接复用模型权重（foundry 下载偶发截断）
#     bash bootstrap.sh --with-rf3   # 再下载 RF3 预测权重（~3.0 GB，用于环肽复合物结构校验）
#     bash bootstrap.sh --no-pyro    # 不装 PyRosetta（只装 RFD3/MPNN + ColabFold）
#     bash bootstrap.sh --threads=16 # 默认 OMP 线程数
#
#   全部步骤幂等：已存在的环境/权重/文件会跳过，可随时 Ctrl+C 后重跑续装。
#   预计耗时（56 核机器、网速正常）: 环境 40-70 分钟 + 权重 20-40 分钟
#   预计磁盘: 环境 ~11 GB + 权重 2.6 GB + 数据库 580 GB（--with-db）
#
#   为什么必须是这个组合（踩过的坑，不要随意改版本）:
#     - CentOS 7 glibc 2.17：Miniconda 只能用 py310_24.1.2（更新的要求 glibc 2.28）
#     - PyRosetta wheel 必须用 linux 变体（ubuntu 变体要 GLIBC_2.27，会 not found）
#     - gcc 4.8.5 编不了新包：带 C 扩展的包一律走 conda-forge 或预编译 wheel
#     - 不要安装 rc-foundry[rf3]：会拉 cuequivariance-ops-cu12 且要求 torch>=2.11
#     - atomworks 必须 <3.1；biotite 必须 1.6.0；torch 用 2.6.0(cpu) 实测可用
# =============================================================================
set -u

ROOT="${RFP_ROOT:-$HOME/rfpeptides}"
WITH_DB=0
WITH_RF3=0
DB_SRC=""
CKPT_SRC=""
WITH_PYRO=1
THREADS="${RFP_THREADS:-16}"

for a in "$@"; do
  case "$a" in
    --with-db)    WITH_DB=1 ;;
    --with-rf3)   WITH_RF3=1 ;;
    --db-src=*)   DB_SRC="${a#--db-src=}"; WITH_DB=1 ;;
    --ckpt-src=*) CKPT_SRC="${a#--ckpt-src=}" ;;
    --no-pyro)    WITH_PYRO=0 ;;
    --root=*)     ROOT="${a#--root=}" ;;
    --threads=*)  THREADS="${a#--threads=}" ;;
    -h|--help)    sed -n '2,26p' "$0"; exit 0 ;;
    *) echo "未知参数: $a" >&2; exit 2 ;;
  esac
done

SRC=$(cd "$(dirname "$0")" && pwd)
CONDA="$ROOT/miniconda3"
DL="$ROOT/download"

say()  { printf '\n[%s] %s\n' "$(date '+%H:%M:%S')" "$*"; }
die()  { echo "ERROR: $*" >&2; exit 1; }

# 远端文件大小（字节）；拿不到就返回空
remote_size() {
  curl -sIL "$1" | tr -d '\r' | awk 'tolower($1)=="content-length:"{v=$2} END{print v}'
}

# 下载器：有 aria2c 就多连接续传，否则 curl -C - 断点续传。
# 两个关键点：
#   1) 下载完才写 <out>.ok 标记 —— 半截文件不会被当成"已存在"跳过
#   2) 循环重试：curl 退出码 18（连接中断）不在 --retry 的自动重试范围里，
#      必须由 shell 自己循环续传
fetch() {  # $1=url  $2=保存路径
  url="$1"; out="$2"; try=0; ok=0
  if [ -s "$out" ] && [ -f "$out.ok" ]; then
    echo "  [skip] $(basename "$out") 已存在 ($(du -h "$out" | cut -f1))"
    return 0
  fi
  mkdir -p "$(dirname "$out")"
  if [ -s "$out" ]; then
    rs=$(remote_size "$url")
    ls=$(stat -c %s "$out" 2>/dev/null || echo 0)
    if [ -n "$rs" ] && [ "$ls" = "$rs" ]; then
      touch "$out.ok"
      echo "  [skip] $(basename "$out") 下载完整 ($(du -h "$out" | cut -f1))"
      return 0
    fi
    echo "  [resume] $(basename "$out") 已有 $(du -h "$out" | cut -f1)，断点续传 ..."
  fi
  while [ "$try" -lt 10 ]; do
    try=$((try+1))
    if command -v aria2c >/dev/null 2>&1; then
      aria2c -x 16 -s 16 -k 1M -c --allow-overwrite=true --auto-file-renaming=false \
        -d "$(dirname "$out")" -o "$(basename "$out")" "$url" && ok=1 && break
    else
      curl -L --fail --retry 2 -C - -o "$out" "$url" && ok=1 && break
    fi
    echo "  [retry $try/10] $(basename "$out") 下载中断，5 秒后续传 ..."
    sleep 5
  done
  [ "$ok" = 1 ] || { echo "ERROR: 下载失败（已重试 10 次）: $url"; return 1; }
  touch "$out.ok"
  echo "  [ok]   $(basename "$out") ($(du -h "$out" | cut -f1))"
}

echo "=============================================="
echo " RFpeptides 环境 bootstrap"
echo " ROOT   : $ROOT"
echo " 包目录 : $SRC"
echo " PyRosetta : $([ "$WITH_PYRO" = 1 ] && echo 装 || echo 跳过)"
echo " 数据库 : $([ "$WITH_DB" = 1 ] && echo '会下载并建索引 (~100GB 下载 / 580GB 磁盘)' || echo '跳过 (--with-db 才装)')"
echo "=============================================="
echo "系统: $(uname -srm)  glibc: $(ldd --version 2>/dev/null | head -1 | awk '{print $NF}')"
echo "磁盘: $(df -h "$HOME" 2>/dev/null | tail -1)"

mkdir -p "$ROOT" "$ROOT/ckpt" "$ROOT/db" "$ROOT/logs" "$ROOT/download"

# 若旧环境存在则提示一下（不会去动它）
if [ -d "$CONDA/envs" ]; then
  echo "检测到已有 conda 环境："
  ls -1 "$CONDA/envs" 2>/dev/null | sed 's/^/  - /'
  echo "（已存在的环境/权重会跳过，不会重装）"
fi

# ---------- 1. Miniconda ----------
say "1. Miniconda3 (py310_24.1.2)"
if [ -x "$CONDA/bin/conda" ]; then
  echo "  [skip] $CONDA 已存在"
else
  SH="$DL/Miniconda3-py310_24.1.2-0-Linux-x86_64.sh"
  fetch "https://mirrors.tuna.tsinghua.edu.cn/anaconda/miniconda/Miniconda3-py310_24.1.2-0-Linux-x86_64.sh" "$SH" \
    || fetch "https://repo.anaconda.com/miniconda/Miniconda3-py310_24.1.2-0-Linux-x86_64.sh" "$SH" \
    || die "Miniconda 下载失败"
  bash "$SH" -b -p "$CONDA" > "$ROOT/logs/miniconda.log" 2>&1 \
    || die "Miniconda 安装失败，见 $ROOT/logs/miniconda.log"
  echo "  [ok]   $CONDA"
fi
CONDA_BIN="$CONDA/bin/conda"

# ---------- 2. pyro 环境 ----------
if [ "$WITH_PYRO" = 1 ]; then
  say "2. conda env pyro (PyRosetta + PyMOL)"
  if [ ! -x "$CONDA/envs/pyro/bin/python" ]; then
    "$CONDA_BIN" create -y -p "$CONDA/envs/pyro" python=3.10 > "$ROOT/logs/env_pyro.log" 2>&1 \
      || die "创建 pyro 环境失败，见 $ROOT/logs/env_pyro.log"
    echo "  [ok]   环境已创建"
  else
    echo "  [skip] pyro 环境已存在"
  fi

  if "$CONDA/envs/pyro/bin/python" -c "import pyrosetta" >/dev/null 2>&1; then
    echo "  [skip] PyRosetta 已装"
  else
    WH="$DL/pyrosetta-2024.39+release.59628fb-cp310-cp310-linux_x86_64.whl"
    fetch "https://graylab.jhu.edu/download/PyRosetta4/archive/release/PyRosetta4.Release.python310.linux.wheel/pyrosetta-2024.39+release.59628fb-cp310-cp310-linux_x86_64.whl" "$WH" \
      || die "PyRosetta wheel 下载失败"
    "$CONDA/envs/pyro/bin/pip" install --no-cache-dir "$WH" > "$ROOT/logs/pyrosetta.log" 2>&1 \
      || die "PyRosetta 安装失败，见 $ROOT/logs/pyrosetta.log"
    echo "  [ok]   PyRosetta"
  fi

  if "$CONDA/envs/pyro/bin/python" -c "import pymol" >/dev/null 2>&1; then
    echo "  [skip] PyMOL 已装"
  else
    echo "  安装 pymol-open-source (conda-forge) ..."
    "$CONDA_BIN" install -y -p "$CONDA/envs/pyro" -c conda-forge pymol-open-source \
      >> "$ROOT/logs/env_pyro.log" 2>&1 \
      || echo "  [warn] PyMOL 安装失败（不影响流水线）"
  fi
fi

# ---------- 3. rfd3 环境 ----------
say "3. conda env rfd3 (RFD3 + ProteinMPNN)"
if [ ! -x "$CONDA/envs/rfd3/bin/python" ]; then
  "$CONDA_BIN" create -y -p "$CONDA/envs/rfd3" python=3.12 > "$ROOT/logs/env_rfd3.log" 2>&1 \
    || die "创建 rfd3 环境失败"
  echo "  [ok]   环境已创建"
else
  echo "  [skip] rfd3 环境已存在"
fi
RF_PIP="$CONDA/envs/rfd3/bin/pip"

if "$CONDA/envs/rfd3/bin/python" -c "import torch" >/dev/null 2>&1; then
  echo "  [skip] torch 已装"
else
  echo "  安装 torch 2.6.0+cpu ..."
  "$RF_PIP" install torch==2.6.0 --index-url https://download.pytorch.org/whl/cpu \
    >> "$ROOT/logs/env_rfd3.log" 2>&1 || die "torch 安装失败"
fi

if "$CONDA/envs/rfd3/bin/python" -c "import rfd3" >/dev/null 2>&1; then
  echo "  [skip] rc-foundry / rfd3 已装"
else
  echo "  conda-forge: numpy / pandas / scipy / dm-tree / biotite=1.6.0 / pyarrow / pillow / rdkit / numba ..."
  "$CONDA_BIN" install -y -p "$CONDA/envs/rfd3" -c conda-forge \
    "numpy>=2.0,!=2.5.0" "pandas>=2.0" scipy dm-tree "biotite=1.6.0" pyarrow pillow rdkit numba \
    >> "$ROOT/logs/env_rfd3.log" 2>&1 || echo "  [warn] 部分 conda 包安装失败，继续"

  echo "  pip: rc-foundry[rfd3] (--no-deps) + 纯 Python 依赖 + atomworks[ml] ..."
  "$RF_PIP" install "rc-foundry[rfd3]" --no-deps >> "$ROOT/logs/env_rfd3.log" 2>&1 \
    || die "rc-foundry 安装失败"
  "$RF_PIP" install assertpy beartype einops einx environs hydra-core jaxtyping \
      lightning loralib omegaconf opt_einsum rich rootutils toolz typer tqdm zstandard \
      >> "$ROOT/logs/env_rfd3.log" 2>&1 || echo "  [warn] 纯 Python 依赖部分失败"
  "$RF_PIP" install "atomworks[ml]>=3.0.2,<3.1" "ipykernel>=6.31.0" \
      >> "$ROOT/logs/env_rfd3.log" 2>&1 || echo "  [warn] atomworks 安装失败"
  # 若 pip 选了 3.1.x（要 biotite 2.0.0），强制钉回 3.0.4
  "$RF_PIP" install "atomworks[ml]==3.0.4" --no-deps >> "$ROOT/logs/env_rfd3.log" 2>&1 || true

  if "$CONDA/envs/rfd3/bin/python" -c "import rfd3, atomworks; print('rfd3/atomworks import OK')" >> "$ROOT/logs/env_rfd3.log" 2>&1; then
    echo "  [ok]   rfd3 环境就绪"
  else
    echo "  [warn] rfd3 环境 import 失败，见 $ROOT/logs/env_rfd3.log"
  fi
fi

# ---------- 4. cf 环境 ----------
say "4. conda env cf (ColabFold / AlphaFold2)"
if [ ! -x "$CONDA/envs/cf/bin/python" ]; then
  "$CONDA_BIN" create -y -p "$CONDA/envs/cf" python=3.10 > "$ROOT/logs/env_cf.log" 2>&1 \
    || die "创建 cf 环境失败"
  echo "  [ok]   环境已创建"
else
  echo "  [skip] cf 环境已存在"
fi
CF_PIP="$CONDA/envs/cf/bin/pip"

if "$CONDA/envs/cf/bin/python" -c "import colabfold" >/dev/null 2>&1; then
  echo "  [skip] colabfold 已装"
else
  "$CF_PIP" install --only-binary=:all: "ml-dtypes==0.4.1" >> "$ROOT/logs/env_cf.log" 2>&1 || true
  "$CF_PIP" install --only-binary=:all: "jax[cpu]==0.4.30" >> "$ROOT/logs/env_cf.log" 2>&1 || true
  "$CONDA_BIN" install -y -p "$CONDA/envs/cf" -c conda-forge dm-tree pillow "pandas>=2.2,<3" \
    >> "$ROOT/logs/env_cf.log" 2>&1 || true
  "$CF_PIP" install --only-binary=:all: "colabfold[alphafold]" >> "$ROOT/logs/env_cf.log" 2>&1 \
    || die "colabfold 安装失败，见 $ROOT/logs/env_cf.log"
  echo "  [ok]   colabfold"
fi

# mmseqs 不是 colabfold 的依赖，必须单独装（bioconda）；colabfold_search 内部会调它
if [ ! -x "$CONDA/envs/cf/bin/mmseqs" ]; then
  "$CONDA_BIN" install -y -p "$CONDA/envs/cf" -c conda-forge -c bioconda mmseqs2 \
    >> "$ROOT/logs/env_cf.log" 2>&1 || die "mmseqs2 安装失败，见 $ROOT/logs/env_cf.log"
  echo "  [ok]   mmseqs2"
else
  echo "  [skip] mmseqs2 已装"
fi

# ---------- 5. 激活脚本 ----------
say "5. 写出激活脚本 env.sh / env_rfd3.sh / env_cf.sh"
cat > "$ROOT/env.sh" <<EOF
source $CONDA/etc/profile.d/conda.sh
conda activate pyro
EOF
cat > "$ROOT/env_rfd3.sh" <<EOF
source $CONDA/etc/profile.d/conda.sh
conda activate rfd3
export OMP_NUM_THREADS=$THREADS
export LD_LIBRARY_PATH=$CONDA/envs/rfd3/lib:\$LD_LIBRARY_PATH
export FOUNDRY_CHECKPOINT_DIRS=$ROOT/ckpt
export PATH=$CONDA/envs/rfd3/bin:\$PATH
EOF
cat > "$ROOT/env_cf.sh" <<EOF
source $CONDA/etc/profile.d/conda.sh
conda activate cf
export PATH=$CONDA/envs/cf/bin:\$PATH
unset DISPLAY
export MPLBACKEND=Agg
EOF
echo "  [ok]   $ROOT/env.sh, env_rfd3.sh, env_cf.sh"

# ---------- 6. 权重 ----------
say "6. 模型权重 -> $ROOT/ckpt"
mkdir -p "$ROOT/ckpt"

# 从旧 root 直接拷贝权重（可选）。foundry 下载偶发截断（曾把 81 MB 报成 Successfully installed）
if [ -n "$CKPT_SRC" ]; then
  for f in rfd3_latest.ckpt proteinmpnn_v_48_020.pt ligandmpnn_v_32_010_25.pt solublempnn_v_48_020.pt rf3_foundry_01_24_latest_remapped.ckpt; do
    if [ -s "$CKPT_SRC/$f" ] && [ ! -s "$ROOT/ckpt/$f" ]; then
      cp -f "$CKPT_SRC/$f" "$ROOT/ckpt/$f" && echo "  [copy] $f"
    fi
  done
fi

if [ -x "$CONDA/envs/rfd3/bin/foundry" ]; then
  FOUNDRY="$CONDA/envs/rfd3/bin/foundry"
else
  FOUNDRY=""
  echo "  [warn] 未找到 foundry 可执行文件，跳过权重下载"
fi

if [ -n "$FOUNDRY" ]; then
  if [ ! -s "$ROOT/ckpt/rfd3_latest.ckpt" ]; then
    echo "  foundry install rfd3 ..."
    "$FOUNDRY" install rfd3 --checkpoint-dir "$ROOT/ckpt" > "$ROOT/logs/weights.log" 2>&1 \
      || echo "  [warn] rfd3 权重下载失败（稍后可重跑 bash bootstrap.sh 续装）"
  else
    echo "  [skip] rfd3_latest.ckpt"
  fi
  for m in proteinmpnn ligandmpnn solublempnn; do
    "$FOUNDRY" install "$m" --checkpoint-dir "$ROOT/ckpt" >> "$ROOT/logs/weights.log" 2>&1 || true
  done
  ls -lh "$ROOT/ckpt/" 2>/dev/null | sed 's/^/    /'
  # 权重完整性检查：rfd3_latest.ckpt 正常约 2.69 GB
  if [ -f "$ROOT/ckpt/rfd3_latest.ckpt" ]; then
    ck_n=$(stat -c %s "$ROOT/ckpt/rfd3_latest.ckpt" 2>/dev/null || echo 0)
    if [ "$ck_n" -lt 2000000000 ]; then
      echo "  [warn] rfd3_latest.ckpt 只有 $((ck_n / 1048576)) MB（应约 2566 MB）—— 下载被截断"
      echo "         重跑本脚本，或用 --ckpt-src=/old_root/ckpt 直接复用已有权重"
    fi
  fi
  # RF3 预测权重（可选，--with-rf3）：rf3 fold 用，正常约 3.04 GB
  if [ "$WITH_RF3" = 1 ]; then
    if [ ! -s "$ROOT/ckpt/rf3_foundry_01_24_latest_remapped.ckpt" ]; then
      echo "  foundry install rf3 ..."
      "$FOUNDRY" install rf3 --checkpoint-dir "$ROOT/ckpt" > "$ROOT/logs/weights_rf3.log" 2>&1 \
        || echo "  [warn] RF3 权重下载失败（稍后可重跑 bash bootstrap.sh --with-rf3 续装）"
    else
      echo "  [skip] rf3_foundry_01_24_latest_remapped.ckpt"
    fi
    if [ -f "$ROOT/ckpt/rf3_foundry_01_24_latest_remapped.ckpt" ]; then
      ck_n=$(stat -c %s "$ROOT/ckpt/rf3_foundry_01_24_latest_remapped.ckpt" 2>/dev/null || echo 0)
      if [ "$ck_n" -lt 2500000000 ]; then
        echo "  [warn] RF3 权重只有 $((ck_n / 1048576)) MB（应约 2898 MB）—— 下载被截断"
      fi
    fi
  fi
fi

# ---------- 7. UniRef30 数据库 ----------
if [ "$WITH_DB" = 1 ]; then
  say "7. UniRef30 2302 数据库（下载 102.9 GB + 解压 + 建索引，约 1-3 小时）"
  if [ -s "$ROOT/db/uniref30_2302_db.idx" ]; then
    echo "  [skip] $ROOT/db/uniref30_2302_db.idx 已存在（数据库已建好索引）"
  elif [ -n "$DB_SRC" ] && [ -s "$DB_SRC/uniref30_2302_db.idx" ]; then
    echo "  [link] 复用已有数据库：$DB_SRC"
    for f in "$DB_SRC"/uniref30_2302*; do
      [ -e "$f" ] || continue
      b=$(basename "$f")
      [ -e "$ROOT/db/$b" ] || ln -s "$f" "$ROOT/db/$b"
    done
  else
    TGZ="$ROOT/db/uniref30_2302.tar.gz"
    echo "  下载 uniref30_2302.tar.gz (102.9 GB) ... 可 Ctrl+C，重跑会续传"
    fetch "https://wwwuser.gwdg.de/~compbiol/colabfold/uniref30_2302.tar.gz" "$TGZ" \
      || die "数据库下载失败"
    echo "  解压 ..."
    tar -xzf "$TGZ" -C "$ROOT/db" || die "解压失败"
    MM="$CONDA/envs/cf/bin/mmseqs"
    [ -x "$MM" ] || die "未找到 mmseqs（colabfold 应当自带在 $CONDA/envs/cf/bin）"
    cd "$ROOT/db"
    echo "  mmseqs tsv2exprofiledb ..."
    "$MM" tsv2exprofiledb uniref30_2302 uniref30_2302_db > "$ROOT/logs/tsv2db.log" 2>&1 \
      || die "tsv2exprofiledb 失败，见 $ROOT/logs/tsv2db.log"
    echo "  mmseqs createindex ..."
    "$MM" createindex uniref30_2302_db tmp --remove-tmp-files 1 > "$ROOT/logs/index.log" 2>&1 \
      || die "createindex 失败，见 $ROOT/logs/index.log"
    echo "  [ok]   UniRef30 就绪 ($(du -sh "$ROOT/db" | cut -f1))"
  fi
else
  say "7. 跳过 UniRef30 数据库（需要时重跑: bash bootstrap.sh --with-db）"
fi

# ---------- 8. 部署脚本 ----------
say "8. 部署脚本（install.sh --force）"
RFP_ROOT="$ROOT" bash "$SRC/install.sh" --force || die "install.sh 失败"

# ---------- 9. 自检 ----------
say "9. 自检"
SELF="$ROOT/selfcheck.sh"
cat > "$SELF" <<EOF
#!/bin/bash
echo "===== 系统 ====="
uname -srm
echo "===== pyro ====="
[ -x "$CONDA/envs/pyro/bin/python" ] && "$CONDA/envs/pyro/bin/python" -c "import pyrosetta; pyrosetta.init('-mute all'); print('pyro OK')" 2>&1 | tail -1 || echo "pyro 环境不存在"
[ -x "$CONDA/envs/pyro/bin/pymol" ] && echo "pymol OK" || echo "pymol 不存在"
echo "===== rfd3 ====="
[ -x "$CONDA/envs/rfd3/bin/python" ] && "$CONDA/envs/rfd3/bin/python" -c "import rfd3, atomworks; print('rfd3 OK')" 2>&1 | tail -1 || echo "rfd3 环境不存在"
[ -x "$CONDA/envs/rfd3/bin/rfd3" ] && which "$CONDA/envs/rfd3/bin/rfd3" >/dev/null && echo "rfd3 exe OK"
[ -x "$CONDA/envs/rfd3/bin/mpnn" ] && echo "mpnn exe OK"
ls -lh "$ROOT/ckpt/" 2>/dev/null
echo "===== cf ====="
[ -x "$CONDA/envs/cf/bin/colabfold_batch" ] && "$CONDA/envs/cf/bin/colabfold_batch" --help >/dev/null 2>&1 && echo "colabfold OK"
[ -x "$CONDA/envs/cf/bin/mmseqs" ] && echo "mmseqs OK"
echo "===== 数据库 ====="
[ -s "$ROOT/db/uniref30_2302_db.idx" ] && echo "UniRef30 OK" || echo "UniRef30 未安装（--with-db）"
echo "===== 磁盘 ====="
du -sh "$ROOT"/* 2>/dev/null | sort -h | tail -8
EOF
chmod +x "$SELF"
bash "$SELF"

echo
echo "=============================================="
echo " 完成。后续："
echo "   bash $ROOT/run_target.sh gabarap --check"
echo "   RFP_OUT=$ROOT/output bash $ROOT/run_target.sh gabarap --n-backbones 4 --rounds 2 --top 8 --to 4"
echo "=============================================="

#!/bin/bash
# =============================================================================
#  install.sh -- 把本包一步部署到 $ROOT（默认 ~/rfpeptides）
#
#  用法：
#     bash install.sh --force      # ★ 全量覆盖（推荐）旧文件自动备份为 *.bak.时间戳
#     bash install.sh              # 只补缺的，已存在的一律保留
#
#  它做的事：
#     1. 复制 scripts/*.py 到 $ROOT/scripts/
#     2. 复制 targets/*.json 到 $ROOT/targets/
#     3. 复制 targets/data/* 到 $ROOT/targets/data/（靶点结构文件）
#     4. 把配置里的占位符 __RFP_ROOT__ 展开成 $ROOT 的真实路径
#     5. 复制 run_target.sh 到 $ROOT/ 并 chmod +x
#     6. 检查 conda 环境 / 权重 / 数据库是否就绪
#
#  ★ --force 现在是安全的：配置里的 input 会指向包内自带的靶点结构，
#    所以不会像以前那样覆盖成指向外部旧目录的死路径。
#
#  它不动：conda 环境、模型权重、UniRef30 数据库、$ROOT/output/ 里的运行结果。
# =============================================================================
set -u

SRC=$(cd "$(dirname "$0")" && pwd)
ROOT="${RFP_ROOT:-$HOME/rfpeptides}"

FORCE=0
for a in "$@"; do
  case "$a" in
    --force|--reset|--overwrite) FORCE=1 ;;
    -h|--help) sed -n '2,25p' "$0"; exit 0 ;;
    *) echo "未知参数: $a（只支持 --force）" >&2; exit 2 ;;
  esac
done

echo "=============================================="
echo " 源目录 : $SRC"
echo " 目标   : $ROOT"
echo " 模式   : $([ "$FORCE" -eq 1 ] && echo '全量覆盖 --force' || echo '补缺 --keep')"
echo "=============================================="

mkdir -p "$ROOT/scripts" "$ROOT/targets" "$ROOT/targets/data" || {
  echo "无法创建 $ROOT，请检查权限" >&2; exit 1; }

copy_one() {   # $1=src $2=dst
  if [ -e "$2" ] && [ "$FORCE" -eq 0 ]; then
    echo "  [keep] $(basename "$2")"
    return 0
  fi
  if [ -e "$2" ]; then
    cp -p "$2" "$2.bak.$(date +%Y%m%d%H%M%S)"
  fi
  cp -p "$1" "$2"
  echo "  [ok]   $(basename "$2")"
}

echo
echo "-- 脚本 --"
for f in "$SRC"/scripts/*.py "$SRC"/scripts/*.xml; do
  [ -f "$f" ] && copy_one "$f" "$ROOT/scripts/$(basename "$f")"
done

echo
echo "-- 靶点配置 --"
for f in "$SRC"/targets/*.json; do
  [ -f "$f" ] && copy_one "$f" "$ROOT/targets/$(basename "$f")"
done

echo
echo "-- 靶点结构文件 --"
if compgen -G "$SRC/targets/data/*" > /dev/null 2>&1; then
  for f in "$SRC"/targets/data/*; do
    [ -f "$f" ] && copy_one "$f" "$ROOT/targets/data/$(basename "$f")"
  done
else
  echo "  (包内没有自带结构文件)"
fi

echo
echo "-- 展开配置里的 __RFP_ROOT__ --"
ROOT_ESC=$(printf '%s' "$ROOT" | sed 's/[&|\\]/\\&/g')
expanded=0
for f in "$ROOT"/targets/*.json; do
  [ -f "$f" ] || continue
  if grep -q '__RFP_ROOT__' "$f" 2>/dev/null; then
    sed -i "s|__RFP_ROOT__|$ROOT_ESC|g" "$f"
    echo "  [path] $(basename "$f")"
    expanded=$((expanded+1))
  fi
done
[ "$expanded" -eq 0 ] && echo "  (没有需要展开的占位符)"

echo
echo "-- 主脚本 --"
copy_one "$SRC/run_target.sh" "$ROOT/run_target.sh"
chmod +x "$ROOT/run_target.sh" 2>/dev/null

echo
echo "-- 检查依赖 --"
miss=0
chk() { if [ -e "$2" ]; then echo "  [ok]   $1"; else echo "  [miss] $1  ($2)"; miss=$((miss+1)); fi; }
chk "pyrosetta 环境"      "$ROOT/miniconda3/envs/pyro/bin/python"
chk "rfd3 环境"           "$ROOT/miniconda3/envs/rfd3/bin/python"
chk "RFD3 可执行"         "$ROOT/miniconda3/envs/rfd3/bin/rfd3"
chk "ProteinMPNN 可执行"  "$ROOT/miniconda3/envs/rfd3/bin/mpnn"
chk "RFD3 权重"           "$ROOT/ckpt/rfd3_latest.ckpt"
chk "ProteinMPNN 权重"    "$ROOT/ckpt/proteinmpnn_v_48_020.pt"
chk "UniRef30 数据库"     "$ROOT/db/uniref30_2302_db"
chk "colabfold 搜索"      "$ROOT/miniconda3/envs/cf/bin/colabfold_search"

echo
if [ "$miss" -eq 0 ]; then
  echo "环境全部就绪。先校验靶点配置："
  echo "  bash $ROOT/run_target.sh gabarap --check"
  echo "再试跑："
  echo "  bash $ROOT/run_target.sh gabarap --n-backbones 4 --rounds 2 --top 8 --to 4"
else
  echo "有 $miss 项环境缺失（脚本已装好，不影响）。"
  echo "缺 conda 环境/权重/数据库请按 REBUILD.md 准备。"
fi

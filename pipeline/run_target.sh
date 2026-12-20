#!/bin/bash
# =============================================================================
#  run_target.sh -- 端到端：一个靶点走完 RFpeptides 全流程
#
#  用法：
#     bash run_target.sh gabarap                            # 用 targets/gabarap.json
#     bash run_target.sh mdm2 --json ~/my_mdm2.json         # 用任意位置的配置文件
#     bash run_target.sh mdm2 --json ~/my_mdm2.json --check # 只校验配置，不跑
#     bash run_target.sh gabarap --from 3 --to 7            # 只跑第 3~7 段
#     bash run_target.sh gabarap --n-backbones 40 --rounds 2 --top 20
#     nohup bash run_target.sh gabarap > run.log 2>&1 &
#
#  换靶点只有三步：
#     1) 把你的配置写成 <名字>.json（格式见 targets/README.md）
#     2) bash run_target.sh <名字> --json <你的json路径> --check   # 先校验
#     3) bash run_target.sh <名字> --json <你的json路径>
#
#  输出：<ROOT>/output/<target>/  下按阶段分文件夹
#     00_target   靶点输入与参数快照
#     01_backbone RFD3 生成的骨架 .cif.gz
#     02_round1 ~ 05_round4   MPNN 与 FastRelax 的中间结果
#     06_score    Rosetta 物理打分表
#     07_cluster  聚类结果
#     08_af2      ColabFold 自洽性验证
#     09_geom     设计 vs AF2 的几何一致性
#     10_final    最终候选表 + 打分评价 + 序列
#     logs/       每个阶段的日志
#     .state/     完成标记（支持断点续跑）
# =============================================================================

set -u

# ---------------------------- 路径与默认参数 --------------------------------
ROOT="${RFP_ROOT:-$HOME/rfpeptides}"
SCRIPTS="$ROOT/scripts"
OUTBASE="${RFP_OUT:-$ROOT/output}"

PY_RFD3="$ROOT/miniconda3/envs/rfd3/bin/python"
EXE_RFD3="$ROOT/miniconda3/envs/rfd3/bin/rfd3"
EXE_MPNN="$ROOT/miniconda3/envs/rfd3/bin/mpnn"
PY_PYRO="$ROOT/miniconda3/envs/pyro/bin/python"
EXE_CF_SEARCH="$ROOT/miniconda3/envs/cf/bin/colabfold_search"
EXE_CF_BATCH="$ROOT/miniconda3/envs/cf/bin/colabfold_batch"

CKPT_DIR="${FOUNDRY_CHECKPOINT_DIRS:-$ROOT/ckpt}"
MPNN_W="$CKPT_DIR/proteinmpnn_v_48_020.pt"
AF2_DB="${AF2_DB:-$ROOT/db}"
AF2_DB1="${AF2_DB1:-uniref30_2302_db}"

N_BACKBONES=200
ROUNDS=4
JOBS=4
NT=7
TOP_CLUSTERS=40
CLUSTER_THRESH=0.5
FROM_STAGE=1
TO_STAGE=7
FORCE=0
SKIP_AF2=0
DESIGN_CHAIN="A"
NPEP=12
OPT_JSON=""        # --json 指定的配置文件（set -u 下必须先初始化）
CHECK_ONLY=0       # --check 只校验不运行

NICE_PREFIX="nice -n 10 ionice -c 3"

# ---------------------------- 参数解析 --------------------------------------
TARGET=""
while [ $# -gt 0 ]; do
  case "$1" in
    --n-backbones) N_BACKBONES="$2"; shift 2 ;;
    --rounds)      ROUNDS="$2"; shift 2 ;;
    --jobs)        JOBS="$2"; shift 2 ;;
    --threads)     NT="$2"; shift 2 ;;
    --top)         TOP_CLUSTERS="$2"; shift 2 ;;
    --from)        FROM_STAGE="$2"; shift 2 ;;
    --to)          TO_STAGE="$2"; shift 2 ;;
    --skip-af2)    SKIP_AF2=1; shift ;;
    --force)       FORCE=1; shift ;;
    --json)        OPT_JSON="$2"; shift 2 ;;
    --check)       CHECK_ONLY=1; shift ;;
    -h|--help)     sed -n '2,28p' "$0"; exit 0 ;;
    -*)            echo "未知参数: $1" >&2; exit 2 ;;
    *)             TARGET="$1"; shift ;;
  esac
done

if [ -z "$TARGET" ]; then
  echo "用法: bash run_target.sh <target> [--json FILE] [--check] [--n-backbones N] [--rounds R]"
  echo "                            [--jobs J] [--threads T] [--top N] [--from S] [--to S]"
  echo "                            [--skip-af2] [--force]"
  echo ""
  echo "  用 targets/ 里现成的靶点:   bash run_target.sh gabarap"
  echo "  用自己写的配置文件:         bash run_target.sh mdm2 --json /path/to/mdm2.json"
  echo "  只校验配置不运行:           bash run_target.sh mdm2 --json /path/to/mdm2.json --check"
  echo ""
  echo "可用靶点: $(ls "$SCRIPTS/../targets" 2>/dev/null | grep '\.json$' | sed 's/\.json$//' | tr '\n' ' ')"
  exit 2
fi

# 配置文件来源：--json 指定优先，否则用 targets/<target>.json 约定
if [ -n "$OPT_JSON" ]; then
  TARGET_JSON="$OPT_JSON"
else
  TARGET_JSON="$SCRIPTS/../targets/$TARGET.json"
fi
if [ ! -f "$TARGET_JSON" ]; then
  echo "找不到靶点配置: $TARGET_JSON" >&2
  echo "（可用 --json /path/to/your.json 指定任意位置的文件）" >&2
  exit 2
fi
TARGET_JSON=$(readlink -f "$TARGET_JSON")

# ---- 靶点配置预检：把会让 Stage1 白跑几小时的错误提前挡掉 ----------------
CHK_PY=$(command -v python3 2>/dev/null || command -v python 2>/dev/null || true)
if [ -n "$CHK_PY" ] && [ -f "$SCRIPTS/check_target.py" ]; then
  if ! "$CHK_PY" "$SCRIPTS/check_target.py" "$TARGET_JSON"; then
    echo ""
    echo "靶点配置没通过校验，已中止（没有启动 RFD3）。" >&2
    echo "改好 $TARGET_JSON 再重跑，或用 --check 单独校验。" >&2
    exit 2
  fi
  echo ""
else
  echo "[warn] 没找到 python3 或 check_target.py，跳过靶点配置预检" >&2
fi

if [ "${CHECK_ONLY:-0}" = "1" ]; then
  echo "仅校验模式（--check），未运行任何阶段。"
  exit 0
fi

# ---------------------------- 输出目录 --------------------------------------
# RFD3 由 Hydra 驱动，override 的值里出现非 ASCII 字符会直接抛
#   OverrideParseException: LexerNoViableAltException
# 所以输出路径与靶点名必须是纯 ASCII，这里提前拦截并给出可操作的提示。
if printf '%s' "$OUTBASE/$TARGET" | LC_ALL=C grep -q '[^ -~]' 2>/dev/null; then
  cat >&2 <<EOF
[ERROR] 输出路径里有非 ASCII 字符（中文等），RFD3 的 Hydra 无法解析：
        $OUTBASE/$TARGET
        改用纯英文路径，例如：
        RFP_OUT=\$HOME/rfpeptides/output bash run_target.sh $TARGET
EOF
  exit 2
fi

D="$OUTBASE/$TARGET"
S="$D/.state"
LOGS="$D/logs"
BB="$D/01_backbone"
SCORE="$D/06_score"
CLU="$D/07_cluster"
AF2="$D/08_af2"
GEO="$D/09_geom"
FIN="$D/10_final"

mkdir -p "$D" "$S" "$LOGS" "$D/00_target" "$BB" "$SCORE" "$CLU" "$AF2" "$GEO" "$FIN"

# 方便查看：在 ROOT 下建一个中文软链指向 ASCII 输出目录。
# 软链名只用于 ls / 文件管理器，绝不参与任何命令行参数，不影响 Hydra。
case "$OUTBASE" in
  "$ROOT"/*)
    if [ ! -e "$ROOT/靶点输出" ]; then
      ln -s "$OUTBASE" "$ROOT/靶点输出" 2>/dev/null || true
    fi
    ;;
esac

for r in $(seq 1 "$ROUNDS"); do
  mkdir -p "$D/0$((r+1))_round$r"/{mpnnin,mpnnout,relaxin,relaxout}
done
# 清理超出 ROUNDS 的旧轮次目录名（若改小了轮数）
for d in "$D"/0*_round*; do
  [ -d "$d" ] || continue
  n=$(basename "$d" | sed 's/^0*[0-9]*_round\([0-9]*\).*/\1/')
  if [ "$n" -gt "$ROUNDS" ] 2>/dev/null; then
    echo "[warn] 轮次目录 $d 超出本次 ROUNDS=$ROUNDS，保留但不使用"
  fi
done

ROUND_DIR() { echo "$D/0$(($1+1))_round$1"; }

# ---------------------------- 日志与状态 ------------------------------------
log()  { echo "[$(date '+%m-%d %H:%M:%S')] $*"; echo "[$(date '+%m-%d %H:%M:%S')] $*" >> "$LOGS/run.log"; }
die()  { log "ERROR: $*"; echo "ERROR: $*" >&2; exit 1; }
mark() { : > "$S/stage$1.done"; }
done_(){ [ -f "$S/stage$1.done" ] && [ "$FORCE" -eq 0 ]; }
t0=0
timer_start(){ t0=$(date +%s); }
timer_end(){ local e=$(( $(date +%s) - t0 )); echo $((e/60)); }

# ---------------------------- 前置检查 --------------------------------------
check_env() {
  local miss=0
  for f in "$PY_RFD3" "$EXE_RFD3" "$EXE_MPNN"; do
    [ -x "$f" ] || { log "[miss] $f"; miss=1; }
  done
  for f in "$PY_PYRO"; do
    [ -x "$f" ] || { log "[miss] $f"; miss=1; }
  done
  [ -f "$MPNN_W" ] || { log "[miss] ProteinMPNN 权重 $MPNN_W"; miss=1; }
  [ -d "$CKPT_DIR" ] || { log "[miss] 权重目录 $CKPT_DIR"; miss=1; }
  for f in prep_structure.py run_relax.py fast_relax.xml calc_metrics.py \
           cluster_designs.py geom_rmsd.py final_report.py af2_report.py; do
    [ -f "$SCRIPTS/$f" ] || { log "[miss] 脚本 $SCRIPTS/$f"; miss=1; }
  done
  [ "$miss" -eq 0 ] || die "环境不完整，先跑 install.sh 或检查 RFP_ROOT"
  export FOUNDRY_CHECKPOINT_DIRS="$CKPT_DIR"
  log "环境检查通过  ROOT=$ROOT"
}

# =============================================================================
#  Stage 1  RFD3 生成骨架
# =============================================================================
stage1() {
  if done_ 1; then log "Stage1 已存在，跳过（--force 可重跑）"; return 0; fi
  log "===== Stage1: RFD3 生成 ${N_BACKBONES} 个骨架 ====="
  timer_start
  # 精确分配：总和必须等于 N_BACKBONES。
  # 原来用向上取整 (N+J-1)/J，N<J 时每个 worker 都领 1 条，总数会超出（2 条变 4 条）。
  local k per
  local wbase=$(( N_BACKBONES / JOBS ))
  local wrem=$(( N_BACKBONES % JOBS ))
  for k in $(seq 1 "$JOBS"); do
    per=$wbase
    [ "$k" -le "$wrem" ] && per=$(( per + 1 ))
    if [ "$per" -lt 1 ]; then
      log "  worker$k 无任务（骨架 $N_BACKBONES 少于并行数 $JOBS）"
      continue
    fi
    local w="$BB/.worker$k"
    rm -rf "$w"; mkdir -p "$w"
    log "  worker$k 领 $per 条"
    ( cd "$D" && OMP_NUM_THREADS=$NT $NICE_PREFIX "$EXE_RFD3" design \
        "inputs=$TARGET_JSON" "out_dir=$w" \
        compile_model=False inference_batch_size=1 \
        diffusion_batch_size=1 n_batches="$per" \
        > "$LOGS/backbone_w$k.log" 2>&1 ) &
  done
  wait

  # 汇总并加 worker 后缀，防止重名覆盖
  for k in $(seq 1 "$JOBS"); do
    local w="$BB/.worker$k"
    [ -d "$w" ] || continue
    for f in "$w"/*.cif.gz; do
      [ -f "$f" ] || continue
      local b=$(basename "$f" .cif.gz)
      cp "$f" "$BB/${b}_w${k}.cif.gz"
      [ -f "$w/${b}.json" ] && cp "$w/${b}.json" "$BB/${b}_w${k}.json"
    done
    rm -rf "$w"
  done

  local n=$(ls "$BB"/*.cif.gz 2>/dev/null | wc -l)
  local mins=$(timer_end)
  log "Stage1 完成：$n 个骨架，用时 ${mins} 分钟"
  if [ "$n" -lt 1 ]; then
    echo "" >&2
    echo "======== Stage1 失败，各 worker 日志末尾 ========" >&2
    local j
    for j in $(seq 1 "$JOBS"); do
      echo "---------- backbone_w${j}.log ----------" >&2
      if [ -f "$LOGS/backbone_w$j.log" ]; then
        tail -n 15 "$LOGS/backbone_w$j.log" >&2
      else
        echo "  (无此日志)" >&2
      fi
    done
    echo "================================================" >&2
    die "Stage1 没有产出任何骨架"
  fi
  echo "backbones=$n" >> "$D/00_target/run_params.txt"
  echo "stage1_minutes=$mins" >> "$D/00_target/run_params.txt"
  mark 1
}

# =============================================================================
#  Stage 2  MPNN <-> FastRelax，共 ROUNDS 轮
# =============================================================================
prep_one() {  # $1 = src, $2 = dst
  local _out
  if ! _out=$("$PY_RFD3" "$SCRIPTS/prep_structure.py" "$1" "$2" 2>&1); then
    { echo "[prep FAIL] $1 -> $2"; echo "$_out"; echo ""; } >> "$LOGS/prep.log"
    return 1
  fi
  if [ ! -s "$2" ]; then
    { echo "[prep EMPTY] $1 -> $2"; echo "$_out"; echo ""; } >> "$LOGS/prep.log"
    return 1
  fi
  return 0
}

do_mpnn() {  # $1 = pdb, $2 = outdir
  local pdb="$1" out="$2" base
  base=$(basename "$pdb" .pdb)
  mkdir -p "$out/$base"
  $NICE_PREFIX "$EXE_MPNN" \
      --model_type protein_mpnn \
      --checkpoint_path "$MPNN_W" \
      --is_legacy_weights True \
      --structure_path "$pdb" \
      --designed_chains "$DESIGN_CHAIN" \
      --out_directory "$out/$base" \
      --number_of_batches 1 --batch_size 1 \
      --temperature 0.1 --omit CYS,UNK \
      > "$LOGS/mpnn_${base}.log" 2>&1
}

do_relax() {  # $1 = pdb, $2 = relaxout dir, $3 = log
  local pdb="$1" out="$2" lg="$3" base
  base=$(basename "$pdb" .pdb)
  ( cd "$out" && "$PY_PYRO" "$SCRIPTS/run_relax.py" "$pdb" ) >> "$lg" 2>&1
  if [ ! -f "$out/${base}_relaxed.pdb" ]; then
    local c
    for c in "$(dirname "$pdb")/${base}_relaxed.pdb" "./${base}_relaxed.pdb"; do
      if [ -f "$c" ]; then mv "$c" "$out/"; break; fi
    done
  fi
}

ring_cn() {  # 打印某个 pdb 的环闭合（首残基 N -> 末残基 C），纯 awk
  awk -v ch="$DESIGN_CHAIN" '
    $1=="ATOM" && substr($0,22,1)==ch {
      an=substr($0,13,4); gsub(/ /,"",an);
      rn=substr($0,23,4)+0;
      x=substr($0,31,8)+0; y=substr($0,39,8)+0; z=substr($0,47,8)+0;
      if(NR==1||minr==""||rn<minr) minr=rn;
      if(rn>maxr) maxr=rn;
      if(rn==minr && an=="N"){nx=x;ny=y;nz=z;hn=1}
      if(rn==maxr && an=="C"){cx=x;cy=y;cz=z;hc=1}
    }
    END{
      if(hn&&hc) printf "%.3f", sqrt((nx-cx)^2+(ny-cy)^2+(nz-cz)^2);
      else printf "NA";
    }' "$1"
}

target_seq_of() {  # $1=pdb -> 非设计链（靶点）的一字母序列
  awk -v ch="$DESIGN_CHAIN" '
    BEGIN{
      split("ALA A ARG R ASN N ASP D CYS C GLN Q GLU E GLY G HIS H ILE I LEU L LYS K MET M PHE F PRO P SER S THR T TRP W TYR Y VAL V", t, " ");
      for(i=1;i<length(t);i+=2) AA[t[i]]=t[i+1];
    }
    {
      if(substr($0,1,4)!="ATOM") next;
      a=substr($0,13,4); gsub(/ /,"",a);
      if(a!="CA") next;
      c=substr($0,22,1);
      if(c==ch) next;
      rn=substr($0,23,4)+0;
      key=c "_" rn;
      if(seen[key]++) next;
      r=substr($0,18,3); gsub(/ /,"",r);
      printf "%s", (AA[r]=="" ? "X" : AA[r]);
    }' "$1"
}

stage2() {
  if done_ 2; then log "Stage2 已存在，跳过"; return 0; fi
  log "===== Stage2: MPNN x FastRelax，共 ${ROUNDS} 轮 ====="
  timer_start
  local r
  for r in $(seq 1 "$ROUNDS"); do
    local RD; RD=$(ROUND_DIR "$r")
    local prev=""
    if [ "$r" -eq 1 ]; then
      prev="$BB"
      log "  第 $r/$ROUNDS 轮：输入 = 第 1 轮骨架（$(ls "$BB"/*.cif.gz | wc -l) 条）"
      mkdir -p "$RD/mpnnin"
      for f in "$BB"/*.cif.gz; do
        [ -f "$f" ] || continue
        prep_one "$f" "$RD/mpnnin/$(basename "$f" .cif.gz).pdb"
      done
    else
      local PRD; PRD=$(ROUND_DIR "$((r-1))")
      log "  第 $r/$ROUNDS 轮：输入 = 第 $((r-1)) 轮 relaxed（$(ls "$PRD/relaxout"/*_relaxed.pdb 2>/dev/null | wc -l) 条）"
      mkdir -p "$RD/mpnnin"
      for f in "$PRD/relaxout"/*_relaxed.pdb; do
        [ -f "$f" ] || continue
        local b=$(basename "$f" .pdb)
        b=${b%_relaxed}
        prep_one "$f" "$RD/mpnnin/$b.pdb"
      done
    fi

    # 并发控制：bash 4.2 没有 wait -n，且 $(jobs -rp) 在命令替换里看不到作业表，
    # 所以用「每 JOBS 个一批 wait」的简单分组，避免 800 个 MPNN 同时启动。
    local f nlaunch=0
    for f in "$RD/mpnnin"/*.pdb; do
      [ -f "$f" ] || continue
      (
        base=$(basename "$f" .pdb)
        do_mpnn "$f" "$RD/mpnnout"
        # MPNN 的输出文件名由它自己决定（<base>_b0_d0.cif），这里直接通配，不硬编码
        for cif in "$RD/mpnnout/$base"/*.cif; do
          [ -f "$cif" ] || continue
          cb=$(basename "$cif" .cif)
          prep_one "$cif" "$RD/relaxin/${cb}.pdb" || continue
          do_relax "$RD/relaxin/${cb}.pdb" "$RD/relaxout" "$LOGS/relax_r$r.log"
          rm -f "$RD/relaxin/${cb}.pdb"
        done
      ) &
      nlaunch=$(( nlaunch + 1 ))
      if [ $(( nlaunch % JOBS )) -eq 0 ]; then wait; fi
    done
    wait
    local n=$(ls "$RD/relaxout"/*_relaxed.pdb 2>/dev/null | wc -l)
    log "  第 $r 轮完成：$n 个结构"
    if [ "$n" -lt 1 ]; then
      echo "" >&2
      echo "======== Stage2 第 $r 轮 0 个结构，下面是相关日志末尾 ========" >&2
      local l
      for l in "$LOGS"/mpnn_*.log "$LOGS"/prep.log "$LOGS/relax_r$r.log"; do
        [ -s "$l" ] || continue
        echo "---------- $l ----------" >&2
        tail -n 15 "$l" >&2
      done
      echo "===========================================================" >&2
      die "Stage2 第 $r 轮没有产出任何结构"
    fi
  done

  # 汇总
  local last; last=$(ROUND_DIR "$ROUNDS")
  local total=$(ls "$D"/0*_round*/relaxout/*_relaxed.pdb 2>/dev/null | wc -l)
  local mins=$(timer_end)
  log "Stage2 完成：共 $total 个设计，用时 ${mins} 分钟"

  # 环闭合抽检
  local nopen=0 nchk=0
  for f in "$last"/relaxout/*_relaxed.pdb; do
    [ -f "$f" ] || continue
    local d; d=$(ring_cn "$f")
    nchk=$((nchk+1))
    awk -v d="$d" 'BEGIN{ if (d+0 > 3.0) exit 0; else exit 1 }' && nopen=$((nopen+1))
  done
  log "  环闭合抽检：$nchk 条，开口(>3 A) $nopen 条"
  echo "designs=$total" >> "$D/00_target/run_params.txt"
  echo "stage2_minutes=$mins" >> "$D/00_target/run_params.txt"
  echo "ring_open=$nopen/$nchk" >> "$D/00_target/run_params.txt"
  mark 2
}

# =============================================================================
#  Stage 3  Rosetta 物理打分
# =============================================================================
stage3() {
  if done_ 3; then log "Stage3 已存在，跳过"; return 0; fi
  log "===== Stage3: Rosetta ddG 打分 ====="
  timer_start
  local all="$D/06_score/all"
  mkdir -p "$all"
  local f
  for f in "$D"/0*_round*/relaxout/*_relaxed.pdb; do
    [ -f "$f" ] || continue
    ln -sf "$(readlink -f "$f")" "$all/$(basename "$f")"
  done
  local n=$(ls "$all" | wc -l)
  log "  待打分 $n 个结构"
  $NICE_PREFIX "$PY_PYRO" "$SCRIPTS/calc_metrics.py" "$all" "$SCORE/metrics_all.tsv" \
      > "$LOGS/score.log" 2>&1
  local rows=$(( $(wc -l < "$SCORE/metrics_all.tsv" 2>/dev/null || echo 1) - 1 ))
  local mins=$(timer_end)
  log "Stage3 完成：$rows 行指标，用时 ${mins} 分钟"
  [ "$rows" -ge 1 ] || die "打分表为空，检查 $LOGS/score.log"
  echo "score_rows=$rows" >> "$D/00_target/run_params.txt"
  mark 3
}

# =============================================================================
#  Stage 4  聚类去冗余
# =============================================================================
stage4() {
  if done_ 4; then log "Stage4 已存在，跳过"; return 0; fi
  log "===== Stage4: 结构聚类 ${CLUSTER_THRESH} A ====="
  timer_start
  "$PY_RFD3" "$SCRIPTS/cluster_designs.py" \
      "$D/06_score/all" "$SCORE/metrics_all.tsv" "$CLU" "$CLUSTER_THRESH" \
      > "$LOGS/cluster.log" 2>&1
  local nc=$(awk -F'\t' 'NR>1' "$CLU/clusters.tsv" 2>/dev/null | wc -l)
  local mins=$(timer_end)
  log "Stage4 完成：$nc 个簇，用时 ${mins} 分钟"
  echo "clusters=$nc" >> "$D/00_target/run_params.txt"
  mark 4
}

# =============================================================================
#  Stage 5  ColabFold 自洽性验证（可选）
# =============================================================================
stage5() {
  if done_ 5; then log "Stage5 已存在，跳过"; return 0; fi
  if [ "$SKIP_AF2" -eq 1 ]; then
    log "Stage5 按 --skip-af2 跳过"
    mark 5
    return 0
  fi
  log "===== Stage5: ColabFold 验证 top${TOP_CLUSTERS} 簇代表 ====="
  timer_start
  mkdir -p "$AF2/msa" "$AF2/fold"
  unset DISPLAY
  export MPLBACKEND=Agg PYTHONUNBUFFERED=1
  export PATH="$ROOT/miniconda3/envs/cf/bin:$PATH"   # colabfold_search 内部要调 mmseqs，必须把 cf/bin 放进 PATH

  # 5.0 靶点全长序列（从 relaxed pdb 的靶点链自动提取）
  if [ ! -s "$AF2/target_seq.txt" ]; then
    local sample=""
    sample=$(ls "$D"/0*_round*/relaxout/*_relaxed.pdb 2>/dev/null | head -1)
    [ -n "$sample" ] || { log "Stage5 中止：找不到任何 relaxed pdb 以提取靶点序列"; return 3; }
    target_seq_of "$sample" > "$AF2/target_seq.txt"
    log "  靶点序列已从 $(basename "$sample") 提取：$(tr -d '\n' < "$AF2/target_seq.txt" | wc -c) aa"
  fi

  # 5.1 从 clusters.tsv 取 top N，写 map.tsv（tag / pdb / seq）与 fasta
  "$PY_RFD3" - "$CLU/clusters.tsv" "$TOP_CLUSTERS" "$AF2" "$D/06_score/all" <<'PYEOF'
import sys, csv, os, glob
clu, topn, af2dir, pdbdir = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
rows = []
with open(clu, encoding='utf-8') as fh:
    rd = csv.DictReader(fh, delimiter='\t')
    for r in rd:
        try:
            dg = float(r['rep_dG'])
        except Exception:
            continue
        rows.append(r)
rows.sort(key=lambda r: float(r['rep_dG']))
picked = rows[:topn]
# 靶点全长序列需要外部提供，这里从 fasta 模板读
tgt_fa = os.path.join(af2dir, 'target_seq.txt')
tgt = ''
if os.path.isfile(tgt_fa):
    tgt = open(tgt_fa).read().strip()
if not tgt:
    sys.stderr.write('缺少 target_seq.txt（靶点全长序列），无法生成复合物 FASTA\n')
    sys.exit(3)
with open(os.path.join(af2dir, 'map.tsv'), 'w', encoding='utf-8') as mf, \
     open(os.path.join(af2dir, 'af2_in.fa'), 'w', encoding='utf-8') as ff:
    mf.write('tag\tdesign_pdb\tseq\n')
    for i, r in enumerate(picked, 1):
        tag = 'c%03d' % i
        rep = r['rep_file']
        pdb = os.path.join(pdbdir, os.path.basename(rep) if rep.endswith('.pdb') else os.path.basename(rep) + '.pdb')
        seq = r['rep_seq']
        mf.write('%s\t%s\t%s\n' % (tag, pdb, seq))
        ff.write('>%s_dG%s_n%s\n%s:%s\n' % (tag, ('%.2f' % float(r['rep_dG'])), r['n_members'], seq, tgt))
print('picked %d clusters' % len(picked))
PYEOF

  if [ ! -s "$AF2/af2_in.fa" ]; then
    log "Stage5 中止：未能生成 $AF2/af2_in.fa（缺 target_seq.txt？）"
    log "  请把靶点全长序列写入 $AF2/target_seq.txt 后重跑 --from 5"
    return 3
  fi

  log "  MSA 搜索中（UniRef30）..."
  ( cd "$AF2" && $NICE_PREFIX "$EXE_CF_SEARCH" "$AF2/af2_in.fa" "$AF2_DB" "$AF2/msa" \
      --db1 "$AF2_DB1" --db2 "" --use-env 0 --use-templates 0 \
      --threads 16 --db-load-mode 2 > "$LOGS/af2_search.log" 2>&1 )

  local na=$(find "$AF2/msa" -name '*.a3m' 2>/dev/null | wc -l)
  log "  MSA 完成：$na 个 a3m"

  log "  折叠中（每条约 15 分钟，请耐心）..."
  ( cd "$AF2" && $NICE_PREFIX "$EXE_CF_BATCH" "$AF2/msa/" "$AF2/fold" \
      --num-models 1 --num-recycle 1 --model-type alphafold2_multimer_v3 \
      > "$LOGS/af2_fold.log" 2>&1 )

  local nd=$(find "$AF2/fold" -name '*.done.txt' 2>/dev/null | wc -l)
  log "  折叠完成：$nd 条"
  "$PY_RFD3" "$SCRIPTS/af2_report.py" "$AF2/fold" --npep "$NPEP" \
      --out "$AF2/af2_summary.tsv" > "$LOGS/af2_report.log" 2>&1
  local mins=$(timer_end)
  log "Stage5 完成：$nd 条预测，用时 ${mins} 分钟"
  echo "af2_n=$nd" >> "$D/00_target/run_params.txt"
  mark 5
}

# =============================================================================
#  Stage 6  几何一致性
# =============================================================================
stage6() {
  if done_ 6; then log "Stage6 已存在，跳过"; return 0; fi
  if [ "$SKIP_AF2" -eq 1 ] || [ ! -s "$AF2/af2_summary.tsv" ]; then
    log "Stage6 跳过（无 AF2 结果）"
    return 0
  fi
  log "===== Stage6: 设计 vs AF2 几何一致性 ====="
  timer_start
  "$PY_RFD3" "$SCRIPTS/geom_rmsd.py" \
      --map "$AF2/map.tsv" --af2-dir "$AF2/fold" \
      --out "$GEO/rmsd_all.csv" --npep "$NPEP" > "$LOGS/geom.log" 2>&1
  local mins=$(timer_end)
  grep -E 'rms_core|res1_share' "$LOGS/geom.log" | while read -r l; do log "  $l"; done
  log "Stage6 完成，用时 ${mins} 秒"
  mark 6
}

# =============================================================================
#  Stage 7  最终报告
# =============================================================================
stage7() {
  if done_ 7; then log "Stage7 已存在，跳过"; return 0; fi
  log "===== Stage7: 汇总最终候选 ====="
  timer_start
  # 无条件产出设计层面的汇总（不依赖 AF2）
  "$PY_RFD3" "$SCRIPTS/collect_final.py" "$D" "$FIN" > "$LOGS/collect.log" 2>&1 || \
      log "  collect_final 失败（非致命），见 $LOGS/collect.log"

  if [ -s "$AF2/af2_summary.tsv" ] && [ -s "$GEO/rmsd_all.csv" ]; then
    "$PY_RFD3" "$SCRIPTS/final_report.py" \
        --af2 "$AF2/af2_summary.tsv" --geom "$GEO/rmsd_all.csv" \
        --map "$AF2/map.tsv" --clusters "$CLU/clusters.tsv" \
        --out-dir "$FIN" > "$LOGS/final_report.log" 2>&1
    log "  最终候选表已生成"
  else
    log "  跳过候选评价（缺 AF2 或几何结果）"
  fi

  # 运行记录
  {
    echo "# 运行记录 · $TARGET"
    echo
    echo "- 完成时间：$(date '+%Y-%m-%d %H:%M:%S')"
    echo "- 机器：$(hostname) / $(nproc) 核"
    echo
    echo "## 参数"
    echo '```'
    echo "N_BACKBONES=$N_BACKBONES  ROUNDS=$ROUNDS  JOBS=$JOBS  NT=$NT"
    echo "TOP_CLUSTERS=$TOP_CLUSTERS  CLUSTER_THRESH=$CLUSTER_THRESH"
    echo "DESIGN_CHAIN=$DESIGN_CHAIN  NPEP=$NPEP"
    echo "MPNN_W=$MPNN_W"
    echo "AF2_DB=$AF2_DB  AF2_DB1=$AF2_DB1"
    echo '```'
    echo
    echo "## 产物统计"
    echo '```'
    echo "骨架        : $(ls "$BB"/*.cif.gz 2>/dev/null | wc -l)"
    echo "设计        : $(ls "$D"/0*_round*/relaxout/*_relaxed.pdb 2>/dev/null | wc -l)"
    echo "打分行数    : $(wc -l < "$SCORE/metrics_all.tsv" 2>/dev/null || echo 0)"
    echo "簇数        : $(awk -F'\t' 'NR>1' "$CLU/clusters.tsv" 2>/dev/null | wc -l)"
    echo "AF2 预测    : $(ls "$AF2"/fold/*.done.txt 2>/dev/null | wc -l)"
    echo '```'
    echo
    echo "## 通过打分表的序列"
    if [ -s "$FIN/candidates.fa" ]; then
      echo '```'
      cat "$FIN/candidates.fa"
      echo '```'
    else
      echo "（无四项全过的序列，详见 $FIN/打分评价.md）"
    fi
  } > "$FIN/运行记录.md"

  local mins=$(timer_end)
  log "Stage7 完成，用时 ${mins} 秒"
  mark 7
}

# =============================================================================
#  主流程
# =============================================================================
log "================================================================"
log "RFpeptides 端到端 · 靶点=$TARGET"
log "输出目录: $D"
log "阶段 $FROM_STAGE -> $TO_STAGE  骨架=$N_BACKBONES 轮数=$ROUNDS 并行=${JOBS}x${NT}"
log "================================================================"

check_env
cp "$TARGET_JSON" "$D/00_target/"
{
  echo "target=$TARGET"
  echo "started=$(date '+%Y-%m-%d %H:%M:%S')"
  echo "N_BACKBONES=$N_BACKBONES"
  echo "ROUNDS=$ROUNDS"
  echo "JOBS=$JOBS"
  echo "NT=$NT"
  echo "TOP_CLUSTERS=$TOP_CLUSTERS"
  echo "DESIGN_CHAIN=$DESIGN_CHAIN"
} > "$D/00_target/run_params.txt"

START_ALL=$(date +%s)

run_stage() {  # $1 = 阶段号, $2 = 函数名
  local s="$1" fn="$2"
  if [ "$FROM_STAGE" -le "$s" ] && [ "$TO_STAGE" -ge "$s" ]; then
    "$fn"
  fi
}

run_stage 1 stage1
run_stage 2 stage2
run_stage 3 stage3
run_stage 4 stage4
run_stage 5 stage5
run_stage 6 stage6
run_stage 7 stage7

ELAPSED=$(( ($(date +%s) - START_ALL) / 60 ))
log "================================================================"
log "全部完成，总用时 ${ELAPSED} 分钟"
log "结果目录: $D"
if [ -f "$FIN/打分评价.md" ]; then
  log "打分评价: $FIN/打分评价.md"
fi
if [ -s "$FIN/candidates.fa" ]; then
  log "通过序列:"
  grep -c '^>' "$FIN/candidates.fa" | while read -r c; do log "  共 $c 条"; done
fi
log "================================================================"

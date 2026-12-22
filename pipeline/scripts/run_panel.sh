#!/bin/bash
# ---------------------------------------------------------------------------
# 20 known head-to-tail cyclic peptide positive controls -> ColabFold AF2
# Run on the lab server (test@10.70.5.64):   bash run_panel.sh
# ---------------------------------------------------------------------------
set -u
ROOT="${ROOT:-$HOME/rfpeptides}"
CF="$ROOT/miniconda3/envs/cf/bin"
W="${W:-$HOME/cyclic_panel}"
mkdir -p "$W/msa" "$W/fold"
cd "$W" || exit 1

export PATH="$CF:$PATH"
unset DISPLAY
export MPLBACKEND=Agg
export PYTHONUNBUFFERED=1

log(){ echo "[$(date '+%F %T')] $*"; }

# ---- 1) MSA (UniRef30) ----
if [ "$(ls msa/*.a3m 2>/dev/null | wc -l)" -lt 20 ]; then
  log "MSA search: $(grep -c '^>' panel20.fa) queries ..."
  "$CF/colabfold_search" panel20.fa "$ROOT/db" msa \
      --db1 uniref30_2302_db --db2 "" --use-env 0 --use-templates 0 \
      --threads 16 --db-load-mode 2 > search.log 2>&1
  log "colabfold_search exit=$?"
fi
log "a3m files: $(ls msa/*.a3m 2>/dev/null | wc -l)"

# ---- 2) split a3m into 4 size-balanced chunks ----
W="$W" python3 - <<'PY'
import os, glob, shutil
W = os.environ["W"]
files = sorted(glob.glob(os.path.join(W, "msa", "*.a3m")))
if not files:
    raise SystemExit("no a3m files")
sizes = [os.path.getsize(f) for f in files]
order = sorted(range(len(files)), key=lambda i: -sizes[i])
chunks = [[] for _ in range(4)]
load = [0] * 4
for i in order:
    k = min(range(4), key=lambda j: load[j])
    chunks[k].append(files[i])
    load[k] += sizes[i]
for k, c in enumerate(chunks):
    d = os.path.join(W, "chunk%d" % k)
    if os.path.isdir(d):
        shutil.rmtree(d)
    os.makedirs(d)
    for f in c:
        os.symlink(f, os.path.join(d, os.path.basename(f)))
    print("chunk%d: %d files, %.1f MB" % (k, len(c), load[k] / 1e6))
PY

# ---- 3) fold, 4 processes pinned to separate core sets ----
NC=4
CORES_PER=$(( 56 / NC ))
for k in $(seq 0 $((NC-1))); do
  lo=$((k * CORES_PER)); hi=$((lo + CORES_PER - 1))
  nohup setsid taskset -c "$lo-$hi" "$CF/colabfold_batch" "chunk$k" "fold$k" \
      --num-models 1 --num-recycle 1 --model-type alphafold2_multimer_v3 \
      > "fold$k.log" 2>&1 < /dev/null &
  log "start chunk$k on cores $lo-$hi pid $!"
done
wait
log "ALL FOLD DONE"

for k in $(seq 0 $((NC-1))); do
  cp -f "fold$k"/* "fold/" 2>/dev/null
done
log "done.txt: $(ls fold/*.done.txt 2>/dev/null | wc -l)"

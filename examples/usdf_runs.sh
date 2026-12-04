#!/bin/bash
# This file is part of meas_crowd.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (https://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# Fit any set of (visit, detector) pairs with meas_crowd at USDF, as Slurm job arrays, using
# up to CORES cores.  The runs are given on the command line or in a file:
#
#   OUT=/sdf/data/rubin/user/$USER/crowd/myRuns bash examples/usdf_runs.sh 2025071900127:116 2025071900175:116
#   OUT=... bash examples/usdf_runs.sh 2025071900127:116,117,118      # several detectors of a visit
#   OUT=... bash examples/usdf_runs.sh 2025062100433:all              # every detector of a visit (Butler)
#   OUT=... bash examples/usdf_runs.sh -f runs.txt                    # lines "VISIT DETECTOR" ('#' = comment)
#   DRY_RUN=1 OUT=... bash examples/usdf_runs.sh ...                  # print the plan and sbatch commands
#
# The forms can be mixed, and -f can be given more than once.  Duplicate pairs are fitted once.
#
# How the cores are shared: each run (one detector of one visit, ~110 tiles of 400 px) gets
# PER_RUN one-CPU array tasks, by default min(110, CORES / number of runs), so a few runs get one
# tile per task (fastest) and many runs share the cores (189 detectors at 1000 cores -> 5 each).
# At most CORES fit tasks run at once over all arrays.
#
# Array task i  ->  run line (i / PER_RUN + 1) of $OUT/runs.txt, share (i % PER_RUN) of its tiles.
# Each run writes to $OUT/visit<VISIT>_det<DDD>/; one stitch + plot task per run follows once
# every fit task has ended.  Running the same command again fits only the missing tiles.
# A tile whose own PSF fails the fit's check is refitted with the visit PSF in the same task
# (crowdDetector.py --no-psf-fallback turns that off); no tile needs to be reset by hand.
# Follow the runs with:  python3 examples/check_runs.py $OUT
set -euo pipefail

usage() { sed -n '23,42p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

export OUT=${OUT:-}
export PKG=${PKG:-$HOME/meas_crowd}
export STACK=${STACK:-/sdf/group/rubin/sw/w_latest/loadLSST.bash}
export REPO=${REPO:-dp2_prep}
export COLL=${COLL:-LSSTCam/runs/DRP/DP2}
export CONFIG=${CONFIG:-stellar}      # stellar | crowded | fast | path to a JSON configuration
export PLOTS=${PLOTS:-sample}         # sample (7 tiles per run) | all | none | TILE,TILE
CORES=${CORES:-1000}                  # most fit tasks (1 CPU each) running at once
NTILES=${NTILES:-110}                 # tiles per LSSTCam detector at --tile 400
PER_RUN=${PER_RUN:-}                  # fit tasks per run (default: min(NTILES, CORES / runs))
MEM=${MEM:-16G}                       # memory per fit task (8G was OOM-killed on detector 94)
TIME=${TIME:-}                        # per fit task (default: 1 h per 3 tiles of a task, min 2 h)
CHUNK=${CHUNK:-}                      # tasks per job array (default: cluster MaxArraySize - 1)
PARTITION=${PARTITION:-milano}        # partition / account: sacctmgr show assoc user=$USER
ACCOUNT=${ACCOUNT:-rubin:developers}
DRY_RUN=${DRY_RUN:-0}

# ---------------------------------------------------------------- arguments -> list of runs
SPECS=() FILES=()
while [ $# -gt 0 ]; do
  case $1 in
    -h|--help) usage 0 ;;
    -f|--file) [ $# -ge 2 ] || { echo "$1 needs a file" >&2; exit 1; }; FILES+=("$2"); shift 2 ;;
    -*) echo "unknown option $1" >&2; usage 1 ;;
    *) SPECS+=("$1"); shift ;;
  esac
done
[ ${#SPECS[@]} -gt 0 ] || [ ${#FILES[@]} -gt 0 ] || { echo "no runs given" >&2; usage 1; }
[ -n "$OUT" ] || { echo "set OUT=output directory" >&2; exit 1; }
[ -f "$PKG/bin.src/crowdDetector.py" ] || { echo "no $PKG/bin.src/crowdDetector.py: set PKG" >&2; exit 1; }
[ -f "$STACK" ] || [ "$DRY_RUN" = 1 ] || { echo "no $STACK: set STACK" >&2; exit 1; }

mkdir -p "$OUT/logs/slurm" "$OUT/jobs"
cat > "$OUT/jobs/setup.sh" <<'EOS'
source "$STACK"
setup lsst_distrib
setup -k -r "$PKG"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
EOS

# detectors of VISIT that have a visit_image in the collection (needs the stack)
allDetectors() {
  bash -c "source '$OUT/jobs/setup.sh' >/dev/null 2>&1 && python - <<EOP
from lsst.daf.butler import Butler
b = Butler('$REPO', collections='$COLL')
refs = b.query_datasets('visit_image', where='instrument=\'LSSTCam\' and visit=$1', limit=None)
print('\n'.join(str(d) for d in sorted({r.dataId['detector'] for r in refs})))
EOP"
}

isInt() { [[ $1 =~ ^[0-9]+$ ]]; }
PAIRS=$(mktemp)
trap 'rm -f "$PAIRS"' EXIT
for f in "${FILES[@]+"${FILES[@]}"}"; do
  [ -f "$f" ] || { echo "no file $f" >&2; exit 1; }
  sed 's/#.*//' "$f" | while read -r v d _; do
    [ -z "${v:-}" ] && continue
    isInt "$v" && isInt "${d:-x}" || { echo "bad line in $f: '$v ${d:-}' (want: VISIT DETECTOR)" >&2; exit 1; }
    echo "$v $d"
  done >> "$PAIRS"
done
for s in "${SPECS[@]+"${SPECS[@]}"}"; do
  v=${s%%:*}; dl=${s#*:}
  { [ "$v" != "$s" ] && isInt "$v"; } || { echo "bad run '$s' (want VISIT:DET[,DET...] or VISIT:all)" >&2; exit 1; }
  if [ "$dl" = all ]; then
    dets=$(allDetectors "$v")
    [ -n "$dets" ] || { echo "no visit_image for visit $v in $REPO / $COLL" >&2; exit 1; }
  else
    dets=${dl//,/ }
  fi
  for d in $dets; do
    isInt "$d" || { echo "bad detector '$d' in '$s'" >&2; exit 1; }
    echo "$v $d" >> "$PAIRS"
  done
done
# the list the array tasks read; numeric order, each pair once
export RUNFILE="$OUT/runs.txt"
awk '!seen[$1" "$2]++' "$PAIRS" | sort -k1,1n -k2,2n > "$RUNFILE"
NRUN=$(wc -l < "$RUNFILE")
[ "$NRUN" -gt 0 ] || { echo "no runs" >&2; exit 1; }

# ---------------------------------------------------------------- share the cores
if [ -z "$PER_RUN" ]; then
  PER_RUN=$(( CORES / NRUN ))
  [ "$PER_RUN" -gt "$NTILES" ] && PER_RUN=$NTILES
  [ "$PER_RUN" -lt 1 ] && PER_RUN=1
fi
export PER_RUN
NTASKS=$(( NRUN * PER_RUN ))
TILES_PER_TASK=$(( (NTILES + PER_RUN - 1) / PER_RUN ))
if [ -z "$TIME" ]; then
  H=$(( (TILES_PER_TASK + 2) / 3 )); [ "$H" -lt 2 ] && H=2
  TIME=$(printf '%02d:00:00' "$H")
fi

echo "$NRUN run(s) (visit, detector) listed in $RUNFILE:"
awk '{printf "  visit %s detector %s\n", $1, $2}' "$RUNFILE" | head -20
[ "$NRUN" -gt 20 ] && echo "  ... ($((NRUN - 20)) more)"
echo "$PER_RUN fit task(s) per run (~$TILES_PER_TASK tiles each) = $NTASKS tasks, at most $CORES at once;"
echo "each task 1 CPU, $MEM, $TIME; config $CONFIG, plots $PLOTS"

# ---------------------------------------------------------------- job scripts
# one fit task: its share of one run's tiles
cat > "$OUT/jobs/fit.sh" <<'EOS'
#!/bin/bash
i=$((SLURM_ARRAY_TASK_ID + ${OFFSET:-0}))
read -r VISIT DET < <(sed -n "$((i / PER_RUN + 1))p" "$RUNFILE")
K=$((i % PER_RUN))
D=$OUT/visit${VISIT}_det$(printf %03d "$DET")
mkdir -p "$D/logs"
exec > "$D/logs/fit_$K.log" 2>&1
source "$OUT/jobs/setup.sh"
echo "visit $VISIT detector $DET, task $K of $PER_RUN, started $(date)"
python "$PKG/bin.src/crowdDetector.py" fit "$VISIT" "$DET" --out "$D" --task-index "$K" \
  --n-tasks "$PER_RUN" --repo "$REPO" --collection "$COLL" --config "$CONFIG" --plots "$PLOTS" --n-jobs 1
RC=$?
echo "visit $VISIT detector $DET, task $K: exit $RC, ended $(date)"
exit $RC
EOS

# one stitch + plot task per run
cat > "$OUT/jobs/stitch.sh" <<'EOS'
#!/bin/bash
j=$((SLURM_ARRAY_TASK_ID + ${OFFSET:-0}))
read -r VISIT DET < <(sed -n "${j}p" "$RUNFILE")
D=$OUT/visit${VISIT}_det$(printf %03d "$DET")
mkdir -p "$D/logs"
exec > "$D/logs/stitch.log" 2>&1
source "$OUT/jobs/setup.sh"
CLI="$PKG/bin.src/crowdDetector.py"
python "$CLI" stitch --out "$D" && python "$CLI" plot --out "$D" \
  && python "$CLI" plot --out "$D" --view 1840 2240 1800 2200 --sources --png "$D/detector_zoom_centre.png"
EOS

# ---------------------------------------------------------------- submit
SB=(sbatch --parsable --partition="$PARTITION" --account="$ACCOUNT" --export=ALL)
if [ -z "$CHUNK" ]; then
  MAXARR=$(scontrol show config 2>/dev/null | awk -F= '/^MaxArraySize/ {gsub(/ /, "", $2); print $2}' || true)
  CHUNK=$(( ${MAXARR:-1001} - 1 ))
fi

# submitArrays NAME FIRST N THROTTLE SCRIPT DEPENDENCY [sbatch options...]: tasks FIRST..FIRST+N-1
# as arrays of at most CHUNK tasks (a task sees OFFSET + its index); prints the job ids a:b:c
submitArrays() {
  local name=$1 first=$2 n=$3 maxrun=$4 script=$5 dep=$6; shift 6
  local nArr=$(( (n + CHUNK - 1) / CHUNK )) ids="" start=0 m thr id
  while [ $start -lt $n ]; do
    m=$(( n - start < CHUNK ? n - start : CHUNK ))
    thr=$(( (maxrun + nArr - 1) / nArr )); [ $thr -gt $m ] && thr=$m
    local cmd=("${SB[@]}" --job-name="$name" --array=0-$((m - 1))%$thr
               --export=ALL,OFFSET=$((first + start)) ${dep:+--dependency=$dep}
               --output="$OUT/logs/slurm/${name}_%A_%a.log" "$@" "$script")
    if [ "$DRY_RUN" = 1 ]; then
      printf '%q ' "${cmd[@]}" >&2; echo >&2; id="DRYRUN$start"
    else
      id=$("${cmd[@]}")
      echo "$name $id $((first + start))" >> "$OUT/jobs/submitted.txt"   # read by check_runs.py
    fi
    ids="$ids:$id"
    start=$((start + m))
  done
  echo "${ids#:}"
}

# job ids and task offsets of this submission, for examples/check_runs.py
[ "$DRY_RUN" = 1 ] || echo "per_run $PER_RUN" > "$OUT/jobs/submitted.txt"
FIT=$(submitArrays crowd_fit 0 "$NTASKS" "$CORES" "$OUT/jobs/fit.sh" "" \
      --cpus-per-task=1 --mem="$MEM" --time="$TIME")
STITCH=$(submitArrays crowd_stitch 1 "$NRUN" "$NRUN" "$OUT/jobs/stitch.sh" "afterany:$FIT" \
         --cpus-per-task=1 --mem=16G --time=00:30:00)

echo
[ "$DRY_RUN" = 1 ] && echo "dry run: nothing submitted" \
  || echo "submitted fit job(s) ${FIT//:/ } and stitch job(s) ${STITCH//:/ }"
echo "results in $OUT/visit<VISIT>_det<DDD>/ (logs in each run's logs/)"
echo "follow:  python3 $PKG/examples/check_runs.py $OUT     (one line per run: tasks, tiles, last log line)"

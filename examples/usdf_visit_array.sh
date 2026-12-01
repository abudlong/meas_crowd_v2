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

# Fit every detector of one visit with meas_crowd at USDF, as Slurm job arrays (split into
# several arrays when the cluster's MaxArraySize is smaller than the number of tasks).
#   OUT=/sdf/data/rubin/user/$USER/crowd/visit433 PKG=$HOME/meas_crowd bash examples/usdf_visit_array.sh
#
# Array task i  ->  detector DETS[i / PER_DET], share (i % PER_DET) of that detector's 110 tiles.
# Each detector gets its own output folder $OUT/det_NNN; one stitch task per detector follows,
# then a summary job writes $OUT/logs/visit_timing.log: the run time of every detector and of
# the whole visit (from the start/end times every task records in $OUT/timing/).
set -euo pipefail
export VISIT=${VISIT:-2025062100433}
export REPO=${REPO:-dp2_prep}
export COLL=${COLL:-LSSTCam/runs/DRP/DP2}
export PER_DET=${PER_DET:-5}          # array tasks (1 CPU each) per detector; 189 x 5 = 945 CPUs
MAXRUN=${MAXRUN:-1000}                # cap on simultaneously running fit tasks (= cores), all arrays
CHUNK=${CHUNK:-}                      # tasks per job array (default: the cluster's MaxArraySize - 1)
MEM=${MEM:-16G}                       # memory per fit task (8G was OOM-killed on detector 94)
export CONFIG=${CONFIG:-stellar}
export PLOTS=${PLOTS:-none}           # 'sample' writes 7 tiles of plots per detector (slower)
export OUT=${OUT:?set OUT=output directory}
export PKG=${PKG:-$HOME/meas_crowd}
export DETFILE="$OUT/detectors.txt"
mkdir -p "$OUT/logs" "$OUT/timing" "$OUT/jobs"

# the stack setup every job runs first
cat > "$OUT/jobs/setup.sh" <<'EOS'
source /sdf/group/rubin/sw/w_latest/loadLSST.bash
setup lsst_distrib
setup -k -r "$PKG"
export OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1
EOS

# Detectors that actually have a visit_image for this visit in the collection
if [ ! -s "$DETFILE" ]; then
  bash -c "source $OUT/jobs/setup.sh && python - <<EOP
from lsst.daf.butler import Butler
b = Butler('$REPO', collections='$COLL')
refs = b.query_datasets('visit_image', where='instrument=\'LSSTCam\' and visit=$VISIT', limit=None)
print('\n'.join(str(d) for d in sorted({r.dataId['detector'] for r in refs})))
EOP" > "$DETFILE"
fi
NDET=$(wc -l < "$DETFILE")
NTASKS=$((NDET * PER_DET))
echo "visit $VISIT: $NDET detectors x $PER_DET tasks = $NTASKS array tasks"

# one fit task: its share of one detector's tiles; records "fit DET TASK START END EXITCODE"
cat > "$OUT/jobs/fit.sh" <<'EOS'
#!/bin/bash
i=$((SLURM_ARRAY_TASK_ID + ${OFFSET:-0}))            # task index over the whole visit
exec > "$OUT/logs/fit_$i.log" 2>&1
source "$OUT/jobs/setup.sh"
DET=$(sed -n "$((i / PER_DET + 1))p" "$DETFILE")
K=$((i % PER_DET))
D=$OUT/det_$(printf %03d "$DET")
mkdir -p "$D"
T0=$(date +%s)
echo "detector $DET, task $K of $PER_DET, started $(date)"
python "$PKG/bin.src/crowdDetector.py" fit "$VISIT" "$DET" --out "$D" --task-index "$K" \
  --n-tasks "$PER_DET" --repo "$REPO" --collection "$COLL" --config "$CONFIG" --plots "$PLOTS" --n-jobs 1
RC=$?
T1=$(date +%s)
echo "fit $DET $K $T0 $T1 $RC" > "$OUT/timing/fit_${DET}_${K}.txt"
echo "detector $DET, task $K: exit $RC, $((T1 - T0)) s"
exit $RC
EOS

# one stitch task per detector; records "stitch DET START END EXITCODE"
cat > "$OUT/jobs/stitch.sh" <<'EOS'
#!/bin/bash
j=$((SLURM_ARRAY_TASK_ID + ${OFFSET:-0}))            # line of detectors.txt
exec > "$OUT/logs/stitch_$j.log" 2>&1
source "$OUT/jobs/setup.sh"
DET=$(sed -n "${j}p" "$DETFILE")
D=$OUT/det_$(printf %03d "$DET")
T0=$(date +%s)
python "$PKG/bin.src/crowdDetector.py" stitch --out "$D" && python "$PKG/bin.src/crowdDetector.py" plot --out "$D"
RC=$?
T1=$(date +%s)
echo "stitch $DET $T0 $T1 $RC" > "$OUT/timing/stitch_${DET}.txt"
echo "detector $DET stitch: exit $RC, $((T1 - T0)) s"
exit $RC
EOS

rm -f "$OUT"/timing/*.txt                  # times of this submission only
echo "submit $(date +%s)" > "$OUT/timing/submit.txt"
SB="sbatch --parsable --partition=milano --account=rubin:developers --export=ALL"

mkdir -p "$OUT/logs/slurm"
# largest job array the cluster accepts (indices 0 .. MaxArraySize-1)
if [ -z "$CHUNK" ]; then
  MAXARR=$(scontrol show config 2>/dev/null | awk -F= '/^MaxArraySize/ {gsub(/ /, "", $2); print $2}')
  CHUNK=$(( ${MAXARR:-1001} - 1 ))
fi

# submitArrays NAME FIRST N SCRIPT DEPENDENCY [sbatch options...]: tasks FIRST .. FIRST+N-1 as
# arrays of at most CHUNK tasks (each task sees OFFSET + its array index); prints the job ids
submitArrays() {
  local name=$1 first=$2 n=$3 script=$4 dep=$5; shift 5
  local nArr=$(( (n + CHUNK - 1) / CHUNK )) ids="" start=0
  while [ $start -lt $n ]; do
    local m=$(( n - start < CHUNK ? n - start : CHUNK ))
    local thr=$(( (MAXRUN + nArr - 1) / nArr )); [ $thr -gt $m ] && thr=$m
    local id
    id=$($SB --job-name=$name --array=0-$((m - 1))%$thr --export=ALL,OFFSET=$((first + start)) \
         ${dep:+--dependency=$dep} --output="$OUT/logs/slurm/${name}_%A_%a.log" "$@" "$script")
    ids="$ids:$id"
    start=$((start + m))
  done
  echo "${ids#:}"
}

FIT=$(submitArrays crowd_visit_fit 0 $NTASKS "$OUT/jobs/fit.sh" "" \
      --cpus-per-task=1 --mem=$MEM --time=02:00:00)
STITCH=$(submitArrays crowd_visit_stitch 1 $NDET "$OUT/jobs/stitch.sh" "afterany:$FIT" \
         --cpus-per-task=1 --mem=16G --time=00:30:00)

$SB --dependency=afterany:$STITCH --job-name=crowd_visit_timing --cpus-per-task=1 --mem=2G \
  --time=00:10:00 --output="$OUT/logs/visit_timing_job.log" \
  --wrap="python3 $PKG/examples/visit_timing.py $OUT --per-det $PER_DET" >/dev/null

echo "arrays of at most $CHUNK tasks: fit job(s) ${FIT//:/ }, stitch job(s) ${STITCH//:/ } + timing summary;"
echo "results in $OUT/det_*/, run times in $OUT/logs/visit_timing.log"

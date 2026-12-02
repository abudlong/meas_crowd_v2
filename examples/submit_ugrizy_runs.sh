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

# Submit meas_crowd whole-detector runs for six overlapping LSSTCam detectors (one per band) at USDF.
#
#   bash submit_ugrizy_runs.sh                      # submit all six bands
#   BANDS="u g" bash submit_ugrizy_runs.sh          # only some bands
#   DRY_RUN=1 bash submit_ugrizy_runs.sh            # print the commands, submit nothing
#   BANDS="r2" R2_VISIT=<visit> R2_DETECTOR=<det> bash submit_ugrizy_runs.sh
#                                                   # a second r visit, for the repeatability test
#                                                   # (band_coverage.ipynb finds the best one)
#
# Each band is one Slurm job: fit every tile of the detector (NCPU tiles at a time), stitch the
# tiles into detector_mosaic.fits + detector_catalog.fits, and draw the detector plots.  Each band
# writes to its own folder, OUT_ROOT/<band>_visit<V>_det<D>/, and OUT_ROOT/runs.txt lists them all
# for the analysis notebook (ugrizy_analysis.ipynb).
#
# Re-running this script resubmits: tiles already on disk are skipped, so only missing tiles (after
# a timeout, out-of-memory or failure) are fitted, and the stitch is redone.  Nothing outside
# OUT_ROOT is written; in particular your earlier r and g runs are not touched.
#
# Progress: every HEARTBEAT seconds the fit writes a line to its log with the elapsed time, memory,
# tile files written and the pipeline function it is in (crowd_heartbeat.py, kept next to this script).
#
# The jobs run on compute nodes: logging out or losing the connection does not stop them.
#
# Follow the jobs:    bash check_ugrizy_runs.sh
#                     squeue -u $USER
#                     tail -f OUT_ROOT/<band>_visit<V>_det<D>/logs/run_<jobid>.log
#                     ls OUT_ROOT/<band>_visit<V>_det<D>/tile_*.fits | wc -l     (out of ~110)
set -euo pipefail

# ---------------------------------------------------------------- settings
PKG=${PKG:-/sdf/data/rubin/user/abudlong/code/build/meas_crowd_v2}       # your built meas_crowd checkout
OUT_ROOT=${OUT_ROOT:-/sdf/data/rubin/user/$USER/crowdedFields/ugrizy_overlap}
STACK=${STACK:-/sdf/group/rubin/sw/w_latest/loadLSST.bash}  # the stack meas_crowd was built with
CONFIG=${CONFIG:-fast}         # fast = FAST_STELLAR_FIELD_CONFIG (as the r run of run_detector_fast.ipynb);
                               # stellar | crowded | path to a JSON configuration
PLOTS=${PLOTS:-sample}         # all diagnostic plots for: sample (7 tiles) | all | none
REPO=${REPO:-dp2_prep}
COLLECTION=${COLLECTION:-LSSTCam/runs/DRP/DP2}
NCPU=${NCPU:-16}               # tiles fitted at once in one job
MEM=${MEM:-64G}                # memory for the job (all NCPU tile workers together)
TIME=${TIME:-08:00:00}
PARTITION=${PARTITION:-milano} # partition / account: sacctmgr show assoc user=$USER
ACCOUNT=${ACCOUNT:-rubin:developers}
BANDS=${BANDS:-"u g r i z y"}
DRY_RUN=${DRY_RUN:-0}
HEARTBEAT=${HEARTBEAT:-120}    # seconds between progress lines in the log (crowd_heartbeat.py); 0 = off

# band -> visit, detector
declare -A VISIT=( [u]=2025072000108 [g]=2025062100385 [r]=2025062100433
                   [i]=2025070100196 [z]=2025071300556 [y]=2025070400285 )
declare -A DET=(   [u]=176 [g]=144 [r]=144 [i]=124 [z]=156 [y]=40 )
# r2: a second r visit over the r detector, for the repeatability test (set R2_VISIT, R2_DETECTOR)
if [[ -n "${R2_VISIT:-}" || -n "${R2_DETECTOR:-}" ]]; then
    [[ -n "${R2_VISIT:-}" && -n "${R2_DETECTOR:-}" ]] || { echo "set both R2_VISIT and R2_DETECTOR" >&2; exit 1; }
    VISIT[r2]=$R2_VISIT
    DET[r2]=$R2_DETECTOR
fi

# ---------------------------------------------------------------- checks
CLI="$PKG/bin.src/crowdDetector.py"
[[ -f "$CLI" ]] || { echo "no $CLI: set PKG to your meas_crowd checkout" >&2; exit 1; }
[[ -f "$STACK" ]] || { echo "no $STACK: set STACK to the loadLSST.bash you built meas_crowd with" >&2; exit 1; }
HB="$(cd "$(dirname "$0")" && pwd)/crowd_heartbeat.py"    # next to this script
if [[ "$HEARTBEAT" != 0 && ! -f "$HB" ]]; then
    echo "no $HB: put crowd_heartbeat.py next to this script, or run with HEARTBEAT=0" >&2; exit 1
fi
FIT="python $CLI fit"
[[ "$HEARTBEAT" != 0 ]] && FIT="python $HB --every $HEARTBEAT $CLI fit"
command -v sbatch >/dev/null || [[ "$DRY_RUN" == 1 ]] || { echo "sbatch not found: run this on a USDF login node" >&2; exit 1; }
for b in $BANDS; do
    if [[ "$b" == r2 && -z "${VISIT[r2]:-}" ]]; then
        echo "r2 needs R2_VISIT and R2_DETECTOR (the second r visit/detector; band_coverage.ipynb finds one)" >&2; exit 1
    fi
    [[ -n "${VISIT[$b]:-}" ]] || { echo "unknown band '$b' (known: ${!VISIT[*]})" >&2; exit 1; }
done

SETUP="source $STACK && setup lsst_distrib && setup -k -r $PKG && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1"
mkdir -p "$OUT_ROOT"
RUNS="$OUT_ROOT/runs.txt"
[[ -f "$RUNS" ]] || echo "# band visit detector outdir config" > "$RUNS"

# ---------------------------------------------------------------- submit
for b in $BANDS; do
    v=${VISIT[$b]}
    d=${DET[$b]}
    OUT="$OUT_ROOT/${b}_visit${v}_det${d}"
    mkdir -p "$OUT/logs"

    STEPS="$SETUP"
    STEPS+=" && $FIT $v $d --out $OUT --config $CONFIG --plots $PLOTS --repo $REPO --collection $COLLECTION --n-jobs $NCPU --task-index 0 --n-tasks 1"
    STEPS+=" && python $CLI stitch --out $OUT"
    STEPS+=" && python $CLI plot --out $OUT"
    STEPS+=" && python $CLI plot --out $OUT --view 1840 2240 1800 2200 --sources --png $OUT/detector_zoom_centre.png"

    CMD=(sbatch --parsable --job-name="crowd_${b}" --partition="$PARTITION" --account="$ACCOUNT"
         --nodes=1 --ntasks=1 --cpus-per-task="$NCPU" --mem="$MEM" --time="$TIME"
         --output="$OUT/logs/run_%j.log" --wrap="$STEPS")
    if [[ "$DRY_RUN" == 1 ]]; then
        printf '%q ' "${CMD[@]}"; echo; echo
        JOB="(dry run)"
    else
        JOB=$("${CMD[@]}")
    fi
    # one line per band in runs.txt (replacing an earlier line for the same band)
    grep -v "^$b " "$RUNS" > "$RUNS.tmp" || true
    echo "$b $v $d $OUT $CONFIG" >> "$RUNS.tmp"
    mv "$RUNS.tmp" "$RUNS"
    echo "$b: visit $v detector $d -> job $JOB, results in $OUT"
done
echo
echo "runs listed in $RUNS (read by ugrizy_analysis.ipynb)"

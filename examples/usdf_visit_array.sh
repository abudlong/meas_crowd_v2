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

# Fit every detector of one visit with meas_crowd at USDF, as a single Slurm array.
#   OUT=/sdf/data/rubin/user/$USER/crowd/visit433 PKG=$HOME/meas_crowd bash examples/usdf_visit_array.sh
#
# Array task i  ->  detector DETS[i / PER_DET], share (i % PER_DET) of that detector's 110 tiles.
# Each detector gets its own output folder $OUT/det_NNN; one stitch task per detector follows.
set -euo pipefail
VISIT=${VISIT:-2025062100433}
REPO=${REPO:-dp2_prep}
COLL=${COLL:-LSSTCam/runs/DRP/DP2}
PER_DET=${PER_DET:-5}                 # array tasks (1 CPU each) per detector; 189 x 5 = 945 CPUs
MAXRUN=${MAXRUN:-1000}                # cap on simultaneously running tasks (= cores)
CONFIG=${CONFIG:-stellar}
PLOTS=${PLOTS:-none}                  # 'sample' writes 7 tiles of plots per detector (slower)
OUT=${OUT:?set OUT=output directory}
PKG=${PKG:-$HOME/meas_crowd}
mkdir -p "$OUT/logs"

SETUP="source /sdf/group/rubin/sw/w_latest/loadLSST.bash && setup lsst_distrib && setup -k -r $PKG && export OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1"

# Detectors that actually have a visit_image for this visit in the collection
DETFILE="$OUT/detectors.txt"
if [ ! -s "$DETFILE" ]; then
  bash -c "$SETUP && python - <<EOF
from lsst.daf.butler import Butler
b = Butler('$REPO', collections='$COLL')
refs = b.query_datasets('visit_image', where='instrument=\'LSSTCam\' and visit=$VISIT', limit=None)
print('\n'.join(str(d) for d in sorted({r.dataId['detector'] for r in refs})))
EOF" > "$DETFILE"
fi
NDET=$(wc -l < "$DETFILE")
NTASKS=$((NDET * PER_DET))
echo "visit $VISIT: $NDET detectors x $PER_DET tasks = $NTASKS array tasks"

FIT=$(sbatch --parsable --job-name=crowd_visit_fit --partition=milano --account=rubin:developers \
  --array=0-$((NTASKS - 1))%$MAXRUN --cpus-per-task=1 --mem=8G --time=02:00:00 \
  --output="$OUT/logs/fit_%a.log" \
  --wrap="$SETUP && i=\$SLURM_ARRAY_TASK_ID && DET=\$(sed -n \"\$((i / $PER_DET + 1))p\" $DETFILE) && \
D=$OUT/det_\$(printf %03d \$DET) && mkdir -p \$D && \
python $PKG/bin.src/crowdDetector.py fit $VISIT \$DET --out \$D --task-index \$((i % $PER_DET)) --n-tasks $PER_DET \
  --repo $REPO --collection $COLL --config $CONFIG --plots $PLOTS --n-jobs 1")

sbatch --dependency=afterany:$FIT --job-name=crowd_visit_stitch --partition=milano \
  --account=rubin:developers --array=1-$NDET --cpus-per-task=1 --mem=16G --time=00:30:00 \
  --output="$OUT/logs/stitch_%a.log" \
  --wrap="$SETUP && DET=\$(sed -n \"\${SLURM_ARRAY_TASK_ID}p\" $DETFILE) && D=$OUT/det_\$(printf %03d \$DET) && \
python $PKG/bin.src/crowdDetector.py stitch --out \$D && python $PKG/bin.src/crowdDetector.py plot --out \$D"

echo "submitted fit array $FIT + per-detector stitch; results in $OUT/det_*/"

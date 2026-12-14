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

# Bright-star correction test in every band: for each band's detector, fit the same 800 x 800 px region
# with the current code, (1) without the bright-star correction terms (brightCorrSigma = 1e6, the
# reference), (2) with the current defaults (terms above peak S/N 400, flux counted as "total") and
# (3) the same with the terms' flux counted as "projected" (what a PSF fit gives the correction image).
# cmd_edges_check.ipynb (part B) compares the runs in each band.
#
#   bash submit_bctests.sh                  # submit all 18 jobs (6 bands x 3 runs)
#   RUNS=projected bash submit_bctests.sh   # only some runs
#   BANDS="z y" bash submit_bctests.sh      # only some bands
#   DRY_RUN=1 bash submit_bctests.sh        # print the commands, submit nothing
#
# CMD test: the same patch of sky in every band (each band is on a different detector), larger, in its
# own folder; cmd_edges_check.ipynb part C draws the CMDs of each run:
#   python examples/matched_regions.py $CF/ugrizy_satcorr $CF/bctest_cmd/regions.txt --size 1600
#   TEST_ROOT=$CF/bctest_cmd REGIONS_FILE=$CF/bctest_cmd/regions.txt NCPU=8 TIME=12:00:00 bash submit_bctests.sh
#
# Each job fits, then stitches the tiles (detector_catalog.fits, with the saturated-star correction).
# Output: $TEST_ROOT/<band>_<run> (tile files), logs next to them.
# Re-running skips tiles already on disk (a job that timed out only fits what is missing).
set -uo pipefail

PKG=${PKG:-/sdf/data/rubin/user/abudlong/code/build/meas_crowd_v2}
CF=${CF:-/sdf/data/rubin/user/abudlong/crowdedFields}
TEST_ROOT=${TEST_ROOT:-$CF/bctest}
STACK=${STACK:-/sdf/group/rubin/sw/w_latest/loadLSST.bash}
REGION=${REGION:-"1500 2299 1500 2299"}     # x0 x1 y0 y1 on each band's detector
REGIONS_FILE=${REGIONS_FILE:-}              # lines "band x0 x1 y0 y1" (matched_regions.py: the same sky in
                                            #   every band, for CMDs); overrides REGION for the bands it lists
BANDS=${BANDS:-"u g r i z y"}
PARTITION=${PARTITION:-milano}
ACCOUNT=${ACCOUNT:-rubin:developers}
NCPU=${NCPU:-4}
MEM=${MEM:-16G}
TIME=${TIME:-04:00:00}
DRY_RUN=${DRY_RUN:-0}
RUNS=${RUNS:-"noterms default projected"}

# band -> visit, detector (as in examples/submit_ugrizy_runs.sh)
declare -A VISIT=( [u]=2025072000108 [g]=2025062100385 [r]=2025062100433
                   [i]=2025070100196 [z]=2025071300556 [y]=2025070400285 )
declare -A DET=(   [u]=176 [g]=144 [r]=144 [i]=124 [z]=156 [y]=40 )

[[ -f "$PKG/bin.src/crowdDetector.py" ]] || { echo "no $PKG/bin.src/crowdDetector.py: set PKG" >&2; exit 1; }
command -v sbatch >/dev/null || [[ "$DRY_RUN" == 1 ]] || { echo "sbatch not found: run this on a USDF login node" >&2; exit 1; }
mkdir -p "$TEST_ROOT"

# the configurations (written once; the 'default' one is the current defaults plus brightCorrSigma
# written out explicitly, so the notebook can read it back)
CFG_NOTERMS="$TEST_ROOT/fast_noterms.json"
CFG_DEFAULT="$TEST_ROOT/fast_default.json"
CFG_PROJECTED="$TEST_ROOT/fast_projected.json"   # brightCorrFlux="projected" (no step at the onset?)
if [[ ! -f "$CFG_NOTERMS" || ! -f "$CFG_DEFAULT" || ! -f "$CFG_PROJECTED" ]]; then
    if [[ "$DRY_RUN" == 1 ]]; then
        echo "(dry run) would write $CFG_NOTERMS, $CFG_DEFAULT and $CFG_PROJECTED"
    else
        # use the stack of this shell if meas_crowd already imports; else load it (set +u: the stack's
        # start-up scripts use variables that may be unset)
        ( set +u
          if ! python -c "import lsst.meas.crowd" >/dev/null 2>&1; then
              source "$STACK" >/dev/null 2>&1; setup lsst_distrib && setup -k -r "$PKG"
          fi
          python -c "
import sys, lsst.meas.crowd as c
F = c.FAST_STELLAR_FIELD_CONFIG
c.makeConfig(F, brightCorrSigma=1e6, saveTo=sys.argv[1])
c.makeConfig(F, brightCorrSigma=400, brightCorrFlux='total', saveTo=sys.argv[2])
c.makeConfig(F, brightCorrSigma=400, brightCorrFlux='projected', saveTo=sys.argv[3])
print('configs written:', *sys.argv[1:])" "$CFG_NOTERMS" "$CFG_DEFAULT" "$CFG_PROJECTED" ) \
            || { echo "could not write the configurations (is the stack set up?)" >&2; exit 1; }
    fi
fi

for b in $BANDS; do
    [[ -n "${VISIT[$b]:-}" ]] || { echo "unknown band '$b'" >&2; exit 1; }
    REG="$REGION"
    if [[ -n "$REGIONS_FILE" ]]; then
        [[ -f "$REGIONS_FILE" ]] || { echo "no $REGIONS_FILE" >&2; exit 1; }
        R_=$(awk -v b="$b" '$1 == b {print $2, $3, $4, $5}' "$REGIONS_FILE")
        if [[ -n "$R_" ]]; then REG="$R_"; else echo "WARNING: $b not in $REGIONS_FILE, using REGION=$REGION" >&2; fi
    fi
    for run in $RUNS; do
        OUT="$TEST_ROOT/${b}_${run}"
        CFG="$TEST_ROOT/fast_${run}.json"
        WRAP="source $STACK; setup lsst_distrib && setup -k -r $PKG && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1 && python -u $PKG/bin.src/crowdDetector.py fit ${VISIT[$b]} ${DET[$b]} --config $CFG --region $REG --plots none --out $OUT && python -u $PKG/bin.src/crowdDetector.py stitch --out $OUT"
        CMD=(sbatch --parsable --job-name="bct_${b}_${run}" --partition="$PARTITION" --account="$ACCOUNT"
             --nodes=1 --ntasks=1 --cpus-per-task="$NCPU" --mem="$MEM" --time="$TIME"
             --output="$TEST_ROOT/${b}_${run}.log" --wrap="$WRAP")
        if [[ "$DRY_RUN" == 1 ]]; then
            printf '%q ' "${CMD[@]}"; echo; echo
        else
            JOB=$("${CMD[@]}") && echo "$b $run: visit ${VISIT[$b]} detector ${DET[$b]} region $REG -> job $JOB, tiles in $OUT"
        fi
    done
done
echo
echo "follow:  squeue -u \$USER -o '%.10i %.18j %.2t %.10M %R' | grep bct_"
echo "check:   for d in $TEST_ROOT/*_noterms $TEST_ROOT/*_default $TEST_ROOT/*_projected; do echo \"\$(ls \$d/tile_*.fits 2>/dev/null | wc -l) tiles  \$d\"; done"

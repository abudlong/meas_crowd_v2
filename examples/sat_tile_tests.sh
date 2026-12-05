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

# Refit ONE tile of a finished run with several saturated-star settings, one Slurm job each,
# to find which setting removes the bright-end tail (saturated stars too faint against Gaia).
#
#   RUN=$CF/det116_fallback_test/visit2025071900175_det116 TILE=x1489_y0364 \
#     bash examples/sat_tile_tests.sh
#   python examples/sat_compare.py $CF/det116_fallback_test/sat_tests_x1489_y0364    # when done
#
# Every variant starts from the run's own config.json (so the same preset) and changes one thing:
#   base        unchanged (checks the tile reproduces the run)
#   nearsat07   pixels above 0.7 x the saturation level excluded too (non-linear near saturation)
#   nearsat05   ... above 0.5 x
#   grow4       4 px (instead of 2) around saturated pixels excluded
#   extfar      the PSF model's own profile kept to 17-19.5 px, a fitted Moffat beyond (default 12-16)
#   extnear     ... only to 8-12 px
#   piff41      PIFF PSF model 41 px instead of 25 (reaches 20 px; extfar = base with 25 px kernels)
#   wingsfar    the measured wing profile replaces the PSF model's only beyond 3.5-5 FWHM
#   nowings     no wing profile from the bright stars (the PSF model's own extended wings)
# wingsfar / nowings change nothing when the wing measurement is rejected ("wings from stars:
# Moffat fit degenerate ... wings NOT changed" in the log, as on det 116): then the extended
# kernel always comes from psfExtBlend, which extfar / extnear vary instead (not run by default).
# VARIANTS="base nearsat07" picks some; TEST= sets the output folder; DRY_RUN=1 prints only.
set -euo pipefail
RUN=${RUN:?set RUN=a finished run folder (visit..._det...)}
TILE=${TILE:?set TILE=a tile name, e.g. x1489_y0364}
TILE=${TILE#b\'}; TILE=${TILE%\'}                          # b'x1489_y0364_...' as printed from bytes
[[ $TILE =~ ^x[0-9]+_y[0-9]+ ]] || { echo "TILE=$TILE is not a tile name like x1489_y0364 (from the tile list)" >&2; exit 1; }
PKG=${PKG:-$HOME/meas_crowd}
STACK=${STACK:-/sdf/group/rubin/sw/w_latest/loadLSST.bash}
REPO=${REPO:-dp2_prep}
COLL=${COLL:-LSSTCam/runs/DRP/DP2}
TEST=${TEST:-$(dirname "$RUN")/sat_tests_${TILE%%_*}_$(echo "$TILE" | cut -d_ -f2)}
VARIANTS=${VARIANTS:-"base nearsat07 nearsat05 grow4 extfar extnear"}
DRY_RUN=${DRY_RUN:-0}

[ -f "$RUN/config.json" ] || { echo "no $RUN/config.json" >&2; exit 1; }
[ -f "$PKG/bin.src/crowdDetector.py" ] || { echo "no $PKG/bin.src/crowdDetector.py: set PKG" >&2; exit 1; }
B=$(basename "$RUN")
VISIT=$(echo "$B" | sed -n 's/^visit\([0-9]*\)_det.*/\1/p')
DET=$((10#$(echo "$B" | sed -n 's/.*_det\([0-9]*\).*/\1/p')))
X=$(echo "$TILE" | sed -n 's/^x\([0-9]*\)_y.*/\1/p'); X=$((10#$X))
Y=$(echo "$TILE" | sed -n 's/^x[0-9]*_y\([0-9]*\).*/\1/p'); Y=$((10#$Y))
[ -n "$VISIT" ] && [ -n "$X" ] && [ -n "$Y" ] || { echo "cannot read visit / tile from $RUN $TILE" >&2; exit 1; }
mkdir -p "$TEST/configs"
echo "visit $VISIT detector $DET, tile x $X y $Y -> $TEST"

python3 - "$RUN/config.json" "$TEST/configs" $VARIANTS <<'EOP'
import json, os, sys
src, dst, variants = sys.argv[1], sys.argv[2], sys.argv[3:]
base = json.load(open(src))
if base.get("refitPsf") is False:
    print(f"note: {src} has refitPsf false (a manual visit-PSF refit?); config_original.json may be the run's")
changes = dict(base={}, nearsat07=dict(nearSatFrac=0.7), nearsat05=dict(nearSatFrac=0.5),
               grow4=dict(satGrowPx=4), extfar=dict(psfExtBlend=[17.0, 19.5]), piff41=dict(piffStampSize=41),
               extnear=dict(psfExtBlend=[8.0, 12.0]), wingsfar=dict(wingBlendFwhm=[3.5, 5.0]),
               nowings=dict(wingsFromStars=False))
for v in variants:
    if v not in changes:
        sys.exit(f"unknown variant {v}: one of {', '.join(changes)}")
    cfg = dict(base, **changes[v])
    json.dump(cfg, open(os.path.join(dst, f"{v}.json"), "w"), indent=1)
    same = changes[v] and all(base.get(k) == val for k, val in changes[v].items())
    print(f"  {v}: {changes[v] or 'unchanged'}" + ("  (already the run's setting: same as base)" if same else ""))
EOP

for v in $VARIANTS; do
  D=$TEST/$v
  mkdir -p "$D"
  CMD="source '$STACK' && setup lsst_distrib && setup -k -r '$PKG' && \
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1 && \
python '$PKG/bin.src/crowdDetector.py' fit $VISIT $DET --out '$D' --region $X $X $Y $Y \
--n-tasks 1 --task-index 0 --n-jobs 1 --plots none --repo '$REPO' --collection '$COLL' \
--config '$TEST/configs/$v.json' --overwrite"
  if [ "$DRY_RUN" = 1 ]; then echo "$CMD"; continue; fi
  sbatch --parsable -p milano -A rubin:developers -c 1 --mem 16G -t 2:00:00 -J "sat_$v" \
    -o "$TEST/$v.log" --wrap "$CMD" | sed "s/^/  $v: job /"
done
echo "follow: squeue -u \$USER -n $(echo $VARIANTS | sed 's/\([^ ]*\)/sat_\1/g; s/ /,/g')"
echo "then:   python $PKG/examples/sat_compare.py $TEST"

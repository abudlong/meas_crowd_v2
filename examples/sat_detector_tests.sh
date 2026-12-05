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

# Refit a WHOLE detector once per saturated-star setting (each a full usdf_runs.sh run), and link
# them, with the finished run as "base", into one folder for delta_mag_check.ipynb's last section
# (SAT_TEST_DIR = that folder).  A whole detector has hundreds of saturated stars; one tile has few.
#
#   RUN=$CF/det116_fallback_test/visit2025071900175_det116 bash examples/sat_detector_tests.sh
#
# Variants (one change each to the run's own config.json, as in sat_tile_tests.sh):
#   grow4      4 px (instead of 2) around saturated pixels excluded
#   nearsat05  pixels above 0.5 x the saturation level excluded too
#   nearsat07  ... above 0.7 x
#   extfar     the PSF model's own profile kept to 17-19.5 px (a fitted Moffat beyond; default 12-16)
#   extnear    ... only to 8-12 px
#   piff41     PIFF PSF model 41 px (instead of 25): the model itself reaches 20 px, and the
#              Moffat extension starts at 12-16 px as configured (a 25 px kernel caps it at 9-11 px,
#              so extfar = base there)
# Default VARIANTS="grow4 nearsat05 extfar".  Each run goes to $(dirname of RUN's OUT)/<det>_sat_<variant>;
# COMPARE= sets the folder of links (default: next to them, sat_compare_<visit>_det<det>).
# DRY_RUN=1 prints the plan.  CORES / MEM / TIME are passed on to usdf_runs.sh.
set -euo pipefail
RUN=${RUN:?set RUN=a finished run folder (.../visit..._det...)}
RUN=${RUN%/}
PKG=${PKG:-$HOME/meas_crowd}
VARIANTS=${VARIANTS:-"grow4 nearsat05 extfar"}
DRY_RUN=${DRY_RUN:-0}
[ -f "$RUN/config.json" ] || { echo "no $RUN/config.json" >&2; exit 1; }
[ -f "$PKG/examples/usdf_runs.sh" ] || { echo "no $PKG/examples/usdf_runs.sh: set PKG" >&2; exit 1; }
B=$(basename "$RUN")
VISIT=$(echo "$B" | sed -n 's/^visit\([0-9]*\)_det.*/\1/p')
DDD=$(echo "$B" | sed -n 's/.*_det\([0-9]*\).*/\1/p')
[ -n "$VISIT" ] && [ -n "$DDD" ] || { echo "RUN must end in visit<VISIT>_det<DET>: $RUN" >&2; exit 1; }
DET=$((10#$DDD))
TOP=$(dirname "$(dirname "$RUN")")                 # e.g. $CF
COMPARE=${COMPARE:-$TOP/sat_compare_${VISIT}_det$DDD}
mkdir -p "$COMPARE/configs"

python3 - "$RUN/config.json" "$COMPARE/configs" $VARIANTS <<'EOP'
import json, os, sys
src, dst, variants = sys.argv[1], sys.argv[2], sys.argv[3:]
base = json.load(open(src))
if base.get("refitPsf") is False:
    print(f"note: {src} has refitPsf false (a manual visit-PSF refit?); config_original.json may be the run's")
changes = dict(grow4=dict(satGrowPx=4), nearsat05=dict(nearSatFrac=0.5), nearsat07=dict(nearSatFrac=0.7),
               extfar=dict(psfExtBlend=[17.0, 19.5]), piff41=dict(piffStampSize=41), extnear=dict(psfExtBlend=[8.0, 12.0]))
for v in variants:
    if v not in changes:
        sys.exit(f"unknown variant {v}: one of {', '.join(changes)}")
    json.dump(dict(base, **changes[v]), open(os.path.join(dst, f"{v}.json"), "w"), indent=1)
    print(f"  {v}: {changes[v]}")
EOP

ln -sfn "$RUN" "$COMPARE/base"
for v in $VARIANTS; do
  OUTV=$TOP/det${DDD}_sat_$v
  echo "== $v -> $OUTV"
  ln -sfn "$OUTV/$B" "$COMPARE/$v"
  DRY_RUN=$DRY_RUN OUT=$OUTV CONFIG=$COMPARE/configs/$v.json bash "$PKG/examples/usdf_runs.sh" "$VISIT:$DET"
done
echo
echo "comparison folder: $COMPARE  (base -> $RUN)"
echo "when every run is stitched (python examples/check_tiles.py $TOP/det${DDD}_sat_<variant>):"
echo "  delta_mag_check.ipynb, last section: SAT_TEST_DIR = \"$COMPARE\""

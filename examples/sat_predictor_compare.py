#!/usr/bin/env python3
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

"""Which measure of saturation gives the best saturated-star correction?  Cross-validated, per run.

python examples/sat_predictor_compare.py RUN_DIR [RUN_DIR ...]   (RUN_DIR: a stitched detector run)

For each predictor (lsst.meas.crowd.saturation.PREDICTORS) the saturated Gaia stars are corrected with
curves built from the other stars (5-fold cross-validation) and the table gives, after the correction:
the median (0 = unbiased) and robust scatter of their Gaia residual, the scatter beyond what unsaturated
stars show against Gaia (ownScatter), and the share of them inside the curve's range (coverage).  The
best predictor has the smallest ownScatter at a similar coverage.  Then re-stitch with it:
crowdDetector.py stitch --out RUN_DIR --sat-predictor NAME.  Reads the mosaic; changes nothing.
"""
import os
import sys

from astropy.table import Table

from lsst.meas.crowd import detector as det
from lsst.meas.crowd import saturation as sat

for d in sys.argv[1:]:
    m = det.loadMosaic(d)
    if m["catalog"] is None:
        print(f"{d}: no catalogue")
        continue
    rows = sat.comparePredictors(m["catalog"], m["bad"] | (m["tile"] < 0), m["x0"], m["y0"])
    t = Table(rows)
    for c in ("coverage", "median", "scatter", "ownScatter", "floor", "lo", "hi"):
        t[c].format = ".3f"
    print(f"\n=== {os.path.basename(os.path.normpath(d))} (stitched with predictor "
          f"{m['catalog'].meta.get('SATPRED', 'radius')}) [mag]")
    t.pprint(max_lines=-1, max_width=-1)

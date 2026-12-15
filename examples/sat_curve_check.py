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

"""Does the stitch's saturation curve centre its own calibration stars?  Uses the library itself.

python examples/sat_curve_check.py RUN_DIR [RUN_DIR ...]      (RUN_DIR holds detector_catalog.fits)

Per run: the median Gaia residual of the calibration stars after the correction (0 by construction if the
curve fits them), per bin of saturation_correction.csv before and after, stars in gaps between bins, and the
corrected Gaia stars left out of the calibration (colour outside 0-3, extended).
"""
import os
import sys

import numpy as np
from astropy.table import Table

from lsst.meas.crowd import saturation as sat


def readCurve(p):
    lines = open(p).read().splitlines()
    k = next(i for i, l in enumerate(lines) if l.startswith("radiusPx"))
    return Table.read("\n".join(lines[k:]), format="ascii.csv")


def check(d):
    t = Table.read(os.path.join(d, "detector_catalog.fits"))
    m = t.meta
    print(f"\n=== {os.path.basename(os.path.normpath(d))}: {m.get('SATCORR')}; colour term on "
          f"{m.get('SATFIT0')}-{m.get('SATFIT1')}; radii {m.get('SATRMIN')}-{m.get('SATRMAX')} px; "
          f"floor {m.get('SATFLOOR')}; scatter {m.get('SATSCAT')}")
    print(f"    library: {sat.__file__}")
    fitMag = (m["SATFIT0"], m["SATFIT1"]) if "SATFIT0" in m else None
    delta, coef, fr = sat.gaiaColourResiduals(t, fitMag=fitMag, returnRange=True)   # exactly the stitch's
    isSat = np.asarray(t["bcNSatCore"]) > 0
    rad, corr = np.asarray(t["satRadius"], float), np.asarray(t["satCorr"], float)
    app = np.asarray(t["satCorrApplied"], bool)
    after = delta - corr
    calib = isSat & app & np.isfinite(after) & np.isfinite(rad)
    unsFit = ~isSat & np.isfinite(delta) & (np.asarray(t["psfMag"]) > fr[0]) & (np.asarray(t["psfMag"]) < fr[1])
    print(f"    calibration stars {calib.sum()} (stitch's SATNCAL {m.get('SATNCAL')}); saturated {isSat.sum()}, "
          f"corrected {app.sum()}")
    print(f"    median after correction [mmag]: calibration stars {1000 * np.median(after[calib]):+.0f}; "
          f"before {1000 * np.median(delta[calib]):+.0f}; unsaturated fit stars {1000 * np.median(delta[unsFit]):+.0f}")
    bprp = np.asarray(t["gaiaBpRp"], float)
    ext = np.asarray(t["extended"], bool) if "extended" in t.colnames else np.zeros(len(t), bool)
    out = isSat & app & np.isfinite(rad) & np.asarray(t["gaiaMatch"], bool) & ~np.isfinite(delta)
    print(f"    corrected Gaia stars NOT in the calibration: {out.sum()} (BP-RP outside 0-3: "
          f"{(out & ((bprp <= 0) | (bprp >= 3))).sum()}, extended: {(out & ext).sum()})")
    p = os.path.join(d, sat.SAT_CORRECTION_FILE)
    if not os.path.exists(p):
        return
    c = readCurve(p)
    print("    bin  rLo-rHi px   n(csv) n(now)  curve  median(before)  median(after) [mmag]  "
          "stars between this bin and the next: n, median(after)")
    for i, r in enumerate(c):
        inB = calib & (rad >= r["rLo"]) & (rad < r["rHi"])
        line = (f"    {i:3d} {r['rLo']:5.2f}-{r['rHi']:5.2f} {int(r['nStars']):6d} {inB.sum():6d} "
                f"{1000 * r['deltaMag']:+6.0f} {1000 * np.median(delta[inB]) if inB.any() else np.nan:+14.0f} "
                f"{1000 * np.median(after[inB]) if inB.any() else np.nan:+14.0f}")
        if i + 1 < len(c):
            gap = calib & (rad >= r["rHi"]) & (rad < c["rLo"][i + 1])
            if gap.any():
                line += f"     gap: {gap.sum()}, {1000 * np.median(after[gap]):+.0f}"
        print(line)


for d in sys.argv[1:]:
    check(d)

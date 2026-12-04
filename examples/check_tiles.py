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

"""Per-tile quality of finished runs: the tiles whose fit stands out, and the PSF each kept.

    python examples/check_tiles.py OUT                 # every visit*_det* run in OUT
    python examples/check_tiles.py OUT/visit..._det116  # one run
    python examples/check_tiles.py OUT --all            # every tile, not only those that stand out

Needs numpy and astropy (any LSST stack; no Butler).  Per run: tile count, median PSF FWHM and
median ap - PSF of the tiles, how many tiles kept their own PSF / the visit PSF (header PSFMODE,
written by the PSF fallback), and one line per tile that stands out:

* ap - PSF: median aperture - PSF magnitude of its S/N > 20 point sources beyond +/- 0.1 mag
  (the PSF misses light);
* FWHM: more than 1.3 x the tiles' median (or less than its inverse);
* offset / sigma: median residual/sigma of its interior beyond +/- 0.5, or robust sigma above 2.5;
* PSF: its first fit's own PSF failed the fit's check (PSFFAIL), with the PSF it kept.
"""

import argparse
import glob
import os
import sys
from collections import Counter

import numpy as np


def tileRow(path):
    """Numbers of one tile file."""
    from astropy.io import fits
    from astropy.table import Table
    with fits.open(path) as hl:
        h = hl[0].header
        hc = hl["CATALOG"].header
        cat = Table.read(hl["CATALOG"])
        sl = (slice(h["IY0"] - h["Y0"], h["IY1"] - h["Y0"] + 1),
              slice(h["IX0"] - h["X0"], h["IX1"] - h["X0"] + 1))
        names = [x.name for x in hl]
        if "RESIDUAL_SIGMA" in names:
            rs = np.asarray(hl["RESIDUAL_SIGMA"].data[sl], float)
        else:
            d, m, v = (np.asarray(hl[e].data[sl], float) for e in ("DATA", "MODEL", "VARIANCE"))
            with np.errstate(invalid="ignore", divide="ignore"):
                rs = (d - m) / np.sqrt(v)
        if "BAD" in names:
            rs = np.where(hl["BAD"].data[sl] != 0, np.nan, rs)
    v = rs[np.isfinite(rs)]
    med = float(np.median(v)) if v.size else np.nan
    sig = float(1.4826 * np.median(np.abs(v - med))) if v.size else np.nan
    ap = np.asarray(cat["apMinusPsf"], float) if "apMinusPsf" in cat.colnames else np.full(len(cat), np.nan)
    ok = np.isfinite(ap) & (np.asarray(cat["psfSnr"], float) > 20 if "psfSnr" in cat.colnames else False)
    if "extended" in cat.colnames:
        ok &= ~np.asarray(cat["extended"], bool)
    return dict(name=str(h.get("TILE", os.path.basename(path)[5:-5])), fwhm=float(hc.get("FWHM", np.nan)),
                apPsf=float(np.median(ap[ok])) if ok.sum() >= 5 else np.nan, medRs=med, sigRs=sig,
                psfMode=str(h.get("PSFMODE", "")), psfFail=str(h.get("PSFFAIL", "")),
                minutes=float(h.get("SECONDS", np.nan)) / 60)


def checkRun(runDir, showAll=False, maxApPsf=0.1, maxFwhmRatio=1.3, maxOffset=0.5, maxSigma=2.5):
    """Print one run's summary and its tiles that stand out; return how many stand out."""
    files = sorted(glob.glob(os.path.join(runDir, "tile_*.fits")))
    print(f"== {os.path.basename(os.path.normpath(runDir))}: {len(files)} tiles"
          + ("" if os.path.exists(os.path.join(runDir, "detector_catalog.fits")) else ", NOT stitched"))
    rows = []
    for f in files:
        try:
            rows.append(tileRow(f))
        except Exception as e:
            print(f"   {os.path.basename(f)}: unreadable ({type(e).__name__}: {e})")
    if not rows:
        return 0
    fw = np.array([r["fwhm"] for r in rows])
    medF = np.nanmedian(fw)
    medAp = np.nanmedian([r["apPsf"] for r in rows])
    medSig = np.nanmedian([r["sigRs"] for r in rows])
    print(f"   median FWHM {medF:.2f} px, median ap - PSF {medAp:+.3f} mag, "
          f"median robust sigma of residual/sigma {medSig:.2f}")
    modes = Counter(r["psfMode"] or "none" for r in rows)
    note = "   (none = fitted without the PSF fallback, or with refitPsf false)" if "none" in modes else ""
    print("   PSF kept: " + ", ".join(f"{k} {v}" for k, v in sorted(modes.items())) + note)
    nOut = 0
    for r in rows:
        why = []
        if np.isfinite(r["apPsf"]) and abs(r["apPsf"]) > maxApPsf:
            why.append("ap-PSF")
        if np.isfinite(r["fwhm"]) and not (medF / maxFwhmRatio <= r["fwhm"] <= medF * maxFwhmRatio):
            why.append("FWHM")
        if np.isfinite(r["medRs"]) and abs(r["medRs"]) > maxOffset:
            why.append("offset")
        if np.isfinite(r["sigRs"]) and r["sigRs"] > maxSigma:
            why.append("sigma")
        if r["psfFail"]:
            why.append(f"PSF: kept {r['psfMode']}, first fit {r['psfFail']}")
        if why or showAll:
            nOut += bool(why)
            print(f"   {r['name']:<22} FWHM {r['fwhm']:5.2f}  ap-PSF {r['apPsf']:+7.3f}  r/sigma median "
                  f"{r['medRs']:+5.2f} robust sigma {r['sigRs']:5.2f}  {r['minutes']:5.1f} min  "
                  + ("<- " + "; ".join(why) if why else ""))
    if not nOut:
        print("   no tile stands out")
    return nOut


def main(argv=None):
    """Check every run of an OUT folder, or one run folder."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("path", help="the OUT of usdf_runs.sh, or one run folder (visit..._det...)")
    ap.add_argument("--all", action="store_true", help="a line for every tile")
    args = ap.parse_args(argv)
    if glob.glob(os.path.join(args.path, "tile_*.fits")):
        runs = [args.path]
    else:
        runs = sorted(d for d in glob.glob(os.path.join(args.path, "visit*_det*")) if os.path.isdir(d))
    if not runs:
        sys.exit(f"no tile files or visit*_det* folders in {args.path}")
    for d in runs:
        checkRun(d, args.all)
    return 0


if __name__ == "__main__":
    sys.exit(main())

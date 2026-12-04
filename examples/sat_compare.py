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

"""Compare the saturated stars of the same tile fitted with different settings against Gaia.

    python examples/sat_compare.py TEST            # TEST from sat_tile_tests.sh: one folder per variant
    python examples/sat_compare.py DIR1 DIR2 ...   # or any folders holding tile_*.fits

For each variant: Delta = psfMag - (Gaia G + colour term) of the tile's interior Gaia matches,
with the median of the unsaturated stars of 16.5 < psfMag < 19 (S/N > 50) removed, so 0 = the
same calibration as the faint stars.  Printed per G bin for the stars with a saturated core
(bcNSatCore > 0), plus the bright unsaturated ones and the scatter of the faint ones (so a setting
that fixes the bright end without spoiling the rest stands out); the binned medians of all variants
are drawn in TEST/sat_compare.png.  The colour term r - G = f(BP - RP) defaults to the one fitted
on visit 2025071900175 det 116 (run_analysis / delta_mag_check Gaia cell); --colour gives another
(highest power first).
"""

import argparse
import glob
import os
import sys

import numpy as np

COLOUR = (0.0039, 0.1928, -0.3647, -0.0443)
G_BINS = ((10, 12.5), (12.5, 13.5), (13.5, 14.5), (14.5, 15.5), (15.5, 16.5))


def loadVariant(d):
    """The interior Gaia matches of every tile file in ``d`` (one table)."""
    from astropy.io import fits
    from astropy.table import Table, vstack
    parts, modes = [], []
    for f in sorted(glob.glob(os.path.join(d, "tile_*.fits"))):
        with fits.open(f) as hl:
            t = Table.read(hl["CATALOG"])
            modes.append(str(hl[0].header.get("PSFMODE", "")))
        if "inInterior" in t.colnames:
            t = t[np.asarray(t["inInterior"], bool)]
        parts.append(t)
    return (vstack(parts, metadata_conflicts="silent") if parts else None), modes


def deltas(t, colour):
    """Delta against Gaia, the saturated-core flag and G of the Gaia matches with a colour."""
    col = (lambda n, default=np.nan: np.asarray(t[n], float) if n in t.colnames
           else np.full(len(t), default))
    ok = (np.asarray(t["gaiaMatch"], bool) if "gaiaMatch" in t.colnames else np.ones(len(t), bool))
    G, bprp, mag, snr = col("gaiaG"), col("gaiaBpRp"), col("psfMag"), col("psfSnr", np.inf)
    ok &= np.isfinite(G) & np.isfinite(bprp) & np.isfinite(mag) & (bprp > 0) & (bprp < 3)
    if "extended" in t.colnames:
        ok &= ~np.asarray(t["extended"], bool)
    sat = col("bcNSatCore", 0) > 0
    d = mag - G - np.polyval(colour, bprp)
    ref = ok & ~sat & (mag > 16.5) & (mag < 19) & (snr > 50)
    zero = np.median(d[ref]) if ref.sum() >= 5 else np.nan
    return d - zero, sat, G, mag, ok, ref, zero


def robust(v):
    v = v[np.isfinite(v)]
    return (np.median(v), 1.4826 * np.median(np.abs(v - np.median(v)))) if v.size else (np.nan, np.nan)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paths", nargs="+", help="TEST folder of sat_tile_tests.sh, or variant folders")
    ap.add_argument("--colour", type=float, nargs="+", default=COLOUR,
                    help="colour term r - G polynomial in BP - RP, highest power first")
    args = ap.parse_args(argv)
    dirs = []
    for p in args.paths:
        if glob.glob(os.path.join(p, "tile_*.fits")):
            dirs.append(p)
        else:
            dirs += sorted(d for d in glob.glob(os.path.join(p, "*"))
                           if glob.glob(os.path.join(d, "tile_*.fits")))
    if not dirs:
        sys.exit(f"no tile_*.fits under {args.paths}")
    order = ["base", "nearsat07", "nearsat05", "grow4", "extfar", "extnear", "wingsfar", "nowings"]
    dirs.sort(key=lambda d: (order.index(os.path.basename(d)) if os.path.basename(d) in order else 99, d))

    head = "".join(f"  G {lo:g}-{hi:g}".ljust(16) for lo, hi in G_BINS)
    print("median Delta of the SATURATED stars (n) per Gaia G bin; then the bright unsaturated stars "
          "(G < 17.5), the faint scatter and the zero point removed")
    print(f"{'variant':<12}{head}  unsat G<17.5   faint sigma   zero    sources  PSF")
    curves = {}
    for d in dirs:
        t, modes = loadVariant(d)
        name = os.path.basename(os.path.normpath(d))
        if t is None or "gaiaG" not in t.colnames:
            print(f"{name:<12}no catalogue with Gaia columns")
            continue
        dd, sat, G, mag, ok, ref, zero = deltas(t, args.colour)
        cells = []
        for lo, hi in G_BINS:
            s = ok & sat & (G >= lo) & (G < hi)
            cells.append(f"  {np.median(dd[s]):+.3f} ({s.sum()})" if s.any() else "  -")
        bu = robust(dd[ok & ~sat & (G < 17.5)])
        fs = robust(dd[ref])
        print(f"{name:<12}" + "".join(c.ljust(16) for c in cells)
              + f"  {bu[0]:+.3f}".ljust(15) + f"  {fs[1]:.3f}".ljust(14) + f"  {zero:+.3f}  {len(t):7d}  "
              + ",".join(sorted(set(m for m in modes if m))))
        s = ok & np.isfinite(dd)
        edges = np.arange(10, 19.01, 0.5)
        c, m = [], []
        for lo in edges[:-1]:
            b = s & (G >= lo) & (G < lo + 0.5)
            if b.sum() >= 3:
                c.append(lo + 0.25)
                m.append(np.median(dd[b]))
        curves[name] = (np.array(c), np.array(m), G[s & sat], dd[s & sat])
    if curves:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(11, 5), constrained_layout=True)
        for name, (c, m, gs, ds) in curves.items():
            line, = ax.plot(c, m, lw=1.8, marker="o", ms=3, label=name)
            ax.scatter(gs, ds, s=6, color=line.get_color(), alpha=0.35, lw=0)
        ax.axhline(0, color="0.5", lw=0.8)
        ax.set_ylim(-0.8, 1.0)
        ax.set_xlabel("Gaia $G$")
        ax.set_ylabel("Δ = psfMag − ($G$ + colour term), faint stars at 0")
        ax.set_title("same tile, different saturated-star settings (points: saturated cores)")
        ax.grid(alpha=0.3)
        ax.legend()
        out = os.path.join(os.path.commonpath([os.path.abspath(d) for d in dirs]), "sat_compare.png")
        fig.savefig(out, dpi=130)
        print(f"plot: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

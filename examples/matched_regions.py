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

"""Find a pixel region on each band's detector that covers the same patch of sky.

The six-band runs use a different detector in each band, so the same pixel region is a different
patch of sky in each.  This reads the stitched catalogues of the full runs (``runs.txt`` of
``submit_ugrizy_runs.sh``), finds the point deepest inside the sky area that every band covers, and
writes, per band, the ``--region`` (XMIN XMAX YMIN YMAX, inclusive) of a SIZE x SIZE px box centred
on it::

    python matched_regions.py FULL_ROOT OUTFILE [--size 1600] [--bands u g r i z y]

``submit_bctests.sh`` reads OUTFILE when ``REGIONS_FILE`` is set, so test runs of every band cover the
same stars and give colour-magnitude diagrams.
"""
import argparse
import os
import sys

import numpy as np
from astropy.table import Table
from scipy.ndimage import distance_transform_edt
from scipy.spatial import cKDTree

PIXEL_ARCSEC = 0.2


def readRuns(root):
    out = {}
    with open(os.path.join(root, "runs.txt")) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                b, _, _, path = line.split()[:4]
                out[b] = path
    return out


def tangent(ra, dec, ra0, dec0):
    """Gnomonic projection [arcsec] about (ra0, dec0) [deg]."""
    r, d, r0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    cosc = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r - r0)
    xi = np.cos(d) * np.sin(r - r0) / cosc
    eta = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r - r0)) / cosc
    return np.degrees(xi) * 3600, np.degrees(eta) * 3600


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fullRoot")
    ap.add_argument("outFile")
    ap.add_argument("--size", type=int, default=1600, help="box side [px]")
    ap.add_argument("--bands", nargs="+", default=["u", "g", "r", "i", "z", "y"])
    ap.add_argument("--grid", type=float, default=10.0, help="sky grid step [arcsec]")
    args = ap.parse_args(argv)

    dirs = readRuns(args.fullRoot)
    cats = {}
    for b in args.bands:
        if b not in dirs:
            print(f"{b}: not in runs.txt -- skipped")
            continue
        t = Table.read(os.path.join(dirs[b], "detector_catalog.fits"))
        ok = np.isfinite(t["ra"]) & np.isfinite(t["dec"]) & np.isfinite(t["x"]) & np.isfinite(t["y"])
        cats[b] = (np.asarray(t["ra"], float)[ok], np.asarray(t["dec"], float)[ok],
                   np.asarray(t["x"], float)[ok], np.asarray(t["y"], float)[ok])
        print(f"{b}: {ok.sum()} sources, x {cats[b][2].min():.0f}-{cats[b][2].max():.0f}, "
              f"y {cats[b][3].min():.0f}-{cats[b][3].max():.0f}")
    if len(cats) < 2:
        sys.exit("need at least two bands")
    ra0 = np.median(np.concatenate([c[0] for c in cats.values()]))
    dec0 = np.median(np.concatenate([c[1] for c in cats.values()]))
    proj = {b: tangent(c[0], c[1], ra0, dec0) for b, c in cats.items()}

    # sky grid; a grid point is covered by a band if one of its sources lies within 1.5 grid steps
    allXi = np.concatenate([p[0] for p in proj.values()])
    allEta = np.concatenate([p[1] for p in proj.values()])
    gx = np.arange(allXi.min(), allXi.max() + args.grid, args.grid)
    gy = np.arange(allEta.min(), allEta.max() + args.grid, args.grid)
    GX, GY = np.meshgrid(gx, gy)
    pts = np.column_stack([GX.ravel(), GY.ravel()])
    common = np.ones(len(pts), bool)
    for b, (xi, eta) in proj.items():
        dist, _ = cKDTree(np.column_stack([xi, eta])).query(pts)
        common &= dist < 1.5 * args.grid
    common = common.reshape(GX.shape)
    if not common.any():
        sys.exit("the bands' detectors have no sky in common")
    depth = distance_transform_edt(common) * args.grid        # arcsec to the nearest uncovered point
    k = np.unravel_index(np.argmax(depth), depth.shape)
    cxi, ceta, dmax = GX[k], GY[k], depth[k]
    half = args.size / 2 * PIXEL_ARCSEC
    print(f"\nsky covered by all {len(cats)} bands: {common.sum() * args.grid ** 2 / 3600:.1f} arcmin^2; "
          f"its deepest point is {dmax:.0f}\" from the edge (a {args.size} px box needs {half * np.sqrt(2):.0f}\" "
          f"to fit whole in every band at any rotation, {half:.0f}\" at least)")
    if dmax < half:
        print(f"WARNING: the box is larger than the common area; use --size {int(2 * dmax / PIXEL_ARCSEC)} "
              "or smaller for all of it to be shared")

    lines = [f"# band x0 x1 y0 y1: {args.size} px boxes on the same sky, centre "
             f"(xi, eta) = ({cxi:.1f}, {ceta:.1f}) arcsec about (ra, dec) = ({ra0:.6f}, {dec0:.6f})"]
    for b, (xi, eta) in proj.items():
        ra, dec, x, y = cats[b]
        near = np.hypot(xi - cxi, eta - ceta) < 60
        if near.sum() < 10:
            near = np.argsort(np.hypot(xi - cxi, eta - ceta))[:200]
        A = np.column_stack([np.ones(np.size(xi[near])), xi[near] - cxi, eta[near] - ceta])
        px = np.linalg.lstsq(A, x[near], rcond=None)[0][0]
        py = np.linalg.lstsq(A, y[near], rcond=None)[0][0]
        x0 = int(round(px - args.size / 2))
        y0 = int(round(py - args.size / 2))
        # keep the box on the detector (then it is not exactly centred)
        x0 = int(np.clip(x0, np.ceil(x.min()), np.floor(x.max()) - args.size + 1))
        y0 = int(np.clip(y0, np.ceil(y.min()), np.floor(y.max()) - args.size + 1))
        lines.append(f"{b} {x0} {x0 + args.size - 1} {y0} {y0 + args.size - 1}")
        print(f"{b}: centre at pixel ({px:.0f}, {py:.0f}) -> --region {x0} {x0 + args.size - 1} "
              f"{y0} {y0 + args.size - 1}")
    os.makedirs(os.path.dirname(os.path.abspath(args.outFile)), exist_ok=True)
    with open(args.outFile, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"wrote {args.outFile}")


if __name__ == "__main__":
    main()

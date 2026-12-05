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


"""Gaia-calibrated correction of the magnitudes of saturated stars.

A star whose core is saturated (``bcNSatCore > 0``) is fitted from the pixels outside its masked
core, so its flux depends on the PSF model's profile at the radii where its usable pixels start.
On LSSTCam (visit 2025071900175, det 116, r) that profile is wrong beyond ~5 px: stars whose usable
pixels start at 6-12 px came out 0.2-0.8 mag too faint, those starting beyond the 25 px kernel's
edge (12 px) too bright -- the same curve against that radius whatever the star's brightness, for
every tested setting (satGrowPx, nearSatFrac, a 41 px PIFF model).

Here that curve is measured on each detector against Gaia and taken out:

1. `excludedRadius`: per saturated star, the median over directions of the distance from its
   centre to the first usable pixel of the fit's bad-pixel mask (a bleed trail or a neighbour's
   core covers few directions, so it does not count);
2. `gaiaColourResiduals`: ``psfMag - G - f(BP - RP)`` with the colour term ``f`` fitted to the
   unsaturated stars, so the faint stars sit at 0;
3. `correctionCurve`: the binned median of that against the radius, over the radii where it is
   well measured (enough stars per bin, no jump between bins);
4. `applySaturationCorrection`: ``psfMagCorr = psfMag - curve(satRadius)`` for every saturated star
   inside that range (Gaia match or not).  ``psfMag`` itself is not changed.

`detector.stitchTiles` runs it on the stitched catalogue and its bad-pixel mosaic.
"""

__all__ = ["SAT_CORRECTION_FILE", "excludedRadius", "gaiaColourResiduals", "correctionCurve",
           "applySaturationCorrection"]

import numpy as np

SAT_CORRECTION_FILE = "saturation_correction.csv"


def excludedRadius(bad, x, y, x0=0, y0=0, nAngles=32, rMax=30.0, step=0.5):
    """Distance from each position to the first usable pixel, as the median over directions.

    Parameters
    ----------
    bad : `numpy.ndarray`
        2-d mask, non-zero = pixel excluded from the fit.
    x, y : array-like
        Positions [px, in the coordinates of ``bad`` shifted by ``x0``, ``y0``].
    x0, y0 : `int`, optional
        Coordinates of ``bad[0, 0]``.
    nAngles : `int`, optional
        Directions sampled.
    rMax : `float`, optional
        Largest radius searched [px]; a direction masked all the way counts as ``rMax``.
    step : `float`, optional
        Radial step [px].

    Returns
    -------
    radius : `numpy.ndarray`
        Per position: the median over directions of the first radius whose pixel is usable
        (0 = the centre pixel itself is usable).  Directions leaving the mask's area are ignored;
        NaN if every direction does.
    """
    bad = np.asarray(bad) != 0
    ny, nx = bad.shape
    x = np.atleast_1d(np.asarray(x, float)) - x0
    y = np.atleast_1d(np.asarray(y, float)) - y0
    th = np.arange(nAngles) * (2 * np.pi / nAngles)
    r = np.arange(0.0, rMax + step / 2, step)
    out = np.full(len(x), np.nan)
    for i in range(len(x)):
        px = np.rint(x[i] + np.outer(np.cos(th), r)).astype(int)
        py = np.rint(y[i] + np.outer(np.sin(th), r)).astype(int)
        inside = (px >= 0) & (px < nx) & (py >= 0) & (py < ny)
        good = inside & ~bad[np.clip(py, 0, ny - 1), np.clip(px, 0, nx - 1)]
        # a direction counts if it finds a usable pixel, or stays masked inside the area to rMax
        found = good.any(axis=1)
        first = np.where(found, r[np.argmax(good, axis=1)], np.nan)
        allMasked = ~found & inside.all(axis=1)
        first[allMasked] = rMax
        # a direction that leaves the area before finding a usable pixel says nothing
        leaves = ~found & ~inside.all(axis=1)
        first[leaves] = np.nan
        if np.isfinite(first).any():
            out[i] = np.nanmedian(first)
    return out


def _col(t, name, default=np.nan, dtype=float):
    return (np.asarray(t[name], dtype) if name in t.colnames
            else np.full(len(t), default, dtype))


def gaiaColourResiduals(cat, fitMag=(16.5, 19.0), minSnr=50.0, order=3, bprpRange=(0.0, 3.0),
                        clip=3.0, magColumn="psfMag"):
    """``mag - G - f(BP - RP)``, with the colour term fitted to the unsaturated stars.

    Parameters
    ----------
    cat : `astropy.table.Table`
        Catalogue with ``gaiaMatch``, ``gaiaG``, ``gaiaBpRp``, ``psfSnr``, ``bcNSatCore`` and
        ``magColumn`` (``extended`` if present).
    fitMag : `tuple` [`float`, `float`], optional
        Magnitude range (of ``magColumn``) of the stars the colour term is fitted to.
    minSnr : `float`, optional
        Their smallest ``psfSnr``.
    order : `int`, optional
        Polynomial order of the colour term.
    bprpRange : `tuple` [`float`, `float`], optional
        Colours used (others get NaN).
    clip : `float`, optional
        Sigma clipping of the fit (three rounds, robust sigma).
    magColumn : `str`, optional
        The magnitude compared.

    Returns
    -------
    delta : `numpy.ndarray`
        Per row (NaN without a Gaia match, colour or magnitude).
    coef : `numpy.ndarray` or `None`
        The colour term (``numpy.polyval`` order); None if fewer than 20 stars were usable.
    """
    match = _col(cat, "gaiaMatch", False, bool)
    G, bprp, mag = _col(cat, "gaiaG"), _col(cat, "gaiaBpRp"), _col(cat, magColumn)
    ok = (match & np.isfinite(G) & np.isfinite(bprp) & np.isfinite(mag)
          & (bprp > bprpRange[0]) & (bprp < bprpRange[1]))
    if "extended" in cat.colnames:
        ok &= ~np.asarray(cat["extended"], bool)
    sat = _col(cat, "bcNSatCore", 0, int) > 0
    fit = ok & ~sat & (mag > fitMag[0]) & (mag < fitMag[1]) & (_col(cat, "psfSnr", np.inf) >= minSnr)
    delta = np.full(len(cat), np.nan)
    if fit.sum() < 20:
        return delta, None
    xs, ys = bprp[fit], (mag - G)[fit]
    keep = np.ones(len(xs), bool)
    coef = np.polyfit(xs, ys, order)
    for _ in range(3):
        res = ys - np.polyval(coef, xs)
        med = np.median(res[keep])
        sig = 1.4826 * np.median(np.abs(res[keep] - med))
        keep = np.abs(res - med) <= clip * max(sig, 1e-6)
        if keep.sum() < 20:
            break
        coef = np.polyfit(xs[keep], ys[keep], order)
    delta[ok] = (mag - G - np.polyval(coef, bprp))[ok]
    return delta, coef


def correctionCurve(radius, delta, binPx=0.5, minPerBin=10, maxStep=0.3, maxRadius=None, maxGap=1,
                    minRadius=1.0):
    """Binned median of ``delta`` against ``radius``, over the radii where it is well measured.

    Starting at the smallest radius, bins are kept while each has at least ``minPerBin`` stars,
    differs from the previous kept bin by at most ``maxStep`` and lies within ``maxRadius``.  Up to
    ``maxGap`` thin bins in a row are skipped (the curve is interpolated across them); a longer gap,
    a larger step or ``maxRadius`` ends the curve (on det 116 the 1 mag jump at the 25 px kernel's edge,
    12-13 px, where a small error in the radius gives a large error in the correction).  Stars with
    a radius below ``minRadius`` (centre not masked: nothing excluded) are left out, so they cannot
    start a curve that the gap after them then ends (35 such stars on det 116 r).

    Parameters
    ----------
    radius, delta : array-like
        Per star (non-finite values are ignored).
    binPx : `float`, optional
        Bin width [px].
    minPerBin : `int`, optional
        Stars a bin needs.
    maxStep : `float`, optional
        Largest change between neighbouring bins [mag].
    maxRadius : `float`, optional
        Largest bin centre [px] (None = no limit).
    maxGap : `int`, optional
        Thin bins in a row that are skipped rather than ending the curve.
    minRadius : `float`, optional
        Smallest radius used [px].

    Returns
    -------
    centres, medians : `numpy.ndarray`
        The curve (empty if no bin qualifies).
    counts : `numpy.ndarray`
        Stars per bin.
    """
    r = np.asarray(radius, float)
    d = np.asarray(delta, float)
    good = np.isfinite(r) & np.isfinite(d) & (r >= minRadius)
    r, d = r[good], d[good]
    empty = (np.array([]), np.array([]), np.array([], int))
    if not len(r):
        return empty
    lo = np.floor(r.min() / binPx) * binPx
    c, m, n = [], [], []
    gap = 0
    for b in np.arange(lo, r.max() + binPx, binPx):
        s = (r >= b) & (r < b + binPx)
        centre = b + binPx / 2
        if s.sum() < minPerBin:
            if c:               # before the first bin, keep looking; after it, allow maxGap
                gap += 1
                if gap > maxGap:
                    break
            continue
        gap = 0
        med = float(np.median(d[s]))
        if (maxRadius is not None and centre > maxRadius) or (m and abs(med - m[-1]) > maxStep):
            break
        c.append(centre)
        m.append(med)
        n.append(int(s.sum()))
    return (np.array(c), np.array(m), np.array(n, int)) if c else empty


def applySaturationCorrection(cat, bad, x0=0, y0=0, minStars=50, binPx=0.5, minPerBin=10,
                              maxStep=0.3, maxRadius=None, maxGap=1, minRadius=1.0, verbose=True):
    """Add ``satRadius``, ``satCorr``, ``satCorrApplied`` and ``psfMagCorr`` to a catalogue.

    Parameters
    ----------
    cat : `astropy.table.Table`
        Detector catalogue (``x``, ``y``, ``psfMag``, ``bcNSatCore``; the Gaia columns for the
        calibration).  Changed in place.
    bad : `numpy.ndarray`
        Bad-pixel mask of the fit (non-zero = excluded), e.g. the mosaic's BAD image.
    x0, y0 : `int`, optional
        Coordinates of ``bad[0, 0]``.
    minStars : `int`, optional
        Saturated Gaia stars needed to measure the curve; with fewer, nothing is corrected.
    binPx, minPerBin, maxStep, maxRadius, maxGap, minRadius : optional
        See `correctionCurve`.
    verbose : `bool`, optional
        Print a summary.

    Returns
    -------
    info : `dict`
        ``applied`` (bool), ``reason`` (why not, else ""), ``nCalib`` (saturated Gaia stars
        used), ``nApplied``, ``centres``, ``medians``, ``counts`` (the curve), ``coef`` (colour
        term), ``before`` / ``after`` (median Gaia residual of the calibration stars inside the
        curve's range, uncorrected / corrected).  ``cat.meta`` gets ``SATCORR`` (``"applied"`` or
        ``"not applied: <reason>"``), ``SATNCAL``, ``SATNAPP`` and, when applied, ``SATRMIN`` /
        ``SATRMAX`` (radius range corrected, px).
    """
    n = len(cat)
    mag = _col(cat, "psfMag")
    sat = _col(cat, "bcNSatCore", 0, int) > 0
    radius = np.full(n, np.nan)
    if sat.any() and "x" in cat.colnames:
        radius[sat] = excludedRadius(bad, _col(cat, "x")[sat], _col(cat, "y")[sat], x0, y0)
    corr = np.zeros(n)
    applied = np.zeros(n, bool)
    info = dict(applied=False, reason="", nCalib=0, nApplied=0, centres=np.array([]),
                medians=np.array([]), counts=np.array([], int), coef=None, before=np.nan,
                after=np.nan)
    if not sat.any():
        info["reason"] = "no saturated stars"
    elif "gaiaG" not in cat.colnames or "gaiaMatch" not in cat.colnames:
        info["reason"] = "no Gaia columns"
    else:
        delta, coef = gaiaColourResiduals(cat)
        info["coef"] = coef
        calib = sat & np.isfinite(delta) & np.isfinite(radius)
        info["nCalib"] = int(calib.sum())
        if coef is None:
            info["reason"] = "too few unsaturated Gaia stars for the colour term"
        elif calib.sum() < minStars:
            info["reason"] = f"{int(calib.sum())} saturated Gaia stars (< {minStars})"
        else:
            c, m, k = correctionCurve(radius[calib], delta[calib], binPx, minPerBin, maxStep,
                                      maxRadius, maxGap, minRadius)
            info.update(centres=c, medians=m, counts=k)
            if len(c) < 2:
                info["reason"] = "the curve has fewer than 2 bins"
            else:
                rLo, rHi = c[0] - binPx / 2, c[-1] + binPx / 2
                use = sat & np.isfinite(radius) & (radius >= rLo) & (radius < rHi) & np.isfinite(mag)
                corr[use] = np.interp(radius[use], c, m)
                applied[use] = True
                info.update(applied=True, nApplied=int(use.sum()))
                inCal = calib & use
                if inCal.any():
                    info["before"] = float(np.median(delta[inCal]))
                    info["after"] = float(np.median(delta[inCal] - corr[inCal]))
                cat.meta["SATRMIN"], cat.meta["SATRMAX"] = float(rLo), float(rHi)
    cat["satRadius"] = radius
    cat["satCorr"] = corr
    cat["satCorrApplied"] = applied
    cat["psfMagCorr"] = mag - corr
    cat.meta["SATCORR"] = "applied" if info["applied"] else f"not applied: {info['reason']}"[:68]
    cat.meta["SATNCAL"] = info["nCalib"]
    cat.meta["SATNAPP"] = info["nApplied"]
    if verbose:
        if info["applied"]:
            print(f"saturated-star correction: curve from {info['nCalib']} saturated Gaia stars over "
                  f"{cat.meta['SATRMIN']:.1f}-{cat.meta['SATRMAX']:.1f} px "
                  f"({', '.join(f'{a:.2f}:{b:+.3f}' for a, b in zip(c, m))}); "
                  f"{info['nApplied']} of {int(sat.sum())} saturated stars corrected; their Gaia "
                  f"residual {info['before']:+.3f} -> {info['after']:+.3f} mag")
        else:
            print(f"saturated-star correction not applied: {info['reason']}")
    return info

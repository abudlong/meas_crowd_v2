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
3. `correctionCurve`: the median of that against the radius in adaptive bins (each wide enough
   for its median to be known to 0.05 mag, from the stars' own scatter), over the radii where it
   is well measured (no gap, no jump larger than the bins' uncertainties and the curve's trend);
4. `applySaturationCorrection`: ``psfMagCorr = psfMag - curve(satRadius)`` for every saturated star
   inside that range (Gaia match or not).  ``psfMag`` itself is not changed.

`detector.stitchTiles` runs it on the stitched catalogue and its bad-pixel mosaic.
"""

__all__ = ["SAT_CORRECTION_FILE", "excludedRadius", "gaiaColourResiduals", "correctionCurve", "writeCorrectionFile",
           "correctionScatter", "applySaturationCorrection"]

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


def _saturationLevel(mag, sat, binMag=0.25, minPerBin=5):
    """Faintest magnitude bin in which at least half the stars are saturated (None if none).

    Unlike a percentile of the saturated stars' magnitudes, this is not pulled faint by the few
    stars with one saturated pixel, nor by the saturated stars' own photometry errors.
    """
    if not sat.any():
        return None
    lo = np.floor(mag.min() / binMag) * binMag
    edges = np.arange(lo, mag.max() + binMag, binMag)
    level = None
    for a in edges:
        k = (mag >= a) & (mag < a + binMag)
        if k.sum() >= minPerBin and sat[k].mean() >= 0.5:
            level = float(a + binMag)
    return level


def gaiaColourResiduals(cat, fitMag=None, minSnr=50.0, order=3, bprpRange=(0.0, 3.0),
                        clip=3.0, magColumn="psfMag", satMargin=1.0, fitWidth=2.5, minFitStars=100,
                        returnRange=False):
    """``mag - G - f(BP - RP)``, with the colour term fitted to the unsaturated stars.

    The colour term's shape is a clipped least-squares polynomial; its zero is then set to the median
    residual of the fit stars, so the unsaturated stars' median sits at 0 even when blends give them a
    one-sided tail (the saturated stars' curve is a median too).

    Parameters
    ----------
    cat : `astropy.table.Table`
        Catalogue with ``gaiaMatch``, ``gaiaG``, ``gaiaBpRp``, ``psfSnr``, ``bcNSatCore`` and
        ``magColumn`` (``extended`` if present).
    fitMag : `tuple` [`float`, `float`], optional
        Magnitude range (of ``magColumn``) of the stars the colour term is fitted to.  None: from
        this catalogue's own saturation level (the faintest ``psfMag`` at which at least half the
        stars are saturated, see `_saturationLevel`), ``satMargin`` fainter, and ``fitWidth``
        wide, or longer until it holds ``minFitStars`` usable stars (or all there are), and
        starting brighter if fewer than that are fainter than the start.  The fixed (16.5, 19)
        used before on det 116 r is close to that.  Faint stars are avoided: their Gaia colours
        are noisy and a colour term fitted on them is wrong for the bright saturated stars.
        Without saturated stars, the brightest unsaturated stars set the start.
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
    satMargin, fitWidth : `float`, optional
        See ``fitMag`` [mag].
    minFitStars : `int`, optional
        See ``fitMag``.
    returnRange : `bool`, optional
        Also return the magnitude range used.

    Returns
    -------
    delta : `numpy.ndarray`
        Per row (NaN without a Gaia match, colour or magnitude).
    coef : `numpy.ndarray` or `None`
        The colour term (``numpy.polyval`` order); None if fewer than 20 stars were usable.
    fitMag : `tuple` [`float`, `float`]
        The magnitude range used (only with ``returnRange``).
    """
    match = _col(cat, "gaiaMatch", False, bool)
    G, bprp, mag = _col(cat, "gaiaG"), _col(cat, "gaiaBpRp"), _col(cat, magColumn)
    ok = (match & np.isfinite(G) & np.isfinite(bprp) & np.isfinite(mag)
          & (bprp > bprpRange[0]) & (bprp < bprpRange[1]))
    if "extended" in cat.colnames:
        ok &= ~np.asarray(cat["extended"], bool)
    sat = _col(cat, "bcNSatCore", 0, int) > 0
    if fitMag is None:
        refMag = _col(cat, "psfMag")
        fin = np.isfinite(refMag)
        level = _saturationLevel(refMag[fin], sat[fin])
        if level is None:
            unsat = refMag[~sat & fin]
            level = float(np.percentile(unsat, 1)) if len(unsat) else -np.inf
        start = level + satMargin
        allUsable = np.sort(refMag[ok & ~sat & np.isfinite(refMag) & (_col(cat, "psfSnr", np.inf) >= minSnr)])
        if len(allUsable) >= minFitStars and (allUsable > start).sum() < minFitStars:
            start = float(allUsable[-minFitStars]) - 1e-6     # brighter, to leave enough stars
        usable = allUsable[allUsable > start]
        end = start + fitWidth
        if (usable < end).sum() < minFitStars and len(usable):
            end = float(usable[min(minFitStars, len(usable)) - 1]) + 1e-6   # longer, to hold enough
        fitMag = (start, end)
    fitMag = (float(fitMag[0]), float(fitMag[1]))
    fit = ok & ~sat & (mag > fitMag[0]) & (mag < fitMag[1]) & (_col(cat, "psfSnr", np.inf) >= minSnr)
    delta = np.full(len(cat), np.nan)
    if fit.sum() < 20:
        return (delta, None, fitMag) if returnRange else (delta, None)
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
    # put the zero on the median, not the (clipped) least-squares mean: in a crowded field blends
    # give a one-sided tail of too-bright stars that pulls the mean; the saturated stars' curve is a
    # median, so both sides of the saturation limit must be on the same (median) scale
    coef = np.array(coef, float)
    coef[-1] += float(np.median(ys - np.polyval(coef, xs)))
    delta[ok] = (mag - G - np.polyval(coef, bprp))[ok]
    return (delta, coef, fitMag) if returnRange else (delta, coef)


def _medianErr(d):
    """Median of ``d`` and its standard error (1.2533 x robust sigma / sqrt(n))."""
    med = float(np.median(d))
    sig = 1.4826 * float(np.median(np.abs(d - med)))
    return med, 1.2533 * sig / np.sqrt(len(d))


def correctionCurve(radius, delta, cellPx=0.5, targetErr=None, targetFrac=0.2, minTargetErr=0.02,
                    minPerBin=8, maxBinPx=None, widthFactor=3.0, nSigma=4.0, stepFactor=2.5,
                    maxRadius=None, minRadius=1.0):
    """Median of ``delta`` against ``radius`` in adaptive bins, over the radii where it is well measured.

    Every threshold comes from the data:

    - **Bin width.**  Bins are made of cells of ``cellPx`` (the resolution of `excludedRadius`).
      Starting at the smallest radius, each bin takes cells until the standard error of its median
      (from the stars' own robust scatter) is below ``targetErr``, with at least ``minPerBin``
      stars.  A detector with many saturated stars gets narrow bins, one with few gets wide ones.
    - **Precision.**  ``targetErr`` (None) is ``targetFrac`` of the effect being corrected: the
      median absolute ``delta`` of these stars (at least ``minTargetErr``).  A detector where the
      saturated stars are 0.4 mag off is binned to 0.08 mag, one where they are 0.1 mag off to
      0.02 mag.
    - **Noisy stretches.**  A bin that reaches ``maxBinPx`` (or a cell that disagrees with it, below)
      without the precision is kept as it is, with its larger error, if it has ``minPerBin`` stars.
    - **Gaps.**  A bin that cannot get ``minPerBin`` stars within ``maxBinPx`` is a gap: before the first two
      bins its cells are skipped (and a lone bin before it is dropped as a stray clump), after them
      the curve ends (too few stars to follow it).  ``maxBinPx``
      (None) is ``widthFactor`` times the width an average bin needs at this detector's density of
      stars (stars per px over the radii covered, and the number of stars that the scatter of all of
      them and ``targetErr`` call for): about 1 px on det 116 r, 3-4 px in g.
    - **No bin across a discontinuity.**  A bin stops growing before a cell whose stars' median
      differs from the bin's by more than ``nSigma`` standard errors.
    - **Jumps.**  The curve ends before the first step between neighbouring bins that is larger than
      ``nSigma`` times their combined standard error and ``stepFactor`` times every other step the
      curve takes in the same direction.  On det 116 r that is the 0.9 mag drop at the 25 px
      kernel's edge (12 px), where a small error in the radius gives a large error in the
      correction (no other step down is larger than 0.1 mag); a smooth rise, however steep, is made
      of several similar steps, so none of them stands out.  A jump right after the first bin means
      that bin is the odd one out: it is dropped instead.

    Stars with a radius below ``minRadius`` (centre not masked: nothing excluded) are left out.

    Parameters
    ----------
    radius, delta : array-like
        Per star (non-finite values are ignored).
    cellPx : `float`, optional
        Width of the cells bins are made of [px].
    targetErr : `float`, optional
        Standard error of a bin's median to reach [mag]; None: from the data (see above).
    targetFrac, minTargetErr : `float`, optional
        See ``targetErr``.
    minPerBin : `int`, optional
        Fewest stars in a bin (the scatter of fewer is not trusted).
    maxBinPx : `float`, optional
        Widest bin [px]; one that would need more is a gap.  None: from the data (see above).
    widthFactor : `float`, optional
        See ``maxBinPx``.
    nSigma : `float`, optional
        A jump is larger than this many combined standard errors ...
    stepFactor : `float`, optional
        ... and than this many times any other step in the same direction.
    maxRadius : `float`, optional
        Largest bin centre [px] (None = no limit).
    minRadius : `float`, optional
        Smallest radius used [px].

    Returns
    -------
    centres, medians : `numpy.ndarray`
        The curve: median radius and median ``delta`` of each bin (empty if no bin qualifies).
    counts : `numpy.ndarray`
        Stars per bin.
    errors : `numpy.ndarray`
        Standard error of each median [mag].
    edges : `numpy.ndarray`
        (n, 2) radius range of each bin [px].
    """
    r = np.asarray(radius, float)
    d = np.asarray(delta, float)
    good = np.isfinite(r) & np.isfinite(d) & (r >= minRadius)
    r, d = r[good], d[good]
    out = dict(c=[], m=[], n=[], e=[], lo=[], hi=[])
    if len(r):
        if targetErr is None:
            targetErr = max(targetFrac * float(np.median(np.abs(d))), minTargetErr)
        cell0 = np.floor(r.min() / cellPx) * cellPx
        nCells = int(np.floor((r.max() - cell0) / cellPx)) + 1
        idx = np.clip(((r - cell0) / cellPx).astype(int), 0, nCells - 1)
        if maxBinPx is None:
            _, errAll = _medianErr(d)
            nNeeded = max(minPerBin, (errAll * np.sqrt(len(d)) / targetErr) ** 2)
            span = max(float(np.percentile(r, 95) - np.percentile(r, 5)), cellPx)
            maxBinPx = widthFactor * nNeeded / (len(d) / span)
        maxCells = max(1, int(np.ceil(maxBinPx / cellPx - 1e-9)))
        k = 0
        while k < nCells:
            found = viable = None
            for w in range(1, min(maxCells, nCells - k) + 1):
                s = (idx >= k) & (idx < k + w)
                if w > 1 and s.sum() >= 2:
                    prev = (idx >= k) & (idx < k + w - 1)
                    new = idx == k + w - 1
                    if prev.sum() >= 2 and new.sum() >= 1:
                        mPrev, ePrev = _medianErr(d[prev])
                        scat = ePrev * np.sqrt(prev.sum()) / 1.2533
                        mNew = float(np.median(d[new]))
                        eNew = 1.2533 * scat / np.sqrt(new.sum())
                        if abs(mNew - mPrev) > nSigma * np.hypot(ePrev, eNew) and scat > 0:
                            break       # the new cell does not belong with this bin
                if s.sum() >= minPerBin:
                    med, err = _medianErr(d[s])
                    viable = (w, s, med, err)
                    if err <= targetErr:
                        found = viable
                        break
            if found is None:
                found = viable          # widest bin with enough stars: kept, with its larger error
            if found is None:
                if len(out["c"]) >= 2:
                    break               # a gap after the curve has started ends it
                for key in out:         # before it (or after a lone first bin): start again
                    out[key].clear()
                k += 1
                continue
            w, s, med, err = found
            centre = float(np.median(r[s]))
            if maxRadius is not None and centre > maxRadius:
                break
            for key, v in (("c", centre), ("m", med), ("n", int(s.sum())), ("e", err),
                           ("lo", cell0 + k * cellPx), ("hi", cell0 + (k + w) * cellPx)):
                out[key].append(v)
            k += w
    c, m, n, e = (np.array(out[k_], t) for k_, t in (("c", float), ("m", float), ("n", int), ("e", float)))
    edges = np.array([out["lo"], out["hi"]], float).T.reshape(-1, 2)
    while len(c) >= 3:                  # cut before the first jump
        steps = np.diff(m)
        noise = nSigma * np.sqrt(e[1:] ** 2 + e[:-1] ** 2)
        isJump = np.zeros(len(steps), bool)
        for i, st in enumerate(steps):
            same = np.delete(steps, i)
            same = np.abs(same[np.sign(same) == np.sign(st)])
            # compared with the largest other step in the same direction (the whole curve's
            # typical step if there is none)
            ref = same.max() if len(same) else float(np.median(np.abs(steps)))
            isJump[i] = abs(st) > noise[i] and abs(st) > stepFactor * ref
        jump = np.flatnonzero(isJump)
        if not len(jump):
            break
        keep = jump[0] + 1
        if keep >= 2:                   # the curve ends before the jump
            c, m, n, e, edges = c[:keep], m[:keep], n[:keep], e[:keep], edges[:keep]
            break
        # a jump after the first bin: that bin is the odd one out; drop it and look again
        c, m, n, e, edges = c[keep:], m[keep:], n[keep:], e[keep:], edges[keep:]
    return c, m, n, e, edges


def correctionScatter(radius, resid, edges, floor=0.0, minPerBin=5):
    """Scatter of corrected saturated stars around Gaia, per curve bin, beyond ``floor``.

    Parameters
    ----------
    radius, resid : array-like
        Per calibration star: ``satRadius`` and its Gaia residual after the correction.
    edges : `numpy.ndarray`
        (n, 2) radius range of each curve bin (`correctionCurve`).
    floor : `float`, optional
        Scatter that unsaturated stars show against Gaia too (Gaia's own errors, the colour term);
        taken out in quadrature, so what is left is the saturated stars' own [mag].
    minPerBin : `int`, optional
        A bin with fewer stars gets the scatter of all of them.

    Returns
    -------
    scatter : `numpy.ndarray`
        Per bin [mag] (NaN without stars).
    total : `float`
        The same for all of them together.
    """
    r = np.asarray(radius, float)
    d = np.asarray(resid, float)
    ok = np.isfinite(r) & np.isfinite(d)
    r, d = r[ok], d[ok]

    def own(v):
        sig = 1.4826 * float(np.median(np.abs(v - np.median(v))))
        return float(np.sqrt(max(sig ** 2 - floor ** 2, 0.0)))

    total = own(d) if len(d) >= 2 else np.nan
    out = np.full(len(edges), total)
    for k, (lo, hi) in enumerate(np.asarray(edges, float).reshape(-1, 2)):
        s = (r >= lo) & (r < hi)
        if s.sum() >= minPerBin:
            out[k] = own(d[s])
    return out, total


def applySaturationCorrection(cat, bad, x0=0, y0=0, minStars=None, curveKw=None, colourKw=None,
                              verbose=True):
    """Add ``satRadius``, ``satCorr``, ``satCorrApplied``, ``psfMagCorr`` and ``psfMagCorrErr``.

    ``psfMagCorrErr`` is ``psfMagErr`` for every star the correction did not touch; for a corrected
    one, ``psfMagErr`` plus, in quadrature, the scatter of the calibration stars around the curve
    at its radius (`correctionScatter`, beyond what unsaturated stars show against Gaia).  The fit's
    ``psfMagErr`` counts the photons of the wings only, not how well the masked core's light is
    recovered, which dominates: on LSSTCam 0.1-0.2 mag against 3-10 mmag.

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
        Saturated Gaia stars needed before a curve is tried (None: no limit of its own; the curve
        needs two bins that meet `correctionCurve`'s precision, which sets how many stars that is).
    curveKw : `dict`, optional
        Keyword arguments of `correctionCurve`.
    colourKw : `dict`, optional
        Keyword arguments of `gaiaColourResiduals`.
    verbose : `bool`, optional
        Print a summary.

    Returns
    -------
    info : `dict`
        ``applied`` (bool), ``reason`` (why not, else ""), ``nCalib`` (saturated Gaia stars
        used), ``nApplied``, ``centres``, ``medians``, ``counts``, ``errors``, ``edges`` (the
        curve), ``coef`` and ``fitMag`` (colour term and the magnitude range it was fitted on),
        ``before`` / ``after`` (median Gaia residual of the calibration stars inside the curve's
        range, uncorrected / corrected).  ``cat.meta`` gets ``SATCORR`` (``"applied"`` or
        ``"not applied: <reason>"``), ``SATNCAL``, ``SATNAPP`` and, when applied, ``SATRMIN`` /
        ``SATRMAX`` (radius range corrected, px) and ``SATFIT0`` / ``SATFIT1`` (colour-term range).
        Also ``scatters`` (per bin) and ``scatter`` (all), the corrected stars' own scatter
        around Gaia, and ``floor`` (the unsaturated stars'); ``cat.meta`` ``SATSCAT`` and
        ``SATFLOOR``.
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
                medians=np.array([]), counts=np.array([], int), errors=np.array([]),
                edges=np.zeros((0, 2)), coef=None, fitMag=None, before=np.nan, after=np.nan,
                scatters=np.array([]), scatter=np.nan, floor=np.nan)
    corrErr = np.zeros(n)
    c = m = np.array([])
    if not sat.any():
        info["reason"] = "no saturated stars"
    elif "gaiaG" not in cat.colnames or "gaiaMatch" not in cat.colnames:
        info["reason"] = "no Gaia columns"
    else:
        delta, coef, fitMag = gaiaColourResiduals(cat, returnRange=True, **(colourKw or {}))
        info.update(coef=coef, fitMag=fitMag)
        calib = sat & np.isfinite(delta) & np.isfinite(radius)
        info["nCalib"] = int(calib.sum())
        if coef is None:
            info["reason"] = "too few unsaturated Gaia stars for the colour term"
        elif minStars is not None and calib.sum() < minStars:
            info["reason"] = f"{int(calib.sum())} saturated Gaia stars (< {minStars})"
        else:
            c, m, k, e, edges = correctionCurve(radius[calib], delta[calib], **(curveKw or {}))
            info.update(centres=c, medians=m, counts=k, errors=e, edges=edges)
            if len(c) < 2:
                info["reason"] = (f"the curve has fewer than 2 bins ({int(calib.sum())} saturated "
                                  "Gaia stars)")
            else:
                rLo, rHi = float(edges[0, 0]), float(edges[-1, 1])
                use = sat & np.isfinite(radius) & (radius >= rLo) & (radius < rHi) & np.isfinite(mag)
                corr[use] = np.interp(radius[use], c, m)
                applied[use] = True
                info.update(applied=True, nApplied=int(use.sum()))
                inCal = calib & use
                if inCal.any():
                    info["before"] = float(np.median(delta[inCal]))
                    info["after"] = float(np.median(delta[inCal] - corr[inCal]))
                # the corrected stars' own scatter around Gaia, beyond the unsaturated stars'
                ref = (~sat & np.isfinite(delta) & np.isfinite(mag) & (mag >= fitMag[0])
                       & (mag <= fitMag[1]))
                floor = (1.4826 * float(np.median(np.abs(delta[ref] - np.median(delta[ref]))))
                         if ref.sum() >= 5 else 0.0)
                scat, tot = correctionScatter(radius[inCal], delta[inCal] - corr[inCal], edges,
                                              floor=floor)
                info.update(scatters=scat, scatter=tot, floor=floor)
                okS = np.isfinite(scat)
                if okS.any():
                    corrErr[use] = np.interp(radius[use], c[okS], scat[okS])
                cat.meta["SATSCAT"], cat.meta["SATFLOOR"] = float(tot), float(floor)
                cat.meta["SATRMIN"], cat.meta["SATRMAX"] = rLo, rHi
                cat.meta["SATFIT0"], cat.meta["SATFIT1"] = float(fitMag[0]), float(fitMag[1])
    cat["satRadius"] = radius
    cat["satCorr"] = corr
    cat["satCorrApplied"] = applied
    cat["psfMagCorr"] = mag - corr
    cat["psfMagCorrErr"] = np.hypot(_col(cat, "psfMagErr"), corrErr)
    cat.meta["SATCORR"] = "applied" if info["applied"] else f"not applied: {info['reason']}"[:68]
    cat.meta["SATNCAL"] = info["nCalib"]
    cat.meta["SATNAPP"] = info["nApplied"]
    if verbose:
        if info["applied"]:
            print(f"saturated-star correction: curve from {info['nCalib']} saturated Gaia stars over "
                  f"{cat.meta['SATRMIN']:.1f}-{cat.meta['SATRMAX']:.1f} px in {len(c)} bins "
                  f"({', '.join(f'{a:.2f}:{b:+.3f}' for a, b in zip(c, m))}); "
                  f"{info['nApplied']} of {int(sat.sum())} saturated stars corrected; their Gaia "
                  f"residual {info['before']:+.3f} -> {info['after']:+.3f} mag, their own scatter "
                  f"{info['scatter']:.3f} mag (psfMagCorrErr) "
                  f"(colour term on {info['fitMag'][0]:.2f} < mag < {info['fitMag'][1]:.2f})")
        else:
            print(f"saturated-star correction not applied: {info['reason']}")
    return info


def writeCorrectionFile(path, info):
    """Write an applied correction (`applySaturationCorrection`'s ``info``) as CSV.

    Every header line starts with ``#``, so ``Table.read(path, format="ascii.csv", comment="#")``
    reads the columns ``radiusPx, deltaMag, errMag, nStars, rLo, rHi, scatterMag``.

    Parameters
    ----------
    path : `str`
        File to write (normally ``SAT_CORRECTION_FILE`` in the run directory).
    info : `dict`
        Result of `applySaturationCorrection` with ``applied`` True (``centres``, ``medians``,
        ``errors``, ``counts``, ``edges``, ``fitMag``; ``scatters`` and ``floor`` if present).
    """
    scat = info.get("scatters", [])
    with open(path, "w") as fh:
        fh.write("# saturated-star correction of this detector: "
                 "psfMagCorr = psfMag - deltaMag(satRadius), interpolated between bins; "
                 f"colour term on {info['fitMag'][0]:.2f} < psfMag < {info['fitMag'][1]:.2f}\n"
                 "# scatterMag = corrected stars' own scatter around Gaia (beyond the "
                 f"unsaturated stars' {info.get('floor', np.nan):.4f}), added to psfMagErr in psfMagCorrErr\n"
                 "radiusPx,deltaMag,errMag,nStars,rLo,rHi,scatterMag\n")
        for i, (c, m, e, k, (lo, hi)) in enumerate(zip(info["centres"], info["medians"], info["errors"],
                                                       info["counts"], info["edges"])):
            sc = scat[i] if i < len(scat) else np.nan
            fh.write(f"{c:.3f},{m:.5f},{e:.5f},{k},{lo:.2f},{hi:.2f},{sc:.5f}\n")

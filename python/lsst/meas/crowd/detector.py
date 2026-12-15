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

"""Whole-detector runs: tile, fit, stitch.

A detector is too large for one joint fit, so it is covered by a grid of tiles whose INTERIORS
partition the detector exactly; each tile is fitted on its interior grown by ``pad`` pixels (so
sources near a tile edge are fitted together with their neighbours from the next tile) and only
its interior is kept:

1. `fitTiles` fits the tiles (all of them, a region, or one share of them for a Slurm array
   task) and writes one ``tile_<name>.fits`` per tile -- data, model, variance, bad-pixel mask
   and the photometry table.  Tiles already on disk are skipped, so a job can be restarted.
   A tile whose own (PIFF) PSF came out wrong -- its bright stars' median aperture - PSF
   magnitude off by more than ``psfFallbackMaxApPsf``, or its PSF FWHM off from the visit PSF's
   by more than ``psfFallbackMaxFwhmRatio`` -- is refitted at once with the visit's PSF
   (`psfFallbackCheck`), and the better of the two fits is kept.
2. `stitchTiles` assembles the interiors into full-detector images (``detector_mosaic.fits``:
   DATA, MODEL, RESIDUAL, RESIDUAL_SIGMA, VARIANCE, BAD, TILE extensions -- opens in DS9) and
   merges the
   catalogues (``detector_catalog.fits``), keeping every source once: in the tile whose interior
   contains it.
3. `plotDetector` shows data | model | residual | residual/sigma for the whole detector or a
   zoom, with optional tile boundaries.

The image called DATA is the image the fit used (after the pipeline's background subtraction), so
RESIDUAL = DATA - MODEL and RESIDUAL_SIGMA = RESIDUAL / sqrt(VARIANCE), both NaN on bad pixels.
"""

__all__ = ["tileSpecs", "tileName", "saveTileProducts", "addTileResiduals", "fitTiles",
           "stitchTiles", "loadMosaic", "loadTile", "plotTile", "plotDetector", "kernelStats",
           "gridPsfOutliers", "tileWarnings", "psfFallbackCheck"]

import contextlib
import glob
import os
import time

import numpy as np

TILE_PREFIX = "tile_"


# ---------------------------------------------------------------- tiling
def tileSpecs(width, height, tile=400, x0=0, y0=0, region=None):
    """Return the interiors of a tile grid that partitions an area exactly.

    ``ceil(size / tile)`` tiles per axis with sizes as equal as possible.

    Parameters
    ----------
    width, height : `int`
        Size of the area [px].
    tile : `int`, optional
        Target tile size [px].
    x0, y0 : `int`, optional
        Origin of the area.
    region : `tuple` [`int`, `int`, `int`, `int`], optional
        (xmin, xmax, ymin, ymax): keep only tiles overlapping it.

    Returns
    -------
    specs : `list` [`tuple` [`int`, `int`, `int`, `int`]]
        (x0, y0, w, h) per tile.
    """
    nx = max(1, int(np.ceil(width / tile)))
    ny = max(1, int(np.ceil(height / tile)))
    ex = np.round(np.linspace(0, width, nx + 1)).astype(int) + x0
    ey = np.round(np.linspace(0, height, ny + 1)).astype(int) + y0
    out = []
    for j in range(ny):
        for i in range(nx):
            t = (int(ex[i]), int(ey[j]), int(ex[i + 1] - ex[i]), int(ey[j + 1] - ey[j]))
            if region is not None:
                if (t[0] + t[2] - 1 < region[0] or t[0] > region[1]
                        or t[1] + t[3] - 1 < region[2] or t[1] > region[3]):
                    continue
            out.append(t)
    return out


def tileName(spec):
    """Return the name of a tile, e.g. 'x0400_y0000_400x400'.

    Parameters
    ----------
    spec : `tuple` [`int`, `int`, `int`, `int`]
        (x0, y0, w, h).

    Returns
    -------
    name : `str`
        The tile name.
    """
    x0, y0, w, h = spec
    return f"x{x0:04d}_y{y0:04d}_{w}x{h}"


# ---------------------------------------------------------------- per-tile products
def _residuals(data, model, var, bad):
    """Return RESIDUAL = data - model and RESIDUAL_SIGMA = residual / sqrt(var) as float32.

    Both are NaN on bad pixels (masked ones, e.g. saturated stars and their bleed trails: the fit
    does not use them, the data there is the processing's interpolation and the model there is
    unconstrained), and RESIDUAL_SIGMA also where the variance is not positive.  DATA and MODEL are
    written as they are.
    """
    resid = (np.asarray(data, np.float32) - np.asarray(model, np.float32))
    resid[np.asarray(bad) != 0] = np.nan
    var = np.asarray(var, np.float32)
    ok = np.isfinite(resid) & (var > 0)
    residSigma = np.full(resid.shape, np.nan, np.float32)
    residSigma[ok] = resid[ok] / np.sqrt(var[ok])
    return resid, residSigma


def addTileResiduals(outDir="detector_run"):
    """Add the RESIDUAL and RESIDUAL_SIGMA images to tile files written without them.

    Tiles fitted by older versions have only DATA, MODEL, VARIANCE and BAD; this adds the two
    residual images (nothing is refitted).  Files that already have them are left alone.

    Parameters
    ----------
    outDir : `str`, optional
        Directory with the tile files.

    Returns
    -------
    updated : `list` [`str`]
        The files that were rewritten.
    """
    from astropy.io import fits
    updated = []
    for path in sorted(glob.glob(os.path.join(outDir, f"{TILE_PREFIX}*.fits"))):
        with fits.open(path) as hl:
            if "RESIDUAL" in hl and "RESIDUAL_SIGMA" in hl:
                continue
            hdus = [h.copy() for h in hl]
        names = [h.name for h in hdus]
        hdr = hdus[names.index("DATA")].header
        get = {h.name: h.data for h in hdus}
        resid, residSigma = _residuals(get["DATA"], get["MODEL"], get["VARIANCE"], get["BAD"])
        at = names.index("MODEL") + 1
        new = [fits.ImageHDU(resid, header=hdr, name="RESIDUAL"),
               fits.ImageHDU(residSigma, header=hdr, name="RESIDUAL_SIGMA")]
        hdus = [h for h in hdus if h.name not in ("RESIDUAL", "RESIDUAL_SIGMA")]
        hdus[at:at] = new
        tmp = path + ".tmp"
        fits.HDUList(hdus).writeto(tmp, overwrite=True)
        os.replace(tmp, path)
        updated.append(path)
    return updated


def saveTileProducts(run, path, phot=None, meta=None):
    """Write one tile's results to a FITS file.

    DATA, MODEL, RESIDUAL, RESIDUAL_SIGMA, VARIANCE and BAD images over the tile's fit box
    (RESIDUAL = DATA - MODEL, RESIDUAL_SIGMA = RESIDUAL / sqrt(VARIANCE), both NaN on bad
    pixels; header keys X0/Y0 = fit-box origin, IX0/IY0/IX1/IY1 = interior, inclusive) and a
    CATALOG table (the photometry, with an ``owned`` column: source inside this tile's interior,
    half-open so boundary sources belong to exactly one tile).  The file is written atomically.

    Parameters
    ----------
    run : `lsst.meas.crowd.session.CutoutRun`
        The tile's finished run.
    path : `str`
        Output file.
    phot : `astropy.table.Table`, optional
        Photometry (computed if not given).
    meta : `dict`, optional
        Extra header keywords.

    Returns
    -------
    path : `str`
        The file written.
    """
    from astropy.io import fits
    from astropy.table import Table
    final = run.outerHistory[-1]
    exp, res = final["exposure"], final["result"]
    bb = exp.getBBox()
    ib = run.interiorBbox
    data = np.asarray(exp.image.array, np.float32)
    model = np.asarray(res["modelFull"], np.float32)
    var = np.asarray(exp.variance.array, np.float32)
    badBits = int(run.badBitmask)
    try:                     # SAT always counts as bad here: with satPixels="interpolated" the fit
        badBits |= exp.mask.getPlaneBitMask("SAT")   # uses those pixels, but the stitch's saturation
    except Exception:        # correction needs the saturated area (its radius drives the curve)
        pass
    bad = (((exp.mask.array & badBits) != 0) | ~np.isfinite(data)).astype(np.uint8)
    hdr = fits.Header()
    hdr["X0"], hdr["Y0"] = bb.getMinX(), bb.getMinY()
    hdr["IX0"], hdr["IY0"] = ib.getMinX(), ib.getMinY()
    hdr["IX1"], hdr["IY1"] = ib.getMaxX(), ib.getMaxY()
    hdr["TILE"] = run.name
    for k, v in (meta or {}).items():
        hdr[k[:8].upper()] = v
    if phot is None:
        from .photometry import measurePhotometry
        phot = measurePhotometry(run, verbose=False)
    cat = Table(phot, copy=True)
    x, y = np.asarray(cat["x"], float), np.asarray(cat["y"], float)
    # half-open ownership: a source on a tile boundary belongs to exactly one tile
    cat["owned"] = ((x >= ib.getMinX() - 0.5) & (x < ib.getMaxX() + 0.5) &
                    (y >= ib.getMinY() - 0.5) & (y < ib.getMaxY() + 0.5))
    cat["tile"] = run.name
    from .photometry import fitsMeta
    cat.meta = fitsMeta(cat.meta)                         # FITS keywords <= 8 characters
    resid, residSigma = _residuals(data, model, var, bad)
    hdus = [fits.PrimaryHDU(header=hdr)]
    for nm, arr in (("DATA", data), ("MODEL", model), ("RESIDUAL", resid),
                    ("RESIDUAL_SIGMA", residSigma), ("VARIANCE", var), ("BAD", bad)):
        hdus.append(fits.ImageHDU(arr, header=hdr, name=nm))
    hdus.append(fits.table_to_hdu(cat))
    hdus[-1].name = "CATALOG"
    tmp = path + ".tmp"
    fits.HDUList(hdus).writeto(tmp, overwrite=True)
    os.replace(tmp, path)                  # atomic: a killed job never leaves half a file
    return path


# ---------------------------------------------------------------- sky from neighbouring detectors
_SKY_EXT_BAD = ("SAT", "BAD", "CR", "EDGE", "INTRP", "NO_DATA", "SUSPECT", "SAT_GROWN")


def buildSkyExtension(detBox, strips, extendPx, clip=3.0):
    """Rasterise neighbouring detectors' pixels into a sky border around a detector.

    Every strip pixel is put on the detector's pixel grid at the nearest pixel of its mapped
    position; only positions outside the detector and at most ``extendPx`` beyond its edge are
    kept.  Bad pixels (``ok`` False) and star cores (more than ``clip`` sigma above the strip's
    median) are dropped; pixels landing on the same grid pixel are averaged.

    Parameters
    ----------
    detBox : `tuple` [`int`]
        (x0, x1, y0, y1) of the detector, inclusive, parent px.
    strips : `list` [`dict`]
        Per neighbour: ``x``, ``y`` (positions in the detector's pixel frame), ``value`` and
        ``var`` (on the detector's flux scale) and ``ok`` (usable), all 1-d arrays of equal size.
    extendPx : `int`
        Border width [px].
    clip : `float`, optional
        Star-core cut [sigma above the median].

    Returns
    -------
    ext : `dict`
        ``img``, ``var`` (NaN / 0 where empty), ``ok`` over the detector grown by ``extendPx``;
        ``x0``, ``y0`` (parent px of element [0, 0]), ``det`` (= detBox), ``e`` (= extendPx),
        ``nPix`` (filled border pixels).
    """
    x0, x1, y0, y1 = detBox
    e = int(extendPx)
    ox, oy = x0 - e, y0 - e
    NY, NX = (y1 - y0 + 1) + 2 * e, (x1 - x0 + 1) + 2 * e
    tot, n, vtot = np.zeros(NY * NX), np.zeros(NY * NX), np.zeros(NY * NX)
    for st in strips:
        x, y = np.asarray(st["x"], float), np.asarray(st["y"], float)
        v, var = np.asarray(st["value"], float), np.asarray(st["var"], float)
        ok = np.asarray(st["ok"], bool) & np.isfinite(v) & (var > 0)
        if ok.sum() < 10:
            continue
        ok &= v <= np.median(v[ok]) + clip * np.sqrt(np.where(var > 0, var, np.inf))
        ix, iy = np.round(x).astype(np.int64), np.round(y).astype(np.int64)
        out = (ix < x0) | (ix > x1) | (iy < y0) | (iy > y1)
        near = (ix >= ox) & (ix < ox + NX) & (iy >= oy) & (iy < oy + NY)
        m = ok & out & near
        k = (iy[m] - oy) * NX + (ix[m] - ox)
        np.add.at(tot, k, v[m])
        np.add.at(n, k, 1.0)
        np.add.at(vtot, k, var[m])
    filled = n > 0
    img = np.full(NY * NX, np.nan)
    varo = np.zeros(NY * NX)
    img[filled] = tot[filled] / n[filled]
    varo[filled] = vtot[filled] / n[filled] ** 2
    return dict(img=img.reshape(NY, NX).astype(np.float32),
                var=varo.reshape(NY, NX).astype(np.float32), ok=filled.reshape(NY, NX),
                x0=ox, y0=oy, det=(x0, x1, y0, y1), e=e, nPix=int(filled.sum()))


def _neighbourStrips(visitImage, visit, detector, extendPx, repo, collection, instrument,
                     visitImageCollections, verbose=True):
    """The neighbouring detectors' pixels within ``extendPx`` beyond this detector's edge.

    Neighbours are found from the Butler's visit-detector regions (falling back to every
    detector's WCS); of each, only the strip that maps near this detector is read (a ``bbox``
    read).  Pixel centres are mapped through both WCSs onto this detector's pixel grid, values
    and variances put on its flux scale through the two photometric calibrations' means.

    Returns
    -------
    strips : `list` [`dict`]
        As `buildSkyExtension` takes them, with ``detector`` (the neighbour's id).
    """
    import lsst.geom as geom
    from lsst.daf.butler import Butler
    butler = Butler(repo, collections=collection)
    where = f"instrument='{instrument}' AND visit={visit}"
    refs = butler.query_datasets("visit_image", collections=visitImageCollections, where=where,
                                 find_first=False)
    byDet = {}
    for r in refs:
        byDet.setdefault(int(r.dataId["detector"]), r)
    byDet.pop(int(detector), None)
    wcs, bb = visitImage.getWcs(), visitImage.getBBox()
    calMe = float(visitImage.getPhotoCalib().getCalibrationMean())
    e = int(extendPx)
    # candidates: detectors whose sky region comes within reach of this one
    cand = list(byDet)
    try:
        recs = {int(r.dataId["detector"]): r.region for r in butler.query_dimension_records(
            "visit_detector_region", where=where)}
        me = recs.get(int(detector))
        if me is not None:
            c0 = me.getBoundingCircle()
            reach = 2.0 * (e + 100) * wcs.getPixelScale(bb.getCenter()).asRadians()

            def sep(a, b):                       # angle between two unit vectors [rad]
                return float(np.arccos(np.clip(a.dot(b), -1.0, 1.0)))

            cand = [d for d in cand if d in recs
                    and sep(c0.getCenter(), recs[d].getBoundingCircle().getCenter())
                    < c0.getOpeningAngle().asRadians()
                    + recs[d].getBoundingCircle().getOpeningAngle().asRadians() + reach]
            if verbose:
                print(f"sky extension: {len(cand)} neighbouring detector(s) within reach")
    except Exception as ex:
        if verbose:
            print(f"sky extension: no detector regions ({type(ex).__name__}); checking every "
                  f"detector's WCS")
    # this detector's box grown by the border, as sky points along its outline
    g = e + 2
    xs = np.linspace(bb.getMinX() - g, bb.getMaxX() + g, 40)
    ys = np.linspace(bb.getMinY() - g, bb.getMaxY() + g, 40)
    px = np.concatenate([xs, xs, np.full(40, xs[0]), np.full(40, xs[-1])])
    py = np.concatenate([np.full(40, ys[0]), np.full(40, ys[-1]), ys, ys])
    ra, dec = wcs.pixelToSkyArray(px, py, degrees=True)
    strips = []
    for d in sorted(cand):
        ref = byDet[d]
        try:
            wcsN = butler.get(ref.makeComponentRef("wcs"))
            bbN = butler.get(ref.makeComponentRef("bbox"))
            nx_, ny_ = wcsN.skyToPixelArray(ra, dec, degrees=True)
            if not np.isfinite(nx_).any():
                continue
            box = geom.Box2I(geom.Point2I(int(np.floor(np.nanmin(nx_))), int(np.floor(np.nanmin(ny_)))),
                             geom.Point2I(int(np.ceil(np.nanmax(nx_))), int(np.ceil(np.nanmax(ny_)))))
            box.clip(bbN)
            if box.isEmpty():
                continue
            strip = butler.get(ref, parameters={"bbox": box})
            sb = strip.getBBox()
            yy, xx = np.mgrid[sb.getMinY():sb.getMaxY() + 1, sb.getMinX():sb.getMaxX() + 1]
            r_, d_ = wcsN.pixelToSkyArray(xx.ravel().astype(float), yy.ravel().astype(float),
                                          degrees=True)
            mx, my = wcs.skyToPixelArray(r_, d_, degrees=True)
            k = float(strip.getPhotoCalib().getCalibrationMean()) / calMe
            mk = strip.mask
            bad = 0
            for nm in _SKY_EXT_BAD:
                try:
                    bad |= mk.getPlaneBitMask(nm)
                except Exception:
                    pass
            strips.append(dict(detector=d, x=mx, y=my, value=strip.image.array.ravel() * k,
                               var=strip.variance.array.ravel() * k * k,
                               ok=(mk.array.ravel() & bad) == 0))
            if verbose:
                print(f"  detector {d}: strip {sb.getWidth()} x {sb.getHeight()} px, flux scale "
                      f"{k:.4f}")
        except Exception as ex:
            if verbose:
                print(f"  detector {d}: skipped ({type(ex).__name__}: {ex})")
    return strips


def skyExtension(visitImage, visit, detector, extendPx, repo, collection, instrument,
                 visitImageCollections, strips=None, verbose=True):
    """The neighbouring detectors' sky border of a detector, with a check of their sky levels.

    Builds the border (`buildSkyExtension` on `_neighbourStrips`) and prints, per side, the
    median of the border next to the edge against the median of this detector's own pixels just
    inside it: each detector's background was subtracted on its own, so an offset there would be
    carried into the edge tiles' sky.

    Parameters
    ----------
    visitImage : `lsst.afw.image.Exposure`
        This detector's visit image.
    visit, detector : `int`
        Visit and detector ids.
    extendPx : `int`
        Border width [px].
    repo, collection, instrument, visitImageCollections : `str`
        Butler settings (as `fitTiles`).
    strips : `list` [`dict`], optional
        Strips to use instead of reading the neighbours (tests).
    verbose : `bool`, optional
        Print what was found.

    Returns
    -------
    ext : `dict` or `None`
        As `buildSkyExtension` returns it, with ``offsets`` (per side: border - inside median),
        or None if no neighbour pixel was found.
    """
    t0 = time.perf_counter()
    bb = visitImage.getBBox()
    detBox = (bb.getMinX(), bb.getMaxX(), bb.getMinY(), bb.getMaxY())
    if strips is None:
        strips = _neighbourStrips(visitImage, visit, detector, extendPx, repo, collection,
                                  instrument, visitImageCollections, verbose=verbose)
    ext = buildSkyExtension(detBox, strips, extendPx)
    if ext["nPix"] == 0:
        if verbose:
            print("sky extension: no neighbouring pixels found -- off")
        return None
    img, ok = ext["img"], ext["ok"]
    e = ext["e"]
    me = np.asarray(visitImage.image.array, float)
    meOk = np.isfinite(me)
    try:
        mk = visitImage.mask
        bad = 0
        for nm in _SKY_EXT_BAD:
            try:
                bad |= mk.getPlaneBitMask(nm)
            except Exception:
                pass
        meOk &= (mk.array & bad) == 0
    except Exception:
        pass
    w = 10
    sides = dict(left=((slice(None), slice(0, e)), (slice(None), slice(0, w))),
                 right=((slice(None), slice(-e, None)), (slice(None), slice(-w, None))),
                 bottom=((slice(0, e), slice(None)), (slice(0, w), slice(None))),
                 top=((slice(-e, None), slice(None)), (slice(-w, None), slice(None))))
    offsets = {}
    for side, (bsl, msl) in sides.items():
        b = img[bsl][ok[bsl]]
        m = me[msl][meOk[msl]]
        if len(b) > 100 and len(m) > 100:
            offsets[side] = float(np.median(b) - np.median(m))
    ext["offsets"] = offsets
    if verbose:
        dets = sorted({s.get("detector") for s in strips} - {None})
        print(f"sky extension: {ext['nPix']} px within {e} px beyond the edge from detector(s) "
              f"{dets} in {time.perf_counter() - t0:.0f} s; median border - inside (counts): "
              + ", ".join(f"{k} {v:+.1f}" for k, v in offsets.items())
              + "  (each detector's background was subtracted on its own: a large offset is "
                "carried into the edge tiles' sky)")
    return ext


# ---------------------------------------------------------------- fitting
def _loadVisitImage(visit, detector, repo, collection, instrument, visitImageCollections):
    """Load a visit image through the Butler."""
    from lsst.daf.butler import Butler
    butler = Butler(repo, collections=collection)
    where = f"instrument='{instrument}' AND visit={visit} AND detector={detector}"
    refs = butler.query_datasets("visit_image", collections=visitImageCollections, where=where,
                                 find_first=False)
    if not refs:
        raise RuntimeError(f"no visit_image for visit {visit}, detector {detector}")
    return butler.get("visit_image", collections=visitImageCollections, dataId=refs[0].dataId)


# source catalogues with the calib_psf_* flags of the visit PSF, newest pipeline names first
_PSF_STAR_DATASETS = ("single_visit_star_unstandardized", "initial_stars_detector", "src")


def _loadPsfStarCatalog(visit, detector, repo, collection, instrument, visitImageCollections):
    """Load the visit's source catalogue with PSF-star flags, or None if there is none."""
    from lsst.daf.butler import Butler
    butler = Butler(repo, collections=collection)
    where = f"instrument='{instrument}' AND visit={visit} AND detector={detector}"
    for name in _PSF_STAR_DATASETS:
        try:
            refs = butler.query_datasets(name, collections=visitImageCollections, where=where,
                                         find_first=False)
            if refs:
                return butler.get(refs[0])
        except Exception:
            continue
    return None


def fitTiles(visit, detector, config=None, outDir="detector_run", tile=400, pad=30,
             taskIndex=0, nTasks=1, region=None, repo="dp2_prep",
             collection="LSSTCam/runs/DRP/DP2", instrument="LSSTCam",
             visitImageCollections="LSSTCam/runs/*", psfSource="visit", overwrite=False,
             visitImage=None, plots=None, plotDir=None, allSourcePages=False, nJobs=1,
             psfFallback=True, psfFallbackMaxApPsf=0.1, psfFallbackMaxFwhmRatio=1.3,
             **overrides):
    """Fit this task's share of a detector's tiles and write one file per tile.

    Tiles already on disk are skipped, so the job can be restarted; a failing tile is reported
    and the task moves on.  With ``plots``, every diagnostic plot of the chosen tiles
    (`lsst.meas.crowd.runPlots.saveRunPlots`) goes to ``<plotDir>/<tile name>/``, and task 0
    also writes the detector-level PSF plots to ``<plotDir>/detector/``; a chosen tile whose
    plots are missing is refitted even if its tile file exists.

    Parameters
    ----------
    visit, detector : `int`
        Visit and detector ids.
    config : `dict`, optional
        Pipeline configuration (default ``makeConfig(CROWDED_FIELD_CONFIG)``).
    outDir : `str`, optional
        Output directory.
    tile, pad : `int`, optional
        Tile interior size and fit padding [px].
    taskIndex, nTasks : `int`, optional
        This task fits tiles ``taskIndex``, ``taskIndex + nTasks``, ... (one Slurm array task
        each).
    region : `tuple` [`int`, `int`, `int`, `int`], optional
        (xmin, xmax, ymin, ymax): only tiles overlapping it (for tests).
    repo : `str`, optional
        Butler repository path or alias.
    collection : `str`, optional
        Default Butler collection.
    instrument : `str`, optional
        Instrument name.
    visitImageCollections : `str`, optional
        Collections searched for the visit image.
    psfSource : `str`, optional
        'visit' or 'refit' (see `lsst.meas.crowd.session.buildDetectorPsf`).
    overwrite : `bool`, optional
        Refit tiles that already have a file.
    visitImage : `lsst.afw.image.Exposure`, optional
        An already-loaded visit image (skips the Butler).
    plots : `str` or `list` [`str`], optional
        Tiles to write all plots for: None (no plots), 'sample' (the tiles at the corners, the
        centre and two edge midpoints, `lsst.meas.crowd.runPlots.sampleTileNames`), 'all', or a
        list of tile names.
    plotDir : `str`, optional
        Directory for the plots (default ``<outDir>/plots``).
    allSourcePages : `bool`, optional
        Write a per-source page for every source of a plotted tile (default: 4 pages).
    nJobs : `int` or `str`, optional
        Fit this many tiles at once in forked worker processes; each worker writes its tile file
        and its log (``<outDir>/logs/<tile>.log``) and uses one BLAS thread.  ``"auto"``: the
        usable CPUs (`availableCpus`, which honours container CPU quotas).  1 = one after another
        in this process, with BLAS threads capped at the usable CPUs.
    psfFallback : `bool`, optional
        Refit a tile with the visit's PSF (no PSF refit) when the PSF it fitted for itself fails
        `psfFallbackCheck`, and keep the better fit.  Only for tiles that refit their PSF
        (``refitPsf``).  The tile file's header says which PSF was kept (``PSFMODE``) and why
        (``PSFFAIL``).
    psfFallbackMaxApPsf : `float`, optional
        Failed: the median aperture - PSF magnitude of the tile's point sources with S/N > 20
        is beyond +/- this [mag] (the PSF misses light).
    psfFallbackMaxFwhmRatio : `float`, optional
        Failed: the tile's PSF FWHM is more than this times the visit PSF's at the tile centre
        (or less than its inverse).
    **overrides
        Keyword arguments of ``runSessionGaia`` (e.g. ``maxOuter=3, maxInner=15``).

    Returns
    -------
    paths : `list` [`str`]
        Tile files of this task that exist.
    """
    from . import session as cn
    from .gaiaCatalog import attachGaia
    os.makedirs(outDir, exist_ok=True)
    if visitImage is None:
        visitImage = _loadVisitImage(visit, detector, repo, collection, instrument,
                                     visitImageCollections)
    bb = visitImage.getBBox()
    specs = tileSpecs(bb.getWidth(), bb.getHeight(), tile, bb.getMinX(), bb.getMinY(), region)
    mine = specs[taskIndex::nTasks]
    paths = {tileName(s): os.path.join(outDir, f"{TILE_PREFIX}{tileName(s)}.fits") for s in mine}
    plotDir = plotDir or os.path.join(outDir, "plots")
    if plots is None or plots == "none":
        plotNames = set()
    elif plots == "all":
        plotNames = {tileName(s) for s in specs}
    elif plots == "sample":
        from .runPlots import sampleTileNames
        plotNames = set(sampleTileNames(specs, bb.getWidth(), bb.getHeight(), bb.getMinX(),
                                        bb.getMinY()))
    else:
        plotNames = set([plots] if isinstance(plots, str) else plots)

    def _needsPlots(name):
        return name in plotNames and not os.path.exists(os.path.join(plotDir, name, "index.txt"))

    todo = [s for s in mine if overwrite or not os.path.exists(paths[tileName(s)])
            or _needsPlots(tileName(s))]
    print(f"detector {detector} of visit {visit}: {len(specs)} tiles of ~{tile} px (pad {pad}); "
          f"task {taskIndex + 1}/{nTasks} has {len(mine)}, {len(todo)} still to fit"
          + (f"; plots for {len(plotNames)} tile(s) in {plotDir}" if plotNames else ""))
    detPlotDir = os.path.join(plotDir, "detector")
    detPlots = (bool(plotNames) and taskIndex == 0
                and not os.path.exists(os.path.join(detPlotDir, "index.txt")))
    if detPlots and psfSource == "visit":
        _detectorPlots(visitImage, detPlotDir, None, visit, detector, repo, collection,
                       instrument, visitImageCollections)
    if not todo:
        return sorted(paths.values())
    cfg = config if config is not None else cn.makeConfig(cn.CROWDED_FIELD_CONFIG)
    specsTodo = [dict(x0=s[0], y0=s[1], w=s[2], h=s[3], name=tileName(s)) for s in todo]
    sess = cn.prepareSession(visit, detector, specsTodo, pad=pad, psfSource=psfSource,
                             visitImage=visitImage)
    if detPlots and psfSource != "visit":
        _detectorPlots(visitImage, detPlotDir, sess, visit, detector, repo, collection,
                       instrument, visitImageCollections)
    attachGaia(sess, cacheDir=os.path.join(outDir, "gaia_cache"),
               **({"repo": repo} if repo else {}))
    # defaults for settings the configuration does not make itself (the fast preset sets maxOuter)
    kw = {k: v for k, v in dict(maxOuter=3, maxInner=15, psfPolishCycles=3).items() if k not in cfg}
    kw.update(overrides)
    _TILE.clear()
    _TILE.update(sess=sess, cfg=cfg, kw=kw, paths=paths, plotNames=plotNames, plotDir=plotDir,
                 allSourcePages=allSourcePages, visit=visit, detector=detector,
                 psfFallback=(dict(maxApPsf=psfFallbackMaxApPsf, maxFwhmRatio=psfFallbackMaxFwhmRatio)
                              if psfFallback else None))
    tAll = time.perf_counter()
    names = [tileName(s) for s in todo]
    if nJobs == "auto":
        nJobs = availableCpus()
    from .pipeline import _params
    try:
        P = _params(dict(cfg, **kw))
    except ValueError:                           # overrides that are not pipeline options
        P = _params(cfg)
    if nJobs and nJobs > 1 and len(names) > 1:
        _TILE["logDir"] = os.path.join(outDir, "logs")
        os.makedirs(_TILE["logDir"], exist_ok=True)
    from . import pipeline as _pl
    _pl._SKY_EXT.clear()
    if P["skyExtendPx"]:
        # the neighbours' sky border, read once here and shared with the forked workers
        try:
            ext = skyExtension(visitImage, visit, detector, int(P["skyExtendPx"]), repo,
                               collection, instrument, visitImageCollections)
            if ext is not None:
                _pl._SKY_EXT.update(ext)
        except Exception as e:
            print(f"sky extension failed ({type(e).__name__}: {e}) -- off")
    if P["detectorPsf"] and len(names) > 1:
        # a grid of local PSFs: the sampled tiles are fitted the full way (pass, their own PIFF
        # PSF, another pass) and their PIFF models are interpolated for every other tile, which
        # refits its own PSF only if the interpolated one does not fit its bright stars
        bb = visitImage.getBBox()
        picks = sampleTiles(todo, int(P["detectorPsfTiles"]), bb.getWidth(), bb.getHeight(),
                            bb.getMinX(), bb.getMinY())
        pickNames = [tileName(s_) for s_ in picks]
        rest = [n for n in names if n not in set(pickNames)]
        full = dict(maxOuter=2, minOuter=1, refitPsf="piff")
        _TILE["kwFor"] = {n: dict(kw, **full, psfRefitMaxChi2=0.0) for n in pickNames}
        _TILE["kwFor"].update({n: dict(kw, **full, psfRefitMaxChi2=float(P["detectorPsfMaxChi2"]))
                               for n in rest})
        _TILE["wantKernel"] = set(pickNames)
        print(f"PSF grid: {len(pickNames)} sampled tile(s) fitted with their own PIFF PSF ...")
        res1 = _runTiles(pickNames, nJobs, tAll)
        got = [(r[0], r[5]) for r in res1 if r[1] and r[5] is not None]
        bad = gridPsfOutliers([k for _, k in got])
        for j in bad:
            print(f"PSF grid: tile {got[j][0]}'s PSF is unlike the other samples' ({bad[j]}) -- "
                  f"left out of the grid; check that tile")
        kernels = [k for j, (_, k) in enumerate(got) if j not in bad]
        tGrid = time.perf_counter() - tAll
        if len(kernels) >= 1:
            _TILE["tilePsfs"] = gridPsfs(kernels, {n: sess.jobs[n]["interior"] for n in rest},
                                         int(P["detectorPsfNeighbours"]))
            print(f"PSF grid: {len(kernels)} local PIFF PSF(s) in {tGrid:.0f} s; the other "
                  f"{len(rest)} tile(s) start from their interpolation and refit only if their "
                  f"bright-star chi2 > {P['detectorPsfMaxChi2']:g}")
        else:
            print("PSF grid: no local PSF (PIFF failed in every sampled tile) -- the other tiles "
                  "refit their PSF one by one")
            for n in rest:
                _TILE["kwFor"][n]["psfRefitMaxChi2"] = 0.0
        res2 = _runTiles(rest, nJobs, tAll)
        notes = [r[4] for r in res2 if r[1] and r[4]]
        nRef = sum("refitted" in t for t in notes)
        print(f"PSF grid: {len(notes) - nRef} of the {len(rest)} other tile(s) kept the "
              f"interpolated PSF, {nRef} refitted their own (threshold chi2 "
              f"{P['detectorPsfMaxChi2']:g})")
    else:
        _runTiles(names, nJobs, tAll)
    _TILE.clear()
    _pl._SKY_EXT.clear()
    print(f"\ntask {taskIndex + 1}/{nTasks}: {len(todo)} tile(s) in "
          f"{time.perf_counter() - tAll:.0f} s")
    return sorted(p for p in paths.values() if os.path.exists(p))


# ---------------------------------------------------------------- CPUs
def availableCpus(cgroupRoot="/sys/fs/cgroup"):
    """Return the number of CPUs this process may actually use.

    Container CPU limits (the RSP's notebook servers, Kubernetes) are set as a cgroup quota, not
    by hiding cores: ``os.cpu_count()`` and even ``os.sched_getaffinity`` can show every core of
    the node (e.g. 128) while the quota allows 4.  The quota is read from cgroup v2
    (``cpu.max``) or v1 (``cpu/cpu.cfs_quota_us`` / ``cpu.cfs_period_us``); the smaller of it
    and the visible CPUs is returned, at least 1.

    Parameters
    ----------
    cgroupRoot : `str`, optional
        Where the cgroup files are (for tests).

    Returns
    -------
    n : `int`
        Usable CPUs.
    """
    try:
        visible = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        visible = os.cpu_count() or 1
    quota = None
    try:
        with open(os.path.join(cgroupRoot, "cpu.max")) as fh:
            q, p = fh.read().split()[:2]
        if q != "max":
            quota = int(q) / int(p)
    except (OSError, ValueError):
        try:
            with open(os.path.join(cgroupRoot, "cpu", "cpu.cfs_quota_us")) as fh:
                q = int(fh.read().strip())
            with open(os.path.join(cgroupRoot, "cpu", "cpu.cfs_period_us")) as fh:
                p = int(fh.read().strip())
            if q > 0 and p > 0:
                quota = q / p
        except (OSError, ValueError):
            pass
    n = visible if quota is None else min(visible, int(quota))
    return max(1, int(n))


def limitBlasThreads(n=None, verbose=True):
    """Cap the threads of NumPy's BLAS / OpenMP libraries in this process (default: the usable CPUs).

    Under a cgroup CPU quota, BLAS libraries start one thread per *visible* core (128 on an RSP
    node) for a quota of a few CPUs; the process is then throttled whenever it exceeds the quota,
    which can slow everything down several times.  Call this once at the start of a notebook.

    Parameters
    ----------
    n : `int`, optional
        Thread cap (default `availableCpus`).
    verbose : `bool`, optional
        Print what was done.

    Returns
    -------
    n : `int`
        The cap applied (None if threadpoolctl is not installed: then only the environment
        variables are set, which affects libraries loaded later).
    """
    n = int(n or availableCpus())
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[var] = str(n)
    try:
        from threadpoolctl import threadpool_limits
    except ImportError:
        if verbose:
            print(f"threadpoolctl not installed: set OMP/OPENBLAS/MKL_NUM_THREADS={n} for libraries "
                  "loaded from now on")
        return None
    threadpool_limits(n)
    if verbose:
        print(f"BLAS / OpenMP threads capped at {n} (usable CPUs: {availableCpus()}, "
              f"visible: {os.cpu_count()})")
    return n


# ---------------------------------------------------------------- fitting one tile
_TILE = {}       # state shared with forked tile workers (set by fitTiles, nothing is pickled)


def sampleTiles(specs, n, width, height, x0=0, y0=0):
    """Pick about ``n`` tiles spread evenly over the detector, edges and corners included.

    The tile nearest each point of a square grid that runs from the first to the last tile centre
    in x and y, so the detector PSF is fitted out to every edge instead of being extrapolated there.

    Parameters
    ----------
    specs : `list` [`tuple`]
        Tile specs (x0, y0, w, h) as `tileSpecs` returns them.
    n : `int`
        Number of tiles wanted (rounded to a square grid).
    width, height : `int`
        Detector size [px].
    x0, y0 : `int`, optional
        Detector origin [px].

    Returns
    -------
    picks : `list` [`tuple`]
        The chosen specs (no repeats; all of them when there are at most ``n``).
    """
    specs = list(specs)
    if len(specs) <= n:
        return specs
    k = max(1, int(round(np.sqrt(n))))
    cx = np.array([s[0] + s[2] / 2 for s in specs])
    cy = np.array([s[1] + s[3] / 2 for s in specs])
    gx = np.linspace(cx.min(), cx.max(), k)
    gy = np.linspace(cy.min(), cy.max(), k)
    picks = []
    for ty in gy:
        for tx in gx:
            d = np.hypot(cx - tx, cy - ty)
            for i in np.argsort(d):
                if specs[i] not in picks:
                    picks.append(specs[i])
                    break
    return picks


def kernelStats(kernel):
    """Return a PSF kernel's half-maximum FWHM [px] and its flux fraction within 2 x that FWHM.

    Unlike the second moments, the half-maximum width ignores the wings, and the fraction shows
    how much flux sits in them.

    Parameters
    ----------
    kernel : array-like
        Square PSF kernel image (any normalisation).

    Returns
    -------
    fwhm : `float`
        Half-maximum FWHM [px], from the area above half the peak.
    frac2 : `float`
        Fraction of the flux within a radius of 2 x ``fwhm`` of the peak.
    """
    k = np.asarray(kernel, float)
    k = k / k.sum()
    fwhm = 2.0 * np.sqrt(np.count_nonzero(k >= 0.5 * k.max()) / np.pi)
    h = k.shape[0] // 2
    u = np.arange(-h, h + 1)
    yc, xc = np.unravel_index(np.argmax(k), k.shape)
    r = np.hypot(*np.meshgrid(u - (xc - h), u - (yc - h)))
    return float(fwhm), float(k[r <= 2.0 * fwhm].sum())


def gridPsfOutliers(kernels, maxFwhmRatio=1.5, maxCoreDrop=0.15):
    """Find sampled PSFs unlike the others: too wide, or too much flux in the wings.

    Parameters
    ----------
    kernels : `list` [`tuple`]
        (x, y, kernel) of every sampled tile's PSF.
    maxFwhmRatio : `float`, optional
        Largest accepted ratio of a half-maximum FWHM to the samples' median (or its inverse).
    maxCoreDrop : `float`, optional
        Largest accepted drop of the flux fraction within 2 FWHM below the samples' median.

    Returns
    -------
    outliers : `dict` [`int`, `str`]
        Index into ``kernels`` -> the reason.  Empty with fewer than three samples.
    """
    if len(kernels) < 3:
        return {}
    st = np.array([kernelStats(k) for _, _, k in kernels])
    mF, mC = np.median(st[:, 0]), np.median(st[:, 1])
    out = {}
    for j, (f, c) in enumerate(st):
        if f > maxFwhmRatio * mF or f < mF / maxFwhmRatio:
            out[j] = f"FWHM {f:.1f} px, the samples' median {mF:.1f} px"
        elif c < mC - maxCoreDrop:
            out[j] = (f"{100 * c:.0f}% of the flux within 2 FWHM, the samples' median "
                      f"{100 * mC:.0f}%")
    return out


def tileWarnings(cats, fwhms, names, maxFwhmRatio=1.5, maxErrExcess=1.5, snrRange=(30.0, 300.0),
                 minStars=10):
    """Flag tiles whose PSF width or flux errors stand out from the detector's other tiles.

    Parameters
    ----------
    cats : `list` [`astropy.table.Table`]
        Each tile's catalogue (its own sources).
    fwhms : `list` [`float`]
        Each tile's PSF FWHM [px] (NaN if unknown).
    names : `list` [`str`]
        Tile names.
    maxFwhmRatio : `float`, optional
        Flag a FWHM more than this times the tiles' median (or less than its inverse).
    maxErrExcess : `float`, optional
        Flag a tile whose point sources in ``snrRange`` have a median ``psfMagErr`` more than this
        times the detector's median at their magnitude.
    snrRange : `tuple` [`float`, `float`], optional
        PSF S/N range of the stars used for the error check.
    minStars : `int`, optional
        Fewest such stars for the check.

    Returns
    -------
    warnings : `list` [`str`]
        One line per flagged tile.
    """
    out = []
    fw = np.asarray(fwhms, float)
    if np.isfinite(fw).sum() >= 3:
        med = np.nanmedian(fw)
        for n, f in zip(names, fw):
            if np.isfinite(f) and (f > maxFwhmRatio * med or f < med / maxFwhmRatio):
                out.append(f"tile {n}: PSF FWHM {f:.1f} px, the tiles' median {med:.1f} px")
    need = ("psfMag", "psfMagErr", "psfSnr")
    if len(cats) >= 3 and all(all(c in t.colnames for c in need) for t in cats if len(t)):
        mags, errs, idx = [], [], []
        for j, t in enumerate(cats):
            if not len(t):
                continue
            snr = np.asarray(t["psfSnr"], float)
            ok = (snr > snrRange[0]) & (snr < snrRange[1]) & np.isfinite(np.asarray(t["psfMagErr"], float))
            if "extended" in t.colnames:
                ok &= ~np.asarray(t["extended"], bool)
            mags.append(np.asarray(t["psfMag"], float)[ok])
            errs.append(np.asarray(t["psfMagErr"], float)[ok])
            idx.append(np.full(int(ok.sum()), j))
        if mags:
            mag, err, idx = np.concatenate(mags), np.concatenate(errs), np.concatenate(idx)
            if len(mag) >= 3 * minStars:
                edges = np.arange(np.floor(mag.min() * 4) / 4, mag.max() + 0.25, 0.25)
                b = np.clip(np.digitize(mag, edges) - 1, 0, len(edges) - 2)
                medB = np.array([np.median(err[b == i]) if np.any(b == i) else np.nan
                                 for i in range(len(edges) - 1)])
                excess = err / medB[b]
                for j in np.unique(idx):
                    e = excess[idx == j]
                    if len(e) >= minStars and np.nanmedian(e) > maxErrExcess:
                        out.append(f"tile {names[j]}: flux errors {np.nanmedian(e):.1f} x the "
                                   f"detector's at the same magnitude ({len(e)} stars, S/N "
                                   f"{snrRange[0]:g}-{snrRange[1]:g})")
    return out


def gridPsfs(kernels, interiors, nNeighbours=4):
    """Interpolate local PSF models to tiles: inverse-distance-squared mean of the nearest ones.

    Parameters
    ----------
    kernels : `list` [`tuple`]
        (x, y, kernel) of every local model: the tile centre [px] and its PSF image there.
    interiors : `dict` [`str`, `lsst.geom.Box2I`]
        Tile name -> interior; each gets the PSF at its centre.
    nNeighbours : `int`, optional
        Local models averaged per tile.

    Returns
    -------
    psfs : `dict` [`str`, `lsst.afw.detection.Psf`]
        Tile name -> spatially constant PSF (unit sum).
    """
    from . import fitLib as L
    size = min(k.shape[0] for _, _, k in kernels)
    ks = []
    for _, _, k in kernels:                      # common (smallest) size, centred
        o = (k.shape[0] - size) // 2
        kk = np.asarray(k[o:o + size, o:o + size], float)
        ks.append(kk / kk.sum())
    pos = np.array([(x, y) for x, y, _ in kernels], float)
    out = {}
    for name, ib in interiors.items():
        c = ib.getCenter()
        d = np.hypot(pos[:, 0] - c.getX(), pos[:, 1] - c.getY())
        near = np.argsort(d)[:max(1, int(nNeighbours))]
        if d[near[0]] < 1.0:
            w = np.zeros(len(near))
            w[0] = 1.0
        else:
            w = 1.0 / d[near] ** 2
        K = sum(wi * ks[j] for wi, j in zip(w, near)) / w.sum()
        out[name] = L.kernelToLsstPsf(K / K.sum())
    return out


def _runTiles(names, nJobs, tAll):
    """Fit tiles (in parallel with ``nJobs`` > 1) and print a line per tile.

    Returns
    -------
    results : `list` [`tuple`]
        Per tile (name, ok, seconds, sources in the interior, note or error, kernel or None).
    """
    if not names:
        return []
    if nJobs and nJobs > 1 and len(names) > 1:
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor, as_completed
        n = min(int(nJobs), len(names))
        print(f"fitting {len(names)} tile(s) with {n} parallel workers; per-tile logs in "
              f"{_TILE['logDir']}")
        out = []
        with ProcessPoolExecutor(n, mp_context=mp.get_context("fork")) as ex:
            futs = [ex.submit(_fitTileWorker, name) for name in names]
            for k, fut in enumerate(as_completed(futs)):
                r = fut.result()
                name, ok, secs, nIn, err = r[:5]
                out.append(r)
                print(f"[{k + 1}/{len(names)}, {time.perf_counter() - tAll:6.0f} s] tile {name}: "
                      + (f"{nIn} sources, {secs:.0f} s" + (f" | {err}" if err else "") if ok
                         else f"FAILED ({err}) -- rerun to retry"))
        return out
    try:                                         # no more BLAS threads than usable CPUs
        from threadpoolctl import threadpool_limits
        limit = threadpool_limits(availableCpus())
    except ImportError:
        limit = contextlib.nullcontext()
    out = []
    with limit:
        for k, name in enumerate(names):
            print(f"\n######## tile {k + 1}/{len(names)}: {name}")
            t0 = time.perf_counter()
            nIn = _fitTile(name)
            out.append((name, nIn is not None, time.perf_counter() - t0, nIn,
                        _TILE.get("lastNote") or None, _TILE.get("lastKernel")))
    return out


def _fitTile(name):
    """Fit one tile of the current `fitTiles` call and write its file (and plots).

    Parameters
    ----------
    name : `str`
        Tile name.

    Returns
    -------
    nIn : `int` or `None`
        Sources in the tile's interior; None if the tile failed.
    """
    import contextlib
    import io
    from .photometry import measurePhotometry
    from .pipeline import runSessionGaia
    sess, cfg, kw, paths = _TILE["sess"], _TILE["cfg"], _TILE["kw"], _TILE["paths"]
    plotNames, plotDir = _TILE["plotNames"], _TILE["plotDir"]
    allSourcePages, visit, detector = _TILE["allSourcePages"], _TILE["visit"], _TILE["detector"]
    t0 = time.perf_counter()
    nIn, note, kernel = None, "", None
    kw = _TILE.get("kwFor", {}).get(name, kw)    # PSF grid: per-tile settings and start PSF
    tilePsf = _TILE.get("tilePsfs", {}).get(name)
    try:
        if tilePsf is not None:
            import copy
            sessT = copy.copy(sess)
            sessT.psf = tilePsf
        else:
            sessT = sess
        runs = runSessionGaia(sessT, cfg, names=[name], plotFinal=False, **kw)
        run = runs[name]
        note = _psfNote(run, tilePsf is not None)
        if name in _TILE.get("wantKernel", ()):
            kernel = _localKernel(run, sess.jobs[name]["interior"])

        def _phot(r):
            with contextlib.redirect_stdout(io.StringIO()):
                return (r.photometry if getattr(r, "photometry", None) is not None
                        else measurePhotometry(r, verbose=False, gaia=getattr(sess, "gaia", None)))

        phot = _phot(run)
        psfMeta = {}
        fb = _TILE.get("psfFallback")
        refits = dict(cfg, **kw).get("refitPsf", "piff")
        failed = False
        if fb and refits:
            try:                                 # the check must never cost the tile its file
                fwhmVisit = _visitFwhm(sess, name)
                failed, why, score = psfFallbackCheck(phot, fwhmVisit, **fb)
                psfMeta = dict(psfMode="tile")
            except Exception as e:
                print(f"######## tile {name}: PSF check skipped ({type(e).__name__}: {e})")
                failed = False
            if failed:
                print(f"######## tile {name}: its own PSF failed the check ({why}) -- refitting "
                      f"it with the visit PSF (FWHM {fwhmVisit:.2f} px)")
                try:
                    run2 = runSessionGaia(sess, cfg, names=[name], plotFinal=False,
                                          **dict(_TILE["kw"], refitPsf=False))[name]
                    phot2 = _phot(run2)
                    failed2, why2, score2 = psfFallbackCheck(phot2, fwhmVisit, **fb)
                    keep2 = (not failed2) or score2 < score
                    print(f"######## tile {name}: visit PSF "
                          + ("passes the check" if not failed2 else f"also fails ({why2})")
                          + f" -> keeping the {'visit' if keep2 else 'own'} PSF fit")
                    if keep2:
                        run, phot, note = run2, phot2, f"own PSF failed ({why}), visit PSF kept"
                        psfMeta = dict(psfMode="visit", psfFail=why[:60])
                    else:
                        note = f"own PSF failed ({why}), visit PSF no better ({why2}), own kept"
                        psfMeta = dict(psfMode="tile", psfFail=why[:60])
                except Exception as e:           # keep the first fit
                    import traceback
                    traceback.print_exc()
                    print(f"######## tile {name}: visit-PSF refit failed ({type(e).__name__}: {e}) "
                          "-- keeping the first fit")
                    psfMeta = dict(psfMode="tile", psfFail=why[:60])
        saveTileProducts(run, paths[name], phot,
                         meta=dict(visit=visit, detector=detector,
                                   seconds=time.perf_counter() - t0, **psfMeta))
        if name in plotNames:
            from .runPlots import saveRunPlots
            t1 = time.perf_counter()
            print(f"######## tile {name}: writing all plots")
            saveRunPlots(run, os.path.join(plotDir, name), phot=phot,
                         initialBackground=getattr(sess, "bgImage", None),
                         allSourcePages=allSourcePages)
            print(f"######## tile {name}: plots took {time.perf_counter() - t1:.0f} s")
        nIn = int(np.sum(phot["inInterior"])) if "inInterior" in phot.colnames else len(phot)
        print(f"######## tile {name}: {nIn} sources in its interior, "
              f"{time.perf_counter() - t0:.0f} s -> {paths[name]}" + (f" | {note}" if note else ""))
    except Exception as e:                       # keep going: one bad tile must not kill the job
        import traceback
        traceback.print_exc()
        print(f"######## tile {name} FAILED ({type(e).__name__}: {e}) -- rerun to retry")
    finally:
        sess.jobs.pop(name, None)                # free the cutout
    _TILE["lastNote"], _TILE["lastKernel"] = note, kernel
    return nIn


def _visitFwhm(sess, name):
    """Return the FWHM [px] of the visit's PSF at a tile's centre.

    The PSF is that of the tile's cutout of the visit image, else the session's; NaN when neither
    has one.
    """
    from .fitLib import _fwhm
    job = sess.jobs[name]
    psf = None
    raw = job.get("raw")
    if raw is not None and hasattr(raw, "getPsf"):
        psf = raw.getPsf()
    if psf is None:
        psf = getattr(sess, "psf", None)
    if psf is None:
        return float("nan")
    return float(_fwhm(psf, job["interior"].getCenter()))


def psfFallbackCheck(phot, fwhmVisit, maxApPsf=0.1, maxFwhmRatio=1.3, minSnr=20.0):
    """Check whether a tile's fitted PSF has gone wrong.

    A wrong PSF leaves light outside the PSF model, so the point sources' aperture magnitudes
    come out brighter than their PSF magnitudes, and it is usually much wider than the visit's.

    Parameters
    ----------
    phot : `astropy.table.Table`
        The tile's photometry (`lsst.meas.crowd.photometry.measurePhotometry`); its
        ``meta['fwhmPx']`` is the FWHM of the PSF the fit used.
    fwhmVisit : `float`
        FWHM of the visit's PSF at the tile [px].
    maxApPsf : `float`, optional
        Failed if the median ``apMinusPsf`` of the point sources with S/N > ``minSnr`` (and their
        aperture on usable pixels) is beyond +/- this [mag].
    maxFwhmRatio : `float`, optional
        Failed if the PSF FWHM is more than this times ``fwhmVisit`` (or less than its inverse).
    minSnr : `float`, optional
        S/N of the stars used for the aperture - PSF median.

    Returns
    -------
    failed : `bool`
        The PSF failed one of the two tests.
    why : `str`
        What failed ("" if nothing).
    score : `float`
        How far off it is (larger = worse): ``|median ap - PSF| / maxApPsf`` or the FWHM ratio's
        log distance from 1 over that of ``maxFwhmRatio``, whichever is larger.
    """
    def col(n, default):
        return np.asarray(phot[n], float) if n in phot.colnames else np.full(len(phot), default)

    ap = col("apMinusPsf", np.nan)
    ok = np.isfinite(ap) & (col("psfSnr", 0.0) > minSnr) & (col("apCoverage", 1.0) > 0.95)
    if "extended" in phot.colnames:
        ok &= ~np.asarray(phot["extended"], bool)
    med = float(np.median(ap[ok])) if ok.sum() >= 5 else np.nan
    fwhm = float(phot.meta.get("fwhmPx", np.nan))
    ratio = fwhm / fwhmVisit if fwhmVisit > 0 else np.nan
    why, score = [], 0.0
    if np.isfinite(med):
        score = abs(med) / maxApPsf
        if abs(med) > maxApPsf:
            why.append(f"ap - PSF {med:+.2f} mag")
    if np.isfinite(ratio) and ratio > 0:
        score = max(score, abs(np.log(ratio)) / np.log(maxFwhmRatio))
        if not (1 / maxFwhmRatio <= ratio <= maxFwhmRatio):
            why.append(f"FWHM {fwhm:.1f} px vs the visit's {fwhmVisit:.1f}")
    return bool(why), ", ".join(why), float(score)


def _psfNote(run, fromGrid):
    """One line on the tile's PSF: the check's chi2 and whether the tile refitted its PSF."""
    h = run.outerHistory
    if not fromGrid:
        return "own PIFF PSF" if len(h) > 1 else ""
    c1 = h[0].get("psfChi2", float("nan"))
    if len(h) == 1:
        if h[0].get("refitRejected"):
            return f"PSF chi2 {c1:.1f}, refit not better, grid PSF kept"
        return f"PSF chi2 {c1:.1f}, grid PSF kept"
    c2 = h[-1].get("psfChi2", float("nan"))
    return f"PSF chi2 {c1:.1f} -> {c2:.1f}, refitted"


def _localKernel(run, interior):
    """(x, y, kernel) of a sampled tile's own PIFF PSF at its centre, or None if it has none."""
    for h in run.outerHistory:
        p = h.get("psfRefitRaw")
        if p is not None:
            c = interior.getCenter()
            try:
                k = np.asarray(p.computeKernelImage(c).array, float)
            except Exception:
                return None
            return float(c.getX()), float(c.getY()), k / k.sum()
    return None


def _fitTileWorker(name):
    """Fit one tile in a forked worker: one BLAS thread, output to the tile's log file.

    Parameters
    ----------
    name : `str`
        Tile name.

    Returns
    -------
    result : `tuple`
        (name, ok, seconds, sources in the interior, error text).
    """
    import contextlib
    t0 = time.perf_counter()
    try:
        from threadpoolctl import threadpool_limits
        limit = threadpool_limits(1)        # the workers already use every core
    except Exception:
        limit = contextlib.nullcontext()
    log = os.path.join(_TILE["logDir"], f"{name}.log")
    try:
        with open(log, "w") as fh, contextlib.redirect_stdout(fh), contextlib.redirect_stderr(fh), limit:
            nIn = _fitTile(name)
        # ok: the note on the tile's PSF, else the error; and a sampled tile's local PSF
        return (name, nIn is not None, time.perf_counter() - t0, nIn,
                (_TILE.get("lastNote") or None) if nIn is not None else f"see {log}",
                _TILE.get("lastKernel"))
    except Exception as e:
        return name, False, time.perf_counter() - t0, None, f"{type(e).__name__}: {e}", None


def _detectorPlots(visitImage, outDir, session, visit, detector, repo, collection, instrument,
                   visitImageCollections):
    """Write the detector-level PSF plots (best effort: a failure is printed, not raised).

    ``session`` is the fit's session for ``psfSource='refit'`` (its PSF stars are shown), None
    for the visit PSF (whose stars come from the visit's source catalogue).
    """
    import matplotlib.pyplot as plt
    from .runPlots import saveDetectorPlots
    print(f"detector-level PSF plots -> {outDir}")
    try:
        catalog = None
        if session is None:
            try:
                catalog = _loadPsfStarCatalog(visit, detector, repo, collection, instrument,
                                              visitImageCollections)
            except Exception as e:
                print(f"    no PSF-star catalogue ({type(e).__name__}: {e}); plotting the kernel only")
        saveDetectorPlots(visitImage, outDir, catalog=catalog, session=session)
    except Exception as e:
        print(f"    detector-level PSF plots failed: {type(e).__name__}: {e}")
    plt.close("all")


# ---------------------------------------------------------------- stitching
def stitchTiles(outDir="detector_run", mosaicName="detector_mosaic.fits",
                catalogName="detector_catalog.fits", verbose=True, satCorrection=True,
                satCorrectionKw=None):
    """Assemble the tile files into full-detector images and one catalogue.

    Writes the mosaic (DATA, MODEL, RESIDUAL, RESIDUAL_SIGMA, VARIANCE, BAD and TILE extensions)
    and the catalogue (every source once, from the tile whose interior contains it) into
    ``outDir``.  Tile files from older versions without the residual images get them added
    (`addTileResiduals`).  The catalogue gets the Gaia-calibrated saturated-star correction
    (`saturation.applySaturationCorrection`: ``satRadius``, ``satCorr``, ``satCorrApplied``,
    ``psfMagCorr``; ``psfMag`` is not changed), and its curve is written to
    ``saturation_correction.csv``; stitching again recomputes both, without refitting.

    Parameters
    ----------
    outDir : `str`, optional
        Directory with the tile files.
    mosaicName : `str`, optional
        Mosaic file name.
    catalogName : `str`, optional
        Catalogue file name.
    verbose : `bool`, optional
        Print a summary.
    satCorrection : `bool`, optional
        Apply the saturated-star correction (False: the columns are still added, with no
        correction, and ``SATCORR`` says it was switched off).
    satCorrectionKw : `dict`, optional
        Keyword arguments of `saturation.applySaturationCorrection` (``minStars``, ``binPx``,
        ``minPerBin``, ``maxStep``, ``maxRadius``).

    Returns
    -------
    mosaic : `dict`
        ``data``, ``model``, ``resid``, ``residSigma``, ``var``, ``bad``, ``tile`` (tile index map, -1 = not
        fitted), ``x0``, ``y0``, ``tiles`` (names), ``interiors``, ``catalog``, ``warnings``
        (tiles whose PSF width or flux errors stand out, `tileWarnings`) and ``satCorrection``
        (the correction's summary, `saturation.applySaturationCorrection`).

    Raises
    ------
    FileNotFoundError
        Raised if ``outDir`` has no tile files.
    """
    from astropy.io import fits
    from astropy.table import Table, vstack
    files = sorted(glob.glob(os.path.join(outDir, f"{TILE_PREFIX}*.fits")))
    if not files:
        raise FileNotFoundError(f"no {TILE_PREFIX}*.fits in {outDir}")
    added = addTileResiduals(outDir)
    if added and verbose:
        print(f"added RESIDUAL / RESIDUAL_SIGMA to {len(added)} tile file(s) from an older version")
    heads = [fits.getheader(f, "DATA") for f in files]
    gx0 = min(h["IX0"] for h in heads)
    gy0 = min(h["IY0"] for h in heads)
    gx1 = max(h["IX1"] for h in heads)
    gy1 = max(h["IY1"] for h in heads)
    shape = (gy1 - gy0 + 1, gx1 - gx0 + 1)
    out = {k: np.full(shape, np.nan, np.float32) for k in ("data", "model", "var")}
    out["bad"] = np.zeros(shape, np.uint8)
    out["tile"] = np.full(shape, -1, np.int32)
    cats, names, interiors, fwhms = [], [], [], []
    for t, (f, h) in enumerate(zip(files, heads)):
        with fits.open(f) as hl:
            fx0, fy0 = h["X0"], h["Y0"]
            ix0, iy0, ix1, iy1 = h["IX0"], h["IY0"], h["IX1"], h["IY1"]
            src = (slice(iy0 - fy0, iy1 - fy0 + 1), slice(ix0 - fx0, ix1 - fx0 + 1))
            dst = (slice(iy0 - gy0, iy1 - gy0 + 1), slice(ix0 - gx0, ix1 - gx0 + 1))
            out["data"][dst] = hl["DATA"].data[src]
            out["model"][dst] = hl["MODEL"].data[src]
            out["var"][dst] = hl["VARIANCE"].data[src]
            out["bad"][dst] = hl["BAD"].data[src]
            out["tile"][dst] = t
            cat = Table(hl["CATALOG"].data)
            fwhms.append(float(hl["CATALOG"].header.get("FWHM", np.nan)))
        names.append(h.get("TILE", os.path.basename(f)))
        interiors.append((ix0, iy0, ix1, iy1))
        cats.append(cat[np.asarray(cat["owned"], bool)])
    out["resid"], out["residSigma"] = _residuals(out["data"], out["model"], out["var"],
                                                 out["bad"] | (out["tile"] < 0))
    catalog = vstack(cats, metadata_conflicts="silent") if cats else Table()
    if len(catalog):
        catalog["id"] = np.arange(len(catalog))
    satInfo = _saturationCorrection(catalog, out["bad"] | (out["tile"] < 0), gx0, gy0, outDir,
                                    satCorrection, satCorrectionKw, verbose)
    warn = tileWarnings(cats, fwhms, names)
    out.update(x0=gx0, y0=gy0, tiles=names, interiors=interiors, catalog=catalog, warnings=warn,
               satCorrection=satInfo)
    hdr = fits.Header()
    hdr["X0"], hdr["Y0"] = gx0, gy0
    hdr["NTILES"] = len(files)
    hdus = [fits.PrimaryHDU(header=hdr)]
    for nm, key in (("DATA", "data"), ("MODEL", "model"), ("RESIDUAL", "resid"),
                    ("RESIDUAL_SIGMA", "residSigma"), ("VARIANCE", "var"), ("BAD", "bad"),
                    ("TILE", "tile")):
        hdus.append(fits.ImageHDU(out[key], header=hdr, name=nm))
    fits.HDUList(hdus).writeto(os.path.join(outDir, mosaicName), overwrite=True)
    catalog.write(os.path.join(outDir, catalogName), overwrite=True)
    if verbose:
        nMissing = int((out["tile"] < 0).sum())
        print(f"stitched {len(files)} tile(s) -> {shape[1]} x {shape[0]} px mosaic, "
              f"{len(catalog)} sources"
              + (f"; {nMissing} px not covered by any finished tile" if nMissing else "")
              + f"\n  {os.path.join(outDir, mosaicName)}\n  {os.path.join(outDir, catalogName)}")
    if warn and verbose:
        print(f"WARNING: {len(warn)} tile(s) stand out -- check their logs (logs/<tile>.log):\n  "
              + "\n  ".join(warn))
    return out


def _saturationCorrection(catalog, bad, x0, y0, outDir, enabled, kw, verbose):
    """Run `saturation.applySaturationCorrection` for `stitchTiles`; never fails the stitch."""
    from .saturation import SAT_CORRECTION_FILE, applySaturationCorrection
    path = os.path.join(outDir, SAT_CORRECTION_FILE)
    if os.path.exists(path):
        os.remove(path)                       # a curve from an earlier stitch would be stale
    if not len(catalog):
        return None
    try:
        if enabled:
            info = applySaturationCorrection(catalog, bad, x0, y0, verbose=verbose, **(kw or {}))
        else:
            info = applySaturationCorrection(catalog, bad, x0, y0, verbose=False, minStars=np.inf)
            catalog.meta["SATCORR"] = "not applied: switched off"
            if verbose:
                print("saturated-star correction switched off")
    except Exception as e:                     # the stitch must not fail because of it
        print(f"saturated-star correction failed ({type(e).__name__}: {e}) -- psfMagCorr = psfMag")
        n = len(catalog)
        catalog["satRadius"] = np.full(n, np.nan)
        catalog["satCorr"] = np.zeros(n)
        catalog["satCorrApplied"] = np.zeros(n, bool)
        catalog["psfMagCorr"] = np.asarray(catalog["psfMag"], float)
        catalog["psfMagCorrErr"] = (np.asarray(catalog["psfMagErr"], float) if "psfMagErr" in catalog.colnames
                                    else np.full(n, np.nan))
        catalog.meta["SATCORR"] = f"not applied: failed ({type(e).__name__})"
        return None
    if info["applied"]:
        with open(path, "w") as fh:
            fh.write("# saturated-star correction of this detector: "
                     "psfMagCorr = psfMag - deltaMag(satRadius), interpolated between bins; "
                     f"colour term on {info['fitMag'][0]:.2f} < psfMag < {info['fitMag'][1]:.2f}\n"
                     f"scatterMag = corrected stars' own scatter around Gaia (beyond the "
                     f"unsaturated stars' {info['floor']:.4f}), added to psfMagErr in psfMagCorrErr\n"
                     "radiusPx,deltaMag,errMag,nStars,rLo,rHi,scatterMag\n")
            scat = info.get("scatters", [])
            for i, (c, m, e, k, (lo, hi)) in enumerate(zip(info["centres"], info["medians"],
                                                           info["errors"], info["counts"],
                                                           info["edges"])):
                sc = scat[i] if i < len(scat) else np.nan
                fh.write(f"{c:.3f},{m:.5f},{e:.5f},{k},{lo:.2f},{hi:.2f},{sc:.5f}\n")
    return info


def loadMosaic(outDir="detector_run", mosaicName="detector_mosaic.fits",
               catalogName="detector_catalog.fits"):
    """Read the files written by `stitchTiles`.

    Parameters
    ----------
    outDir : `str`, optional
        Directory.
    mosaicName : `str`, optional
        Mosaic file name.
    catalogName : `str`, optional
        Catalogue file name.

    Returns
    -------
    mosaic : `dict`
        As returned by `stitchTiles` (without ``tiles`` and ``interiors``).
    """
    from astropy.io import fits
    from astropy.table import Table
    with fits.open(os.path.join(outDir, mosaicName)) as hl:
        out = dict(data=hl["DATA"].data, model=hl["MODEL"].data, resid=hl["RESIDUAL"].data,
                   var=hl["VARIANCE"].data, bad=hl["BAD"].data, tile=hl["TILE"].data,
                   x0=hl[0].header["X0"], y0=hl[0].header["Y0"])
        if "RESIDUAL_SIGMA" in hl:
            out["residSigma"] = hl["RESIDUAL_SIGMA"].data
        else:                                               # mosaics from older versions
            out["residSigma"] = _residuals(out["data"], out["model"], out["var"],
                                           out["bad"] | (out["tile"] < 0))[1]
    p = os.path.join(outDir, catalogName)
    out["catalog"] = Table.read(p) if os.path.exists(p) else None
    return out


def loadTile(path):
    """Read one tile file written by `saveTileProducts`.

    Parameters
    ----------
    path : `str`
        The ``tile_<name>.fits`` file.

    Returns
    -------
    tile : `dict`
        In the form of `loadMosaic`'s result over the tile's fit box (``data``, ``model``,
        ``resid``, ``residSigma``, ``var``, ``bad``, ``tile``, ``x0``, ``y0``, ``catalog``), plus ``name`` and
        ``interiors`` (the tile's interior as one (x0, y0, x1, y1) tuple, inclusive).
    """
    from astropy.io import fits
    from astropy.table import Table
    with fits.open(path) as hl:
        h = hl[0].header
        data = hl["DATA"].data.astype(float)
        model = hl["MODEL"].data.astype(float)
        var = hl["VARIANCE"].data.astype(float)
        out = dict(data=data, model=model, resid=data - model, var=var,
                   residSigma=_residuals(data, model, var, hl["BAD"].data)[1].astype(float),
                   bad=hl["BAD"].data, tile=np.zeros(data.shape, np.int32), x0=h["X0"], y0=h["Y0"],
                   name=h.get("TILE", os.path.basename(path)),
                   interiors=[(h["IX0"], h["IY0"], h["IX1"], h["IY1"])])
    out["catalog"] = Table.read(path, hdu="CATALOG")
    return out


def plotTile(tile, zClip=5.0, grayscale=False, sources=True, figsize=(24, 6.5), out=None):
    """Plot data | model | residual | residual/sigma of one tile over its whole fit box.

    The tile's interior (the part kept in the mosaic) is outlined; outside it is the padding,
    fitted only so that sources near the edge have their neighbours.

    Parameters
    ----------
    tile : `dict` or `str`
        Output of `loadTile`, or the tile file.
    zClip : `float`, optional
        Colour range of residual/sigma.
    grayscale : `bool`, optional
        Residual panels in greyscale.
    sources : `bool`, optional
        Circle the tile catalogue's sources.
    figsize : `tuple` [`float`, `float`], optional
        Figure size [inches].
    out : `str`, optional
        Also save the figure to this file.

    Returns
    -------
    result : `dict`
        As `plotDetector`'s.
    """
    if isinstance(tile, str):
        tile = loadTile(tile)
    return plotDetector(tile, binning=1, showTiles=True, zClip=zClip, grayscale=grayscale,
                        figsize=figsize, sources=sources, out=out)


# ---------------------------------------------------------------- plotting
def _block(a, b, func=np.nanmean):
    """Reduce an image by b x b blocks (edges trimmed), for display."""
    if b <= 1:
        return a
    ny, nx = (a.shape[0] // b) * b, (a.shape[1] // b) * b
    return func(a[:ny, :nx].reshape(ny // b, b, nx // b, b), axis=(1, 3))


def plotDetector(mosaic, view=None, binning=None, showTiles=True, zClip=5.0, grayscale=False,
                 figsize=(26, 7.5), sources=False, out=None):
    """Plot data | model | residual | residual/sigma of a stitched detector or a zoom.

    Parameters
    ----------
    mosaic : `dict` or `str`
        Output of `stitchTiles` / `loadMosaic`, or the directory to load.
    view : `tuple` [`float`, `float`, `float`, `float`], optional
        (xmin, xmax, ymin, ymax) zoom in detector pixels.
    binning : `int`, optional
        Display block size (default: about 1000 px across the view); residual/sigma is binned as
        sum / sqrt(n) so its noise stays 1.
    showTiles : `bool`, optional
        Draw the tile boundaries.
    zClip : `float`, optional
        Colour range of residual/sigma.
    grayscale : `bool`, optional
        Residual panels in greyscale.
    figsize : `tuple` [`float`, `float`], optional
        Figure size [inches].
    sources : `bool`, optional
        Circle the catalogue's sources (for zooms).
    out : `str`, optional
        Also save the figure to this file.

    Returns
    -------
    result : `dict`
        ``residualSigma`` (robust sigma of residual/sigma over the view) and ``binning``.
    """
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from astropy.visualization import simple_norm
    if isinstance(mosaic, str):
        mosaic = loadMosaic(mosaic)
    gx0, gy0 = mosaic["x0"], mosaic["y0"]
    ny, nx = mosaic["data"].shape
    if view is None:
        view = (gx0, gx0 + nx - 1, gy0, gy0 + ny - 1)
    xa, xb = max(int(view[0]) - gx0, 0), min(int(view[1]) - gx0 + 1, nx)
    ya, yb = max(int(view[2]) - gy0, 0), min(int(view[3]) - gy0 + 1, ny)
    sl = (slice(ya, yb), slice(xa, xb))
    b = binning or max(1, int(round(max(xb - xa, yb - ya) / 1000)))
    bad = (mosaic["bad"][sl] > 0) | (mosaic["tile"][sl] < 0) | ~np.isfinite(mosaic["data"][sl])
    d = np.where(bad, np.nan, mosaic["data"][sl])
    m = np.where(bad, np.nan, mosaic["model"][sl])
    r = d - m
    v = np.where(bad | ~(mosaic["var"][sl] > 0), np.nan, mosaic["var"][sl])
    z = r / np.sqrt(v)
    good = np.isfinite(z)
    zs = np.where(good, z, 0.0)
    nb = _block(good.astype(float), b, np.sum)
    zb = np.where(nb > 0, _block(zs, b, np.sum) / np.sqrt(np.maximum(nb, 1)), np.nan) if b > 1 else z
    db, mb, rb = _block(d, b), _block(m, b), _block(r, b)
    badb = _block(bad.astype(float), b) > 0.5
    ext = (gx0 + xa - .5, gx0 + xa + db.shape[1] * b - .5,
           gy0 + ya - .5, gy0 + ya + db.shape[0] * b - .5)
    fin = db[np.isfinite(db)]
    norm = simple_norm(fin, vmin=np.nanpercentile(fin, 1), vmax=np.nanpercentile(fin, 99.5),
                       stretch="asinh") if fin.size else None
    rs = np.nanpercentile(np.abs(rb), 99) if np.isfinite(rb).any() else 1.0
    zg = z[good]
    q1, q3 = (np.percentile(zg, [25, 75]) if zg.size else (np.nan, np.nan))
    sig = (q3 - q1) / 1.349
    cmRes = plt.get_cmap("gray" if grayscale else "RdBu_r")
    panels = [(f"data (fitted image){', binned %dx%d' % (b, b) if b > 1 else ''}", db,
               dict(cmap="viridis", norm=norm)),
              ("model", mb, dict(cmap="viridis", norm=norm)),
              ("residual = data − model", rb, dict(cmap=cmRes, vmin=-rs, vmax=rs)),
              (f"residual / σ  (robust σ {sig:.3f} per px)", zb,
               dict(cmap=cmRes, vmin=-zClip, vmax=zClip))]
    fig, axes = plt.subplots(1, 4, figsize=figsize, sharex=True, sharey=True)
    for ax, (ttl, img, kw) in zip(axes, panels):
        im = ax.imshow(img, origin="lower", extent=ext, interpolation="nearest", **kw)
        plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        if badb.any():
            ax.imshow(np.ma.masked_where(~badb, np.ones(badb.shape)), origin="lower", extent=ext,
                      cmap=ListedColormap(["#ff00ff"]), interpolation="nearest")
        if showTiles and "interiors" in mosaic:
            for ix0, iy0, ix1, iy1 in mosaic["interiors"]:
                ax.add_patch(plt.Rectangle((ix0 - .5, iy0 - .5), ix1 - ix0 + 1, iy1 - iy0 + 1,
                                           fill=False, ec="w" if ax in axes[:2] else "k", lw=0.4,
                                           alpha=0.5))
        if sources and mosaic.get("catalog") is not None and len(mosaic["catalog"]):
            c = mosaic["catalog"]
            ax.scatter(c["x"], c["y"], s=12, facecolors="none",
                       edgecolors="w" if ax in axes[:2] else "k", linewidths=0.4)
        ax.set_title(ttl, fontsize=11)
        ax.set_xlabel("x [px]")
    axes[0].set_ylabel("y [px]")
    axes[0].set_xlim(view[0] - .5, view[1] + .5)
    axes[0].set_ylim(view[2] - .5, view[3] + .5)
    nSrc = len(mosaic["catalog"]) if mosaic.get("catalog") is not None else 0
    what = f"tile {mosaic['name']}" if "name" in mosaic else "stitched detector"
    fig.suptitle(f"{what}: {nSrc} sources; magenta = bad / not fitted"
                 + ("; lines = tile interiors" if showTiles else ""), fontsize=11)
    plt.tight_layout()
    if out:
        fig.savefig(out, dpi=130, bbox_inches="tight")
    plt.show()
    return dict(residualSigma=float(sig), binning=b)


# old snake_case names still work (with a FutureWarning)
from ._compat import moduleGetattr  # noqa: E402
__getattr__ = moduleGetattr(globals())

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

"""Tests of the Gaia-calibrated saturated-star correction (lsst.meas.crowd.saturation)."""

import os
import unittest

import numpy as np
from astropy.table import Table

import lsstStubs

lsstStubs.install()

from lsst.meas.crowd import saturation as sat  # noqa: E402

COLOUR = (0.02, -0.1, 0.3, -0.5)          # r - G against BP - RP


def _disk(mask, x, y, r):
    x0, y0 = max(int(x - r) - 1, 0), max(int(y - r) - 1, 0)
    x1, y1 = min(int(x + r) + 2, mask.shape[1]), min(int(y + r) + 2, mask.shape[0])
    yy, xx = np.mgrid[y0:y1, x0:x1]
    mask[y0:y1, x0:x1][np.hypot(xx - x, yy - y) <= r] = 1


def _truth(r):
    """The error of a saturated star whose usable pixels start at r (like det 116)."""
    return np.where(r < 12, 0.2 + 0.05 * (r - 6), -0.2)


def _catalogue(nSat=500, nFaint=400, seed=0, size=2000, satNoise=0.0, blendFrac=0.0):
    """Faint unsaturated Gaia stars plus saturated ones on masked disks of known radius."""
    rng = np.random.default_rng(seed)
    bad = np.zeros((size, size), np.uint8)
    # saturated stars on a grid (no two disks touch)
    g = np.arange(40, size - 40, 60)
    gx, gy = np.meshgrid(g, g)
    xs, ys = gx.ravel()[:nSat] + 0.3, gy.ravel()[:nSat] - 0.2
    rad = rng.uniform(5.0, 14.0, nSat)
    for x, y, r in zip(xs, ys, rad):
        _disk(bad, x, y, r)
    xf = rng.uniform(0, size, nFaint)
    yf = rng.uniform(0, size, nFaint)
    G = np.concatenate([rng.uniform(13, 16, nSat), rng.uniform(16.5, 19.5, nFaint)])
    bprp = rng.uniform(0.5, 2.5, nSat + nFaint)
    noise = rng.normal(0, 0.02, nSat + nFaint)
    mag = G + np.polyval(COLOUR, bprp) + noise
    mag[:nSat] += _truth(rad) + rng.normal(0, 1, nSat) * satNoise
    blend = np.r_[np.zeros(nSat, bool), rng.random(nFaint) < blendFrac]
    mag[blend] -= rng.uniform(0.02, 0.3, blend.sum())          # crowding: one-sided, too bright
    t = Table()
    t["x"], t["y"] = np.concatenate([xs, xf]), np.concatenate([ys, yf])
    t["psfMag"] = mag
    t["psfSnr"] = np.full(len(t), 200.0)
    t["psfMagErr"] = np.full(len(t), 0.005)
    t["bcNSatCore"] = np.r_[np.full(nSat, 9), np.zeros(nFaint, int)]
    t["gaiaMatch"] = np.ones(len(t), bool)
    t["gaiaG"], t["gaiaBpRp"] = G, bprp
    t["extended"] = np.zeros(len(t), bool)
    return t, bad, rad


class ExcludedRadiusTestCase(unittest.TestCase):
    """`excludedRadius`: where a star's usable pixels start, ignoring trails and neighbours."""

    def testDisk(self):
        bad = np.zeros((101, 101), np.uint8)
        for r in (3.0, 6.0, 10.0):
            bad[:] = 0
            _disk(bad, 50, 50, r)
            self.assertAlmostEqual(sat.excludedRadius(bad, [50.2], [49.8])[0], r + 0.5, delta=0.75)

    def testTrailAndNeighbourIgnored(self):
        bad = np.zeros((121, 121), np.uint8)
        _disk(bad, 60, 60, 6)
        alone = sat.excludedRadius(bad, [60], [60])[0]
        bad[:, 59:62] = 1                         # a bleed trail along the column
        _disk(bad, 72, 60, 4)                     # a saturated neighbour touching it
        self.assertAlmostEqual(sat.excludedRadius(bad, [60], [60])[0], alone, delta=0.5)

    def testUnmaskedCentreAndOffset(self):
        bad = np.zeros((50, 50), np.uint8)
        _disk(bad, 20, 30, 5)
        self.assertEqual(sat.excludedRadius(bad, [5], [5])[0], 0.0)
        # the same disk, with the mask's origin at (1000, 2000)
        self.assertAlmostEqual(sat.excludedRadius(bad, [1020], [2030], x0=1000, y0=2000)[0],
                               sat.excludedRadius(bad, [20], [30])[0])



class PredictorTestCase(unittest.TestCase):
    """The other measures of how saturated a star is (`satPredictor`)."""

    def testMaskedAreaRadius(self):
        bad = np.zeros((100, 100), np.uint8)
        _disk(bad, 40.3, 50.2, 6.0)
        r = sat.maskedAreaRadius(bad, [40.3, 80.0], [50.2, 80.0])
        self.assertAlmostEqual(r[0], 6.0, delta=0.3)
        self.assertEqual(r[1], 0.0)                                  # nothing masked nearby
        bad[50:53, 40:95] = 1                                        # a bleed trail
        self.assertGreater(sat.maskedAreaRadius(bad, [40.3], [50.2])[0], 7.0)      # was 6
        self.assertAlmostEqual(sat.excludedRadius(bad, [40.3], [50.2])[0], 6.5, delta=0.6)  # ignores it
        self.assertLess(sat.excludedRadius(bad, [40.3], [50.2], percentile=25)[0],
                        sat.excludedRadius(bad, [40.3], [50.2], percentile=75)[0] + 1e-9)

    def testSatPredictor(self):
        t, bad, rad = _catalogue(nSat=20, nFaint=10)
        r = sat.satPredictor(t, bad, "radius")
        np.testing.assert_allclose(r[:20], rad, atol=0.6)
        self.assertTrue(np.isnan(r[20:]).all())                      # unsaturated: NaN
        np.testing.assert_allclose(sat.satPredictor(t, bad, "areaRadius")[:20], rad, atol=0.6)
        np.testing.assert_array_equal(sat.satPredictor(t, bad, "psfMag")[:20], np.asarray(t["psfMag"])[:20])
        with self.assertRaises(ValueError):
            sat.satPredictor(t, bad, "colour")

    def testComparePredictors(self):
        """The fake error depends on the radius only: radius wins, the magnitude does not help."""
        t, bad, _ = _catalogue()
        rows = {r_["predictor"]: r_ for r_ in sat.comparePredictors(t, bad)}
        self.assertEqual(set(rows), set(sat.PREDICTORS))
        self.assertGreater(rows["radius"]["coverage"], 0.6)
        self.assertLess(abs(rows["radius"]["median"]), 0.02)
        self.assertLess(rows["radius"]["scatter"], 0.05)
        self.assertLess(rows["areaRadius"]["scatter"], 0.05)          # disks: the same thing
        self.assertGreater(rows["psfMag"]["scatter"], 2 * rows["radius"]["scatter"])

    def testPredictorOption(self):
        t, bad, _ = _catalogue()
        info = sat.applySaturationCorrection(t, bad, verbose=False, predictor="areaRadius")
        self.assertTrue(info["applied"])
        self.assertEqual(t.meta["SATPRED"], "areaRadius")
        d, _ = sat.gaiaColourResiduals(t, magColumn="psfMagCorr")
        on = np.asarray(t["satCorrApplied"]) & ~np.asarray(t["satCorrExtrap"])
        self.assertLess(abs(np.median(d[on])), 0.03)


class CurveTestCase(unittest.TestCase):
    """`correctionCurve`: adaptive bins, gaps and jumps; `gaiaColourResiduals`."""

    def testCurveStopsAtTheJump(self):
        rng = np.random.default_rng(1)
        r = rng.uniform(5, 15, 3000)
        c, m, n, e, edges = sat.correctionCurve(r, _truth(r) + rng.normal(0, 0.02, r.size))
        self.assertLessEqual(edges[-1, 1], 12.0)            # ends before the jump at 12 px
        self.assertGreater(c[-1], 11.0)
        np.testing.assert_allclose(m, _truth(c), atol=0.03)
        self.assertTrue(np.all(n >= 8))
        self.assertTrue(np.all(edges[1:, 0] == edges[:-1, 1]))   # contiguous bins

    def testBinWidthFollowsTheData(self):
        """Narrow bins for many stars, wide ones for few or noisy stars; always the precision asked."""
        rng = np.random.default_rng(2)

        def widths(nStars, scatter):
            r = np.round(rng.uniform(5.5, 11.5, nStars) * 4) / 4
            d = 0.3 + 0.03 * r + rng.normal(0, scatter, nStars)
            out = sat.correctionCurve(r, d)
            target = 0.2 * np.median(np.abs(d))                # the automatic precision
            self.assertGreaterEqual(np.mean(out[3] <= target + 1e-12), 0.75)   # most bins reach it
            return np.diff(out[4], axis=1).ravel(), out[3]

        dense, eDense = widths(3000, 0.1)       # 250 stars per 0.5 px cell
        sparse, eSparse = widths(60, 0.1)       # 5 per cell: fewer than a bin needs
        noisy, eNoisy = widths(200, 0.5)        # 17 per cell, but ~30 needed at this scatter
        self.assertEqual(np.median(dense), 0.5)
        self.assertGreater(np.median(sparse), np.median(dense))
        self.assertGreater(np.median(noisy), np.median(dense))
        # an explicit target is met (but by the last bin, which runs out of stars and is kept)
        r = rng.uniform(5.5, 11.5, 2000)
        out = sat.correctionCurve(r, rng.normal(0.3, 0.2, r.size), targetErr=0.02)
        self.assertTrue(np.all(out[3][:-1] <= 0.02))
        self.assertLess(out[3][-1], 0.03)

    def testSmoothRiseIsNotAJump(self):
        """A steep but smooth rise, measured very precisely, is followed to the end."""
        rng = np.random.default_rng(3)
        r = rng.uniform(5.5, 11.5, 4000)
        c, m, _, _, edges = sat.correctionCurve(r, 0.1 + 0.4 * np.clip(r - 8, 0, None)
                                                + rng.normal(0, 0.03, r.size))
        self.assertGreaterEqual(edges[-1, 1], 11.0)
        self.assertLessEqual(edges[0, 0], 6.0)

    def testFewNoisyStarsAndAJump(self):
        """Sparse, noisy stars (like det 116 g): the curve is followed, never across the jump."""
        past = short = 0
        for seed in range(40):
            rng = np.random.default_rng(seed)
            r = np.round(rng.uniform(5.5, 14.0, 160) * 4) / 4
            c, m, n, e, edges = sat.correctionCurve(r, _truth(r) + rng.normal(0, 0.15, r.size))
            short += len(c) < 2 or edges[-1, 1] < 10.0
            past += np.any((edges[:, 0] < 12.0) & (edges[:, 1] > 12.5))   # a bin across the jump
        self.assertLessEqual(short, 2)
        self.assertEqual(past, 0)

    def testOddFirstBinDropped(self):
        rng = np.random.default_rng(4)
        r = np.r_[np.full(12, 5.75), rng.uniform(6.5, 11.5, 600)]
        d = np.r_[np.full(12, -0.5), np.full(600, 0.4)] + rng.normal(0, 0.02, 612)
        c, m, _, _, _ = sat.correctionCurve(r, d)
        self.assertGreater(c[0], 6.0)
        np.testing.assert_allclose(m, 0.4, atol=0.02)

    def testLimits(self):
        r = np.repeat(np.arange(5.25, 9, 0.5), 20)
        c = sat.correctionCurve(r, np.zeros(r.size), maxRadius=7.0)[0]
        self.assertLessEqual(c.max(), 7.0)
        # a gap after two bins ends the curve ...
        r2 = np.repeat([5.25, 5.75, 9.25, 9.75], 20)
        out = sat.correctionCurve(r2, np.zeros(r2.size), maxBinPx=1.0)
        np.testing.assert_allclose(out[0], [5.25, 5.75])
        # ... a lone bin before a gap is dropped
        r3 = np.repeat([5.25, 9.25, 9.75], 20)
        out = sat.correctionCurve(r3, np.zeros(r3.size), maxBinPx=1.0)
        np.testing.assert_allclose(out[0], [9.25, 9.75])
        # stars whose centre is not masked (radius 0) are left out
        r4 = np.r_[np.zeros(35), np.repeat([5.75, 6.25, 6.75], 20)]
        c, m, _, _, _ = sat.correctionCurve(r4, np.r_[np.full(35, -0.1), np.full(60, 0.2)])
        self.assertGreaterEqual(c.min(), 5.5)
        np.testing.assert_allclose(m, 0.2)
        c, m, n, e, edges = sat.correctionCurve([5.0, 6.0], [0.1, 0.2])   # too few stars
        self.assertEqual((len(c), len(m), len(n), len(e), len(edges)), (0, 0, 0, 0, 0))

    def testColourResiduals(self):
        t, _, _ = _catalogue()
        d, coef = sat.gaiaColourResiduals(t)
        faint = np.asarray(t["bcNSatCore"]) == 0
        self.assertLess(abs(np.median(d[faint])), 0.01)     # the colour term is taken out
        self.assertLess(np.std(d[faint]), 0.03)
        self.assertIsNotNone(coef)
        d, coef = sat.gaiaColourResiduals(t[:10])
        self.assertIsNone(coef)
        self.assertTrue(np.all(np.isnan(d)))
        # the fit range starts 1 mag below this catalogue's saturation level: the faintest
        # magnitude at which half the stars are saturated ...
        _, _, rng_ = sat.gaiaColourResiduals(t, returnRange=True)
        s = np.asarray(t["bcNSatCore"]) > 0
        mag = np.asarray(t["psfMag"])
        level = rng_[0] - 1.0
        self.assertGreaterEqual(s[(mag >= level - 0.25) & (mag < level)].mean(), 0.5)
        self.assertLess(np.mean(s[mag >= level]), 0.5)
        self.assertGreaterEqual(rng_[1] - rng_[0], 2.5 - 1e-9)
        # ... which a few faint stars with a saturated pixel do not drag fainter
        t2 = t.copy()
        faint = np.flatnonzero(~s & (mag > 18.5))[:10]
        t2["bcNSatCore"][faint] = 1
        self.assertAlmostEqual(sat.gaiaColourResiduals(t2, returnRange=True)[2][0], rng_[0])
        self.assertEqual(sat.gaiaColourResiduals(t, fitMag=(17, 19), returnRange=True)[2], (17.0, 19.0))


class ApplyTestCase(unittest.TestCase):
    """`applySaturationCorrection` recovers a known radius-dependent error, and only that."""

    def testRecoversTheError(self):
        t, bad, rad = _catalogue()
        before = np.asarray(t["psfMag"]).copy()
        info = sat.applySaturationCorrection(t, bad, verbose=False)
        self.assertTrue(info["applied"])
        np.testing.assert_array_equal(np.asarray(t["psfMag"]), before)     # psfMag untouched
        on = np.asarray(t["satCorrApplied"])
        nSat = len(rad)
        self.assertGreater(on[:nSat].sum(), 0.6 * nSat)
        self.assertFalse(on[nSat:].any())                                 # unsaturated: never
        d, _ = sat.gaiaColourResiduals(t, magColumn="psfMagCorr")
        self.assertLess(abs(np.median(d[:nSat][on[:nSat]])), 0.03)        # was +0.2 .. +0.5
        self.assertLess(abs(info["after"]), 0.03)
        self.assertGreater(info["before"], 0.2)
        # stars beyond the jump at 12 px are not corrected (flagged, with a large error)
        ext = np.asarray(t["satCorrExtrap"])
        beyond = np.r_[rad > 12.6, np.zeros(len(t) - nSat, bool)]
        self.assertTrue(ext[beyond].all())
        np.testing.assert_array_equal(np.asarray(t["psfMagCorr"])[beyond], before[beyond])
        self.assertTrue((np.asarray(t["psfMagCorrErr"])[beyond] > 0.2).all())
        np.testing.assert_array_equal(np.asarray(t["psfMagCorr"])[~on], before[~on])
        self.assertEqual(t.meta["SATCORR"], "applied")
        self.assertEqual(t.meta["SATNAPP"] + t.meta["SATNXTR"], int(on.sum()))
        self.assertLessEqual(t.meta["SATRMAX"], 12.5)

    def testCorrectedError(self):
        """psfMagCorrErr: psfMagErr (+) the corrected stars' own scatter beyond Gaia's."""
        t, bad, _ = _catalogue(satNoise=0.10)
        info = sat.applySaturationCorrection(t, bad, verbose=False)
        on = np.asarray(t["satCorrApplied"])
        err = np.asarray(t["psfMagCorrErr"])
        np.testing.assert_allclose(err[~on], np.asarray(t["psfMagErr"])[~on])      # untouched
        own = np.sqrt(err[on] ** 2 - 0.005 ** 2)
        self.assertAlmostEqual(np.median(own), 0.10, delta=0.02)          # 0.02 Gaia noise taken out
        self.assertAlmostEqual(info["floor"], 0.02, delta=0.004)
        self.assertAlmostEqual(t.meta["SATSCAT"], 0.10, delta=0.02)
        t, bad, _ = _catalogue()                                          # no extra scatter
        sat.applySaturationCorrection(t, bad, verbose=False)
        on = np.asarray(t["satCorrApplied"])
        self.assertLess(np.median(np.asarray(t["psfMagCorrErr"])[on]), 0.02)

    def testMedianScaleWithBlends(self):
        """A one-sided blend tail in the unsaturated stars does not shift the saturated stars' scale."""
        t, bad, rad = _catalogue(blendFrac=0.4, nFaint=1500)
        sat.applySaturationCorrection(t, bad, verbose=False)
        d, _ = sat.gaiaColourResiduals(t, magColumn="psfMagCorr")
        on = np.asarray(t["satCorrApplied"])
        unsat = np.asarray(t["bcNSatCore"]) == 0
        self.assertLess(abs(np.median(d[unsat])), 0.004)                   # zero on the median (was 0.011)
        self.assertLess(abs(np.median(d[:len(rad)][on[:len(rad)]]) - np.median(d[unsat])), 0.02)

    def testExtrapolation(self):
        """Stars outside the curve: its nearest end, flagged, with a larger error; or left alone."""
        t, bad, rad = _catalogue()
        info = sat.applySaturationCorrection(t, bad, verbose=False, curveKw=dict(minRadius=7.0))
        low = np.asarray(t["satRadius"]) < info["edges"][0, 0]       # below the curve (NaN: False)
        self.assertGreater(low.sum(), 20)
        ext = np.asarray(t["satCorrExtrap"])
        self.assertTrue(ext[low].all())
        np.testing.assert_allclose(np.asarray(t["satCorr"])[low], info["medians"][0])
        m_ = info["medians"]
        spread = 1.4826 * np.median(np.abs(m_ - np.median(m_)))
        err = np.asarray(t["psfMagCorrErr"])
        self.assertTrue(np.all(err[low] >= np.hypot(0.005, spread) - 1e-9))   # the curve's spread added
        self.assertEqual(info["nExtrap"], int(ext.sum()))
        self.assertFalse(ext[len(rad):].any())                          # unsaturated: never
        t2, bad2, _ = _catalogue()
        info2 = sat.applySaturationCorrection(t2, bad2, verbose=False, curveKw=dict(minRadius=7.0),
                                              extrapolate=False)
        low = np.asarray(t2["satRadius"]) < info2["edges"][0, 0]
        self.assertEqual(info2["nExtrap"], 0)
        self.assertFalse(np.asarray(t2["satCorrApplied"])[low].any())
        np.testing.assert_array_equal(np.asarray(t2["psfMagCorr"])[low], np.asarray(t2["psfMag"])[low])

    def testNeighboursSaturatedPixels(self):
        """Faint stars on a bright neighbour's masked core are flagged, not corrected."""
        from astropy.table import vstack
        t, bad, rad = _catalogue()
        nb = t[:40].copy()                                  # 40 faint stars 2 px from saturated stars
        nb["x"] = np.asarray(nb["x"]) + 2.0
        nb["gaiaG"] = np.linspace(17.5, 19.5, 40)
        nb["psfMag"] = np.asarray(nb["gaiaG"]) + np.polyval(COLOUR, np.asarray(nb["gaiaBpRp"]))
        nb["bcNSatCore"] = 3
        t2 = vstack([t, nb])
        info = sat.applySaturationCorrection(t2, bad, verbose=False)
        own = np.asarray(t2["satNotOwn"])
        self.assertTrue(own[len(t):].all())
        self.assertFalse(own[:len(rad)].any())               # the real saturated stars are not
        self.assertEqual(info["nNotOwn"], 40)
        np.testing.assert_array_equal(np.asarray(t2["psfMagCorr"])[len(t):], np.asarray(nb["psfMag"]))
        np.testing.assert_array_equal(np.asarray(t2["psfMagCorrErr"])[len(t):], np.asarray(nb["psfMagErr"]))
        self.assertLess(abs(info["after"]), 0.03)
        t3 = vstack([t, nb])
        sat.applySaturationCorrection(t3, bad, verbose=False, ownSatMargin=None)
        self.assertFalse(np.asarray(t3["satNotOwn"]).any())
        self.assertTrue(np.asarray(t3["satCorrApplied"])[len(t):].any())   # without it: corrected

    def testCorrectionFile(self):
        """saturation_correction.csv reads back as a plain CSV (all header lines commented)."""
        import tempfile
        from astropy.table import Table
        t, bad, _ = _catalogue(satNoise=0.10)
        info = sat.applySaturationCorrection(t, bad, verbose=False)
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, sat.SAT_CORRECTION_FILE)
            sat.writeCorrectionFile(path, info)
            c = Table.read(path, format="ascii.csv", comment="#")
        self.assertEqual(c.colnames, ["radiusPx", "deltaMag", "errMag", "nStars", "rLo", "rHi", "scatterMag"])
        self.assertEqual(len(c), len(info["centres"]))
        np.testing.assert_allclose(c["deltaMag"], info["medians"], atol=1e-5)

    def testSmoothScatter(self):
        """A straight line through the bins' scatter, clipped to their range; few bins: the total."""
        c = np.array([5.0, 6.0, 7.0, 8.0, 9.0])
        f = sat.smoothScatter(c, 0.05 + 0.01 * (c - 5) + np.array([0.01, -0.01, 0.01, -0.01, 0.0]),
                              np.full(5, 50), 0.2)
        np.testing.assert_allclose(f(c), 0.05 + 0.01 * (c - 5), atol=0.006)
        self.assertAlmostEqual(float(f(2.0)), float(f(5.0)))            # constant beyond the ends
        self.assertTrue(np.all(np.diff(f(np.linspace(5, 9, 50))) >= 0))  # no bands: smooth
        np.testing.assert_array_equal(sat.smoothScatter(c[:2], [0.1, 0.2], [9, 9], 0.3)(c), 0.3)

    def testCorrectedErrorIsSmooth(self):
        """psfMagCorrErr of corrected stars is one smooth function of psfMagCorr (no dashes)."""
        t, bad, rad = _catalogue(satNoise=0.10)
        sat.applySaturationCorrection(t, bad, verbose=False)
        on = np.asarray(t["satCorrApplied"]) & ~np.asarray(t["satCorrExtrap"])
        mc = np.asarray(t["psfMagCorr"])[on]
        own = np.sqrt(np.asarray(t["psfMagCorrErr"])[on] ** 2 - 0.005 ** 2)
        o = np.argsort(mc)
        d = np.diff(own[o])
        self.assertTrue(np.all(d >= -1e-9) or np.all(d <= 1e-9))         # monotonic in magnitude
        self.assertAlmostEqual(np.median(own), 0.10, delta=0.02)

    def testMagnitudeScatter(self):
        """A line through the groups' scatter; grows beyond the brightest; few stars: the total."""
        rng = np.random.default_rng(3)
        m = rng.uniform(12, 15, 4000)
        sig = 0.05 + 0.05 * (15 - m)                                    # brighter: worse
        f = sat.magnitudeScatter(m, rng.normal(0, sig), floor=0.0)
        np.testing.assert_allclose(f(np.array([12.5, 13.5, 14.5])), [0.175, 0.125, 0.075], atol=0.015)
        self.assertGreater(float(f(10.0)), float(f(12.2)))                  # beyond: keeps growing
        self.assertAlmostEqual(float(f(17.0)), float(f(14.9)), delta=0.01)  # fainter: held
        self.assertLessEqual(float(f(-50.0)), 1.0)
        np.testing.assert_array_equal(sat.magnitudeScatter(m[:30], m[:30] * 0, total=0.3)(m[:5]), 0.3)

    def testCorrectionScatter(self):
        r = np.r_[np.full(50, 5.5), np.full(50, 8.5), np.full(3, 11.5)]
        d = np.r_[np.random.default_rng(1).normal(0, 0.05, 50), np.random.default_rng(2).normal(0, 0.2, 50),
                  [0.0, 1.0, -1.0]]
        sc, tot = sat.correctionScatter(r, d, np.array([[5, 6], [8, 9], [11, 12]]), floor=0.0)
        self.assertAlmostEqual(sc[0], 0.05, delta=0.015)
        self.assertAlmostEqual(sc[1], 0.2, delta=0.05)
        self.assertEqual(sc[2], tot)                       # too few stars: the overall value
        sc2, _ = sat.correctionScatter(r, d, np.array([[5, 6]]), floor=0.1)
        self.assertEqual(sc2[0], 0.0)                      # below the floor

    def testNotAppliedWithoutEnoughStarsOrGaia(self):
        t, bad, _ = _catalogue(nSat=6)                   # fewer than two bins' worth
        info = sat.applySaturationCorrection(t, bad, verbose=False)
        self.assertFalse(info["applied"])
        self.assertTrue(t.meta["SATCORR"].startswith("not applied"))
        for c in ("satRadius", "satCorr", "satCorrApplied", "psfMagCorr", "psfMagCorrErr"):
            self.assertIn(c, t.colnames)
        np.testing.assert_array_equal(np.asarray(t["psfMagCorr"]), np.asarray(t["psfMag"]))
        np.testing.assert_array_equal(np.asarray(t["psfMagCorrErr"]), np.asarray(t["psfMagErr"]))
        t, bad, _ = _catalogue()
        t.remove_columns(["gaiaG", "gaiaMatch"])
        info = sat.applySaturationCorrection(t, bad, verbose=False)
        self.assertEqual(info["reason"], "no Gaia columns")
        self.assertFalse(np.asarray(t["satCorrApplied"]).any())


if __name__ == "__main__":
    unittest.main()

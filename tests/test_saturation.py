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


def _catalogue(nSat=500, nFaint=400, seed=0, size=2000):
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
    mag[:nSat] += _truth(rad)
    t = Table()
    t["x"], t["y"] = np.concatenate([xs, xf]), np.concatenate([ys, yf])
    t["psfMag"] = mag
    t["psfSnr"] = np.full(len(t), 200.0)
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


class CurveTestCase(unittest.TestCase):
    """`correctionCurve` and `gaiaColourResiduals` on known inputs."""

    def testCurveStopsAtTheJump(self):
        rng = np.random.default_rng(1)
        r = rng.uniform(5, 15, 3000)
        c, m, n = sat.correctionCurve(r, _truth(r) + rng.normal(0, 0.02, r.size))
        self.assertLess(c[-1], 12.0)                       # ends before the jump at 12 px
        self.assertGreater(c[-1], 11.0)
        np.testing.assert_allclose(m, _truth(c), atol=0.03)
        self.assertTrue(np.all(n >= 10))

    def testCurveLimits(self):
        r = np.repeat(np.arange(5.25, 9, 0.5), 20)
        c, _, _ = sat.correctionCurve(r, np.zeros(r.size), maxRadius=7.0)
        self.assertLessEqual(c.max(), 7.0)
        # one thin bin is bridged, two end the curve
        r1 = np.r_[np.repeat([5.25, 6.25], 20), [5.75]]
        self.assertEqual(len(sat.correctionCurve(r1, np.zeros(r1.size))[0]), 2)
        self.assertEqual(len(sat.correctionCurve(r1, np.zeros(r1.size), maxGap=0)[0]), 1)
        r2 = np.repeat([5.25, 6.75], 20)
        self.assertEqual(len(sat.correctionCurve(r2, np.zeros(r2.size))[0]), 1)
        # stars whose centre is not masked (radius 0) do not start a curve that the gap then ends
        r3 = np.r_[np.zeros(35), np.repeat([5.75, 6.25, 6.75], 20)]
        c, _, _ = sat.correctionCurve(r3, np.r_[np.full(35, -0.1), np.full(60, 0.2)])
        np.testing.assert_allclose(c, [5.75, 6.25, 6.75])
        self.assertEqual(len(sat.correctionCurve(r3, np.zeros(r3.size), minRadius=0)[0]), 1)
        c, m, n = sat.correctionCurve([5.0, 6.0], [0.1, 0.2])  # too few stars per bin
        self.assertEqual((len(c), len(m), len(n)), (0, 0, 0))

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
        # stars beyond the jump at 12 px are left alone
        self.assertFalse(on[:nSat][rad > 12.6].any())
        np.testing.assert_array_equal(np.asarray(t["psfMagCorr"])[~on], before[~on])
        self.assertEqual(t.meta["SATCORR"], "applied")
        self.assertEqual(t.meta["SATNAPP"], int(on.sum()))
        self.assertLessEqual(t.meta["SATRMAX"], 12.5)

    def testNotAppliedWithoutEnoughStarsOrGaia(self):
        t, bad, _ = _catalogue(nSat=20)
        info = sat.applySaturationCorrection(t, bad, verbose=False)
        self.assertFalse(info["applied"])
        self.assertTrue(t.meta["SATCORR"].startswith("not applied"))
        for c in ("satRadius", "satCorr", "satCorrApplied", "psfMagCorr"):
            self.assertIn(c, t.colnames)
        np.testing.assert_array_equal(np.asarray(t["psfMagCorr"]), np.asarray(t["psfMag"]))
        t, bad, _ = _catalogue()
        t.remove_columns(["gaiaG", "gaiaMatch"])
        info = sat.applySaturationCorrection(t, bad, verbose=False)
        self.assertEqual(info["reason"], "no Gaia columns")
        self.assertFalse(np.asarray(t["satCorrApplied"]).any())


if __name__ == "__main__":
    unittest.main()

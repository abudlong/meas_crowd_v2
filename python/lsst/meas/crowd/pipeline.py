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

"""Adaptive, iterative joint PSF-fitting pipeline starting from Gaia positions.

Inner and outer loops, saturated and bright-star handling, PSF refinement, extended sources
and residual diagnostics.
"""

import math
import os
import time
import traceback
import types
from collections import OrderedDict, defaultdict
import numpy as np
from scipy.linalg import cho_factor, solve_triangular
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from astropy.table import Table
from ._compat import camelKeys
from . import fitLib as L
from . import adaptive as ca
from .gaiaCatalog import (
    attachGaia,
    selectGaiaSources,
)


# Options of this driver on top of the runCutoutPipeline config keys.
PIPELINE_DEFAULTS = dict(
    # ---- adaptive inner loop
    maxInner=30,              # safety cap on inner iterations per outer pass
    gaiaThresholdStart=5.0,  # first detection threshold when the fit starts from Gaia
    thresholdStart=None,      # without Gaia (None: innerKwargs['thresholdStart'])
    thresholdStep=None,       # None: innerKwargs['thresholdStep']
    thresholdMin=None,        # None: innerKwargs['thresholdMin']
    growFrac=0.02,            # "still finding sources": added >= growFrac * N ...
    growMin=3,                # ... or >= growMin sources -> hold the threshold
    patience=2,                # stop after this many iterations without progress
    detectGain=1.0,           # detection runs on data - gain*model (1 = full joint model)
    detectLocalBgPx=16,       # detection: temporary local background bin [px] (0 = none)
    targetSnr=None,           # residual must be clean down to this S/N (None: minSnr)
    tFloor=3.0,               # never detect below this S/N
    fdr=0.25,                  # tolerated N_neg/N_pos when going deeper
    zSig=2.0,                 # significant excess: >= zSig*sqrt(N_pos+N_neg) ...
    minExcess=3,              # ... and >= this many sources
    edgeFwhm=2.0, haloFwhm=2.5, minSepFwhm=0.75,   # residual-check clean region
    centroidRoundsAfterFirst=1,
    hopelessFrac=0.5,         # eliminateWeak: drop S/N < hopelessFrac*minSnr at once
    elimDropFrac=0.25,
    # ---- adaptive outer loop
    minOuter=2,               # at least this many passes (pass 2 refines PSF + shape cut)
    maxOuter=6,               # safety cap
    outerGrowthTol=0.01,     # source count changed by < 1% ...
    psfTol=0.01,              # ... and PSF kernel changed by < 1% (L2)  -> converged
    # ---- Gaia starting positions
    protectGaia=True,
    gaiaPadFwhm=1.5,         # use Gaia stars up to this far OUTSIDE the cutout
    gaiaDropOffDetector=True,  # ... except beyond the DETECTOR edge (the nearest cutout pixel is
    #   EDGE / NO_DATA): no data constrain their flux, which the fit would push to absurd values
    gaiaMaxDriftPx=1.5,     # max distance a Gaia source may move from its Gaia position
    gaiaMinSepPx=0.5,       # Gaia duplicates closer than this are merged
    fitGaiaOffset=True,      # remove a global WCS-vs-data offset first
    subtractInitialBg=True,  # subtract session.bgImage in pass 1
    keepAllFits=False,       # keep full fits (all PSF stamps) in every snapshot
    # ---- photometry catalogue (measurePhotometry)
    photErrSysFrac=-1.0,     # (optional; < 0 = off, the default) psfFluxErr = Fisher error with the
    #   PIXEL variance + this fraction of the flux in quadrature (one floor per star), instead of the
    #   fit's error, whose weights carry a 3% model term per pixel.  Tested: it does NOT remove the
    #   larger errors of saturated stars -- masking a core costs real information either way (r < 4 px
    #   masked: 3.5 -> 4.9 mmag fit-weighted, 2.4 -> 3.5 mmag with a 2 mmag floor).  The fit's error
    #   is always kept as psfFluxErrFit
    apLocalBg=True,          # aperture fluxes minus the local background of the fit residual (median
    apBgFwhm=(3.0, 5.0),     #   in this annulus [FWHM]): faint unresolved stars no longer pull
    #   apMag - psfMag negative at the faint end
    # ---- saturated / bright stars
    satPixels="mask",        # "mask": saturated cores (SAT, INTRP) are left out and the star is fitted
    #   from its wings (plus satGrowPx / trailWingPx / nearSatFrac); its error is honest but jumps at
    #   the saturation limit, and it has no aperture flux.  "interpolated": as the LSST pipeline,
    #   the ISR's interpolated values in SAT / INTRP pixels are used like data (in the fit and the
    #   aperture; no grown mask, no trail wings, no near-saturated cut): the magnitude and its error
    #   run on smoothly through the saturation limit, but a saturated star's flux is biased faint
    #   (the interpolated core is lower than the real one).  The stitch's Gaia-calibrated
    #   correction (psfMagCorr) then works against the radius of the SAT area instead of the masked
    #   one.  BAD, CR, EDGE stay masked either way
    minPsfCoverage=0.5,      # drop sources with less than this fraction of their PSF's light on
                              #   usable pixels (centred on masked edges, trails, bad columns);
                              #   sources near saturated pixels are exempt (0 = off)
    trailWingPx=10,          # widen masked bleed trails (SAT | INTRP, long and thin) by up to this
                              #   many px per side where the data beside them is still elevated
                              #   (trailWingMask; 0 = off)
    satGrowPx=2,             # also exclude pixels within this many px of SAT (non-linear,
                               # charge spill); 0 = off
    brightCorr=True,          # per-bright-star shift + width + flux correction terms
    lightDropNearBrightFwhm=3.0,   # after a light pass: drop faint non-Gaia sources within this many
    lightDropMaxRatio=0.05,        #   FWHM of a bright star and below this flux ratio to it
    lightFirstPass=False,     # passes followed by a PSF refit run without bright-star corrections
                              #   and with one sky round per update (they only find the sources
                              #   and the PSF stars; the last pass redoes everything)
    brightCorrCache=True,     # keep each bright star's correction basis while it does not move
                              #   (same results, ~2-3x fewer basis builds per pass)
    brightCorrSigma=400.0,   # ... for stars with amp*psfPeak/noise above this (or SAT); 400 since
    #   the LSSTCam six-band runs (100 corrected many stars that do not need it, and their
    #   photometry steps at the threshold)
    brightCorrRadiusFwhm=4.0,
    brightCorrFlux="total",   # light of the correction terms counted in psfFlux: "total" = all the
    #   light of the correction image (rings and core terms carry light too, and the aperture flux
    #   always includes it); "psf" = only the PSF-shaped flux term (the original behaviour: then
    #   apMag - psfMag is offset for corrected stars and psfFlux depends on how the fit splits the
    #   light between the flux term and the rings); "shared" = like "total", but where corrected
    #   stars overlap their correction light is pooled and shared out in proportion to each
    #   star's PSF model (`shareCorrections`; no measurable difference on LSSTCam); "projected" =
    #   the flux a PSF fit gives the correction image, sum(img*P)/sum(P*P): the way the light of a
    #   star without terms that differs from the PSF counts in its psfFlux, so the photometry does
    #   not step where the terms switch on ("total" also counts the rings' light out to 4 FWHM,
    #   which faint stars' psfFlux does not: -40 to -50 mmag in r, z, y).  Stars whose
    #   own core is saturated (``nSatCore`` > 0) always use "psf": their terms are only
    #   constrained around the masked core
    brightCorrRadial=True,   # ... plus radial-profile terms (core/wing shape mismatch)
    brightCoreRingsPx=(0.0, 1.0, 2.0, 3.0, 4.0),  # bright (unsaturated) stars also get NARROW
    brightCoreRingSigma=0.6,  #   radial terms (a central spike + thin rings at these radii [px],
    #   Gaussian width this many px): the core of bright stars is sharper
    #   than the PSF on a 1-2 px scale (spike / dip / ring residual)
    brightCoreModes=2,       # ... and each narrow term may be lopsided / elongated (angular modes
    #   m <= this): the sharp core can sit a fraction of a pixel off the
    #   rest of the star (core dipoles)
    brightAngularModes=4,    # unsaturated bright stars: rings (<= 4 FWHM) may vary with
    #   angle (cos/sin m*theta, m = 1..this) -- removes the lopsided
    #   'dipole' residuals a shift term cannot.  0 = off
    satHaloModes=4,          # saturated stars: the halo rings may also vary with angle
    #   (cos/sin m*theta, m = 1..this) -- spikes, bleed charge and
    #   lopsided halos are not circular.  0 = radial only
    # ---- saturated-star zones
    satZoneFwhm=2.0,         # zone = pixels within satZoneFwhm*FWHM + satZoneScale*(half-
    satZoneScale=1.0,        #   width of the saturated region) of the SAT mask -- a band that
    #   follows the mask's shape (bleed trails stay narrow)
    satZoneSnr=10.0,         # non-Gaia sources inside a zone need S/N >= this (instead of
    #   minSnr): real stars survive, halo/spike speckle does not.
    #   The residual check ignores the zones. satZoneFwhm=0 -> off
    satZoneMinPx=4,         # ignore saturated blobs smaller than this (hot pixels, CRs)
    psfCvMinGain=0.005,     # PSF updates are CROSS-VALIDATED: built from half the clean stars,
    #   judged on the other half (both ways); kept only if the held-out
    #   chi2 drops by >= this fraction (stops the PSF fitting noise)
    psfSmoothPx=0.6,         # Gaussian smoothing [px] of every PSF correction (a real PSF
    #   change is smooth on the PSF scale; pixel noise is not)
    psfSoftSigma=2.0,        # corrections below this many sigma per pixel are ignored
    psfStackN=25,            # PSF update between outer passes: up to this many CLEAN stars
    psfStackMinSnr=50.0,    #   (peak S/N >= this, no saturated pixel within 3 FWHM, no
    psfStackIsoFwhm=2.5,    #   brighter-than-10% neighbour within psfStackIsoFwhm*FWHM,
    #   not extended).  Saturated stars used to dominate the stack.
    maskPadFwhm=1.5,         # residual check ignores pixels within this many FWHM of bad
    #   pixels (flux of sources whose centre is masked)
    satRefineWings=True,     # saturated stars without a Gaia position: refine the position
    #   from the unsaturated wings (the core cannot be used)
    wingKeepAngular=False,   # wing extensions keep the kernel's angular pattern (spikes) beyond
    #   the blend radius.  OFF: the visit kernel's outer part is mostly
    #   noise and the pattern imprinted noisy rings on bright stars
    psfCoreMedian=False,     # (experimental, off: did not help on real data) after each outer pass: correct the PSF CORE with the MEDIAN residual
    psfCoreMinSnr=100.0,    #   of the bright clean stars (peak S/N >= this; what
    psfCoreRadiusFwhm=2.5,  #   showBrightStarStack shows), within this many FWHM, tapered,
    psfCoreCycles=2,         #   cross-validated on two halves of the stars
    bfTerm=False,             # (experimental, off: did not help on real data) BRIGHTNESS-DEPENDENT PSF (brighter-fatter): every star's PSF is
    bfMinSnr=30.0,           #   K + (log10 flux - L0) * B(r), with the radial profile B measured by
    bfRadiusFwhm=3.0,        #   regressing isolated stars' residual profiles on log flux (S/N >=
    #   bfMinSnr, within bfRadiusFwhm*FWHM); flux-neutral, smooth,
    #   cross-validated on two halves of the stars
    modelErrMeasure=True,    # (A) after each outer pass, MEASURE the PSF model error eps: the
    modelErrMinSnr=50.0,    #   residual variance around stars (S/N >= this) beyond the pixel
    #   variance, as (eps * model)^2.  plotFinalComparison then shows
    #   residual / sqrt(var + (eps*model)^2) (sigma="model", default)
    fitSysFromData=False,   # ... and also use eps as sysFrac in the FIT weights / residual check
    #   (default False: they keep sysFrac=0.03, which is more tolerant)
    nearSatFrac=0.0,         # (B, off by default; e.g. 0.7 to use) pixels above this fraction of the saturation level (not flagged
    nearSatLevel=None,       #   SAT) are excluded like saturated ones: those stars are fitted
    nearSatGrowPx=1,        #   from their wings.  nearSatLevel: saturation level in image
    #   units (None = estimated from the SAT pixels).  0/None frac = off
    psfRegularize=True,       # after EVERY PSF update: beyond psfRegCoreFwhm*FWHM the kernel is
    psfRegCoreFwhm=1.5,     #   rebuilt as a smooth, monotone radial profile (ring medians) times
    psfRegSigma=1.0,         #   a smoothed angular pattern -- no holes or isolated hot pixels
    psfExtBlend=(12.0, 16.0),  # initial 41->81 px wing extension: the kernel is replaced by a
                               #   fitted Moffat between these radii [px]; e.g. (17, 19.5) keeps
                               #   the PSF model's own profile almost to the kernel edge
    wingBlendFwhm=(2.0, 3.0),  # measured wing profile replaces the kernel between these radii
                               #   [FWHM]; try (3.5, 5.0) to keep more of the PSF model's own wing
    wingsFromStars=True,     # measure the PSF's outer wings from the bright + saturated stars'
    wingMinSnr=300.0,        #   radial profiles (unsaturated stars with peak S/N >= this set
                               #   the shape; saturated stars extend it outwards) instead of
                               #   extrapolating the kernel's noisy 6-14 px profile
    skyTerms=0,               # fit a sky background in every joint fit, together with the fluxes:
                               #   0 none, 1 a constant, 3 a tilted plane; the fitted sky is
                               #   subtracted from the working image after each fit.  In crowded
                               #   fields it takes up wing light and unresolved stars (on LSSTCam
                               #   det 144 it subtracted +3.3 counts where the sky is ~-4): prefer
                               #   skyMedian
    skyJointMeshPx=0,         # fit a smooth sky (bilinear nodes this many px apart) in every joint
                              #   fit, together with the fluxes (0 = none); the fitted sky is removed
                              #   from the working image, as with skyTerms
    skyMedian=False,          # single-pass runs (fast preset): before every inner iteration and once
                               #   at the end (followed by a flux refit), set the background from
                               #   block medians of raw - model on the pixels where the model is <
                               #   0.5 sigma (away from bad pixels and saturated halos), so the median
                               #   sky between the stars becomes 0.  "plane" (or True): a tilted
                               #   plane through them; "mesh": a smooth surface (blocks of skyMeshPx,
                               #   3x3 median-filtered, bilinear) that follows a background with
                               #   structure, e.g. the over-subtraction around dense star groups
    skyMeshPx=32,             # skyMedian="mesh": block size [px]
    skyMeshSmooth=3,          # skyMedian="mesh": median filter over this many cells (1 = none)
    skyExtendPx=0,            # whole-detector runs (fitTiles): pixels of the neighbouring detectors
                              #   up to this far beyond the detector edge also inform the sky mesh
                              #   of the edge tiles (sky only, never the star fit; 0 = off)
    skyMeshMinPix=64,         # skyMedian="mesh": usable pixels a cell needs (else filled from neighbours)
    skyQuietSigma=0.5,        # skyMedian: sky pixels are those where the model < this x sigma
    skyStat="median",         # skyMedian: level of a block, "median" or "q25" (25th percentile +
                              #   0.674 sigma: faint unmodelled stars bias it much less)
    skyRounds=1,              # skyMedian: sky + flux refits per update (more rounds follow deep
                              #   background dips that the fit first absorbs into the fluxes)
    skyInitial=False,         # skyMedian: also estimate the sky before the first fit (block medians
                               #   of the raw cutout); needed when the image still contains its sky,
                               #   e.g. with the visit's own background added back
    piffStampSize=25,         # refitPsf="piff": PIFF model size [px] (the visit PSF's is 25; star
                              #   stamps are 2 px larger); the wings beyond it come from
                              #   wingsFromStars / psfWingSize as for the other refits
    piffSpatialOrder=0,       # refitPsf="piff": polynomial order of PIFF's variation over a cutout
                              #   (0 = constant: as good on LSSTCam det 144 and half the time)
    piffMinStars=10,          # refitPsf="piff": fewer clean stars -> the pass's PSF is kept
    detectorPsf=False,        # fitTiles: a grid of local PSFs -- sampled tiles get their own PIFF
                              #   PSF (two passes), every other tile starts from their
                              #   interpolation and refits its own only if that does not fit
    detectorPsfTiles=25,      # detectorPsf: tiles sampled (a grid over the detector, edges included)
    detectorPsfNeighbours=4,  # detectorPsf: local PSFs averaged (1/d^2) for each other tile
    detectorPsfMaxChi2=5.0,   # detectorPsf: a tile whose bright stars' stacked residual has a core
                              #   chi2 above this (psfFitQuality; ~1 = PSF right) gets its own PIFF
                              #   refit and a second pass
    psfRefitMaxChi2=0.0,      # > 0: refit the PSF after a pass only if its bright stars' chi2
                              #   (psfFitQuality) is above this; otherwise stop (0 = always refit)
    bgMode="plane",           # background refit between passes: "plane" (tilted plane, sigma-clipped),
                               #   "constant", "spline" (SubtractBackgroundTask surface on bgBinSize
                               #   bins -- can swing by 100s of counts in the corners of a small,
                               #   heavily masked cutout) or "none".  The visit image is already
                               #   background-subtracted, so only a low-order residual is left
    bgSatMaskFwhm=6.0,      # background refit ignores pixels within this many FWHM of
                               #   saturated pixels (their halos were absorbed into the sky)
    dropHaloMimics=True,     # end of each outer pass: remove non-Gaia sources next to bright
                               #   stars that checkBrightNeighbours() calls 'doubtful', and
                               #   do not re-detect them in later passes
    haloCheckSnr=300.0,      # ... bright = peak S/N >= this
    haloCheckFwhm=4.0,       # ... neighbours within this many FWHM
    haloSimilarMin=3,        # ... 'doubtful' if >= this many control angles show >= half
                               #   its flux (a repeating halo pattern), or significance < 3
    autoPoisson=True,         # after each outer pass: if the residual on bright stars is
                               #   PIXEL-SCALE noise (diagnoseResidual), measure the photon noise
                               #   the variance plane is missing (k per unit model flux) and use
                               #   var + k*model from then on (fit weights, S/N, residual check)
    oneSourcePerSat=True,   # keep only the brightest source on each saturated core (its
                               #   masked centre cannot separate 2-3 sources; they split the
                               #   flux and leave blotches) -- also applies to Gaia entries
    # ---- extended sources / shape cut
    keepExtended=True,        # a source the shape cut finds too BROAD is kept with a
                               # Gaussian-broadened PSF (small galaxy) instead of deleted,
                               # so its flux does not stay in the residual
    shapeSnrTest=False,      # the shape cut's own local-S/N test (eliminateWeak already
                               # enforces minSnr; the two disagreeing caused churn)
    laterShiftCap=0.5,       # centroid step cap after the first iteration of a pass
    dropRingMimics=True,     # end of every inner loop: a faint NON-Gaia source near a bright star
    ringCheckSnr=150.0,      #   (peak S/N >= ringCheckSnr, within ringCheckFwhm*FWHM, flux <
    ringCheckFwhm=4.0,       #   ringMaxRatio of the bright star) must stand out from the
    ringMaxRatio=0.05,       #   AZIMUTHAL MEDIAN of the residual at its distance from the star
    ringSnr=5.0,              #   with S/N >= ringSnr -- otherwise it is a fake absorbing the
                               #   star's wing excess: removed and not re-detected
    ringBgModes=4,           #   the wing level at each radius includes angular modes m <= this,
                               #   not just the azimuthal median
    ringSym=True,             #   ... and the source must also stand out from the same spot rotated
                               #   by 90/180/270 deg about the star (4-fold diffraction pattern):
                               #   a real star is in one place, a spike/lobe is in all four
    splitTest=True,           # end of every inner loop: a source (S/N splitMinSnr .. brightCorr
    splitMinSnr=20.0,        #   _sigma) with a positive residual peak (matched-filter S/N >=
    splitPeakSnr=5.0,        #   splitPeakSnr) 0.5-1.5 FWHM away gets a trial second source
    splitDchi2=25.0,          #   there; kept if chi2 within 2 FWHM drops by >= splitDchi2 and its
                               #   own S/N >= minSnr (unresolved pairs -> dipoles)
    ellipTest=True,           # end of every inner loop: a source (Gaia too) with S/N ellipMinSnr ..
    ellipMinSnr=15.0,        #   brightCorrSigma and local chi2/px >= ellipChi2Min is refitted,
    ellipChi2Min=1.3,        #   together with the non-Gaia points within ellipGroupFwhm*FWHM, as
    ellipGroupFwhm=1.5,      #   ONE elliptical extended source (PSF x elongated Gaussian); kept if
    ellipDchi2=10.0,          #   the local chi2 drops by >= ellipDchi2 (+5 per extra fitted number:
                               #   a LONE point source -> ellipse adds 3, so it needs >= 25)
    finalPolish=True,         # end of every inner loop (after all removals): re-optimise ALL
    finalPolishRounds=4,     #   positions jointly (Gauss-Newton steps capped at finalPolishCap
    finalPolishCap=0.3,      #   px, Gaia drift limit kept), kept only while the total chi2
                               #   drops -- removes dipoles from positions left stale when
                               #   neighbours were added / removed
    rememberRejects=True,     # do not re-add candidates already rejected in this pass
    # ---- speed
    fastStamps=True,          # render PSF stamps / derivatives with the C++ kernels (NumPy if not
                               #   built) for spatially CONSTANT PSFs; each PSF is first checked
                               #   against psf.computeImage and the fast path is only used if they
                               #   agree to 2e-3 of the peak
    stampFloorSigma=0.05,    # crop each source's PSF stamp where its wing drops below this
                               # many sigma per pixel (faint sources get small stamps);
                               # None = always the full psfWingSize stamp
    jointSolver="eigen",      # solver of every joint (x >= 0) flux fit:
                               #   "eigen":  pipe_crowd's sparse Eigen LeastSquaresConjugateGradient
                               #             (C++) in an active-set loop for x >= 0 -- fast for
                               #             crowded tiles; falls back to "normal" if the C++
                               #             solver is not built or does not converge
                               #   "normal": dense normal-equation NNLS (>= 300 sources) and
                               #             scipy lsq_linear below that (the previous behaviour)
                               #   "scipy":  scipy.optimize.lsq_linear (method 'trf') always
    jointSolverTol=1e-8,     # "eigen" stopping tolerance on ||A^T r|| / ||A^T b|| (pipe_crowd:
                               #   1e-6, ~10% faster here, fluxes change by < 1e-4 relative)
)


# runCutoutPipeline defaults for the keys this driver uses
_LIB_DEFAULTS = dict(
    innerKwargs=None, supportFrac=0.01, refineCentroids=True, centroidMinAmp=50.0,
    nCentroidRounds=4, centroidShiftTol=0.03, centroidShiftSchedule=None,
    coarseCentroid=True, coarseCentroidHwSigma=2.5, mergeSeparationSigma=1.5,
    sysFrac=0.03, minSnr=5.0, pruneSepSigma=1.5, rejectFwhm=0.75,
    brightPeakSigma=100.0, freezeFwhm=1.0, poissonK=0.0, nearBrightFwhm=2.0,
    nearBrightSnr=10.0, edgeMarginFwhm=0.5, useEliminateWeak=True,
    useShapeCut=True, shapeKwargs=None, shapeInFirstPass=False,
    refitPsf="piff", stackKwargs=None, psfPolishCycles=3, psfKernelSize=41,
    psfKernelSizes=None, bgBinSize=32, bgUseApprox=True, psfWingSize=81,
)


_IGNORED = {"nOuterIterations", "nInnerIterations", "outerConvergenceFrac",
            "plotEvery", "sourceView", "maxPagesPerIter", "sourcesPerPage",
            "viewHalf", "xRange", "yRange", "viz"}


# option names used before the "Gaia starting positions" naming -> current names
# (snake_case names are turned into camelCase first)
_OLD_KEYS = dict(seedThresholdStart="gaiaThresholdStart", seedPadFwhm="gaiaPadFwhm",
                 seedMaxDriftPx="gaiaMaxDriftPx", seedMinSepPx="gaiaMinSepPx",
                 protectSeeds="protectGaia")


def _params(cfg):
    """Merge a configuration with the fitLib and pipeline defaults (unknown keys raise)."""
    cfg = {_OLD_KEYS.get(k, k): v for k, v in camelKeys(cfg).items()}   # old names still work
    P = dict(_LIB_DEFAULTS)
    P.update(PIPELINE_DEFAULTS)
    unknown = set(cfg) - set(P) - _IGNORED
    if unknown:
        raise ValueError(f"unknown option(s) {sorted(unknown)}")
    P.update({k: v for k, v in cfg.items() if k in P})
    ik = dict(nIterations=10, thresholdStart=8.0, thresholdStep=-1.5, thresholdMin=4.5,
              minPixels=1)
    ik.update(P["innerKwargs"] or {})
    for k in ("thresholdStart", "thresholdStep", "thresholdMin"):
        if P[k] is None:
            P[k] = float(ik[k])
    P["minPixels"] = int(ik.get("minPixels", 1))
    if P["thresholdStep"] >= 0:
        P["thresholdStep"] = -abs(P["thresholdStep"]) or -1.0
    P["tFloor"] = min(P["tFloor"], P["thresholdMin"])
    if P["refitPsf"] is True:                   # the PSF refit between passes is PIFF's
        P["refitPsf"] = "piff"
    if P["satPixels"] not in ("mask", "interpolated"):
        raise ValueError(f"satPixels must be 'mask' or 'interpolated', not {P['satPixels']!r}")
    if P["refitPsf"] not in (None, False, "piff"):
        raise ValueError(f"refitPsf must be 'piff' or False, not {P['refitPsf']!r} (the residual-"
                         f"stack and re-detection refits were removed: PIFF does better)")
    return P


# =====================================================================
# Speedups (patched into fitLib)
# =====================================================================
STAMP_CACHE_MAX = 6000            # stamps kept per PSF (81x81 float64 = 52 kB each)


_STAMP_CACHE = {}                 # id(psf) -> (psf, OrderedDict)  (strong ref: no id reuse)


_HUGE = None


_ORIG = {}


_SIZE_RULE = dict(tree=None, half=None, tol=1.5)


_EXT_RULE = dict(tree=None, sig=None, q=None, th=None)   # positions -> Gaussian broadening [px]


__version__ = "2026-10-29a (meas_crowd package: fast C++ stamps, photometry, source cutouts)"


_BF = dict(r=None, prof=None, L0=None, tree=None, lf=None, tol=0.75, clip=1.5)


#   brightness-dependent PSF term: stamp of a star with flux f = K + (log10 f - L0) * prof(r)


def _setBfFluxes(xy, amps):
    """Tell the stamp builder each source's current flux (for the brightness term)."""
    if _BF["prof"] is None or len(xy) == 0:
        return
    a = np.asarray(amps, float)
    ok = a > 0
    _BF.update(tree=cKDTree(np.asarray(xy)[ok]) if ok.any() else None, lf=np.log10(a[ok]))


def _bfReset():
    """Clear the brightness term and the elliptical-source shapes, and the stamp cache."""
    _BF.update(r=None, prof=None, L0=None, tree=None, lf=None)
    _ELLIP.clear()
    _STAMP_CACHE.clear()


_ELLIP = {}       # source uid -> (axis ratio q <= 1, position angle [rad]) of an elliptical extended source


def _ellipKernel(sa, q, th, prof="gauss"):
    """Return a normalised elliptical 'gauss' or 'exp' profile.

    Major-axis scale ``sa`` [px], axis ratio ``q``, major axis at angle ``th``.  The
    exponential is integrated over 5x5 sub-pixels because its centre is a cusp.
    """
    sa = max(sa, 0.15)
    sb = max(q * sa, 0.15)
    h = int(np.ceil((4 if prof == "gauss" else 7) * sa)) + 1
    ns = 1 if prof == "gauss" else 5
    u = (np.arange(-h * ns, (h + 1) * ns) + 0.5) / ns - 0.5
    X, Y = np.meshgrid(u, u)
    c, s_ = np.cos(th), np.sin(th)
    a_ = (c * X + s_ * Y) / sa
    b_ = (-s_ * X + c * Y) / sb
    r2 = a_ ** 2 + b_ ** 2
    k = np.exp(-0.5 * r2) if prof == "gauss" else np.exp(-np.sqrt(r2))
    if ns > 1:
        k = k.reshape(2 * h + 1, ns, 2 * h + 1, ns).sum(axis=(1, 3))
    return k / k.sum()


def _setExtRule(S):
    """Register the extended sources' broadening (size, shape, profile) with the stamp builder."""
    m = S["ext"] > 0
    ell = [tuple(_ELLIP.get(int(u), (1.0, 0.0, "gauss"))) + ("gauss",) for u in S["uid"][m]]
    qs = np.array([e[0] for e in ell])
    ths = np.array([e[1] for e in ell])
    prs = [e[2] for e in ell]
    _EXT_RULE.update(tree=cKDTree(S["xy"][m]) if m.any() else None, sig=S["ext"][m], q=qs, th=ths,
                     prof=prs)


def clearStampCache():
    """Empty the PSF stamp cache and the stamp-size rule.

    Call after changing the PSF in place; a new PSF object gets its own cache automatically.
    """
    _STAMP_CACHE.clear()
    _SIZE_RULE["tree"] = None


def _cropStamp(arr, fx0, fy0, x, y, half):
    """Zero a stamp beyond radius ``half`` around (x, y), with a cosine taper over the outer quarter.

    The array keeps its shape (callers rely on it); the zeros never enter the fit.
    """
    yy, xx = np.mgrid[fy0:fy0 + arr.shape[0], fx0:fx0 + arr.shape[1]]
    w = np.clip((half - np.hypot(xx - x, yy - y)) / (0.25 * half), 0.0, 1.0)
    return arr * (0.5 - 0.5 * np.cos(np.pi * w))


def setStampSizes(xy, amps, psf, point, noise, fwhm, floorSigma=0.05, tol=1.5):
    """Choose a PSF stamp half-width per source.

    The smallest of a few tiers beyond which ``amp * PSF`` stays below ``floorSigma * noise``,
    so faint sources get small stamps.  Sources not in the list (new detections) get the full
    stamp.

    Parameters
    ----------
    xy : `numpy.ndarray`
        Source positions, shape (N, 2).
    amps : `numpy.ndarray`
        Source amplitudes.
    psf : `lsst.afw.detection.Psf`
        PSF model.
    point : `lsst.geom.Point2D`
        Position at which the PSF profile is evaluated.
    noise : `float`
        Typical pixel noise.
    fwhm : `float`
        PSF FWHM [px].
    floorSigma : `float`, optional
        Crop where the source's wing drops below this many noise sigma.
    tol : `float`, optional
        Positions within this many px of a listed source use its stamp size.

    Returns
    -------
    half : `numpy.ndarray` [`int`]
        Half-width per source (-1 = full stamp).
    """
    xy = np.asarray(xy, float).reshape(-1, 2)
    if floorSigma is None or not len(xy):
        _SIZE_RULE["tree"] = None
        return np.full(len(xy), -1)
    k = psf.computeKernelImage(point).array
    h = k.shape[0] // 2
    u = np.arange(-h, h + 1)
    rb = np.round(np.hypot(*np.meshgrid(u, u))).astype(int).ravel()
    prof = np.zeros(rb.max() + 2)
    np.maximum.at(prof, rb, np.abs(k).ravel())
    env = np.maximum.accumulate(prof[::-1])[::-1] / k.max()      # max |PSF| beyond radius r
    s = np.clip(np.asarray(amps, float), 0, None) * k.max() / noise
    minh = max(8, int(np.ceil(2.0 * fwhm)))
    half = np.full(len(s), -1)
    for t in sorted({max(minh, t) for t in (8, 12, 16, 24, 32)}, reverse=True):
        if t < h:
            half[s * env[t] < floorSigma] = t
    _SIZE_RULE.update(tree=cKDTree(xy), half=half, tol=tol)
    return half


def _psfStampCached(psf, x, y, clipBbox, taper=None):
    """Return the same result as `fitLib.psfStamp`, cached on the exact (x, y)."""
    ent = _STAMP_CACHE.get(id(psf))
    if ent is None or ent[0] is not psf:
        ent = (psf, OrderedDict())
        _STAMP_CACHE[id(psf)] = ent
    store = ent[1]
    half = -1
    if _SIZE_RULE["tree"] is not None:
        d, i = _SIZE_RULE["tree"].query((x, y))
        if d <= _SIZE_RULE["tol"]:
            half = int(_SIZE_RULE["half"][i])
    sig, eq, eth, epr = 0.0, 1.0, 0.0, "gauss"
    if _EXT_RULE["tree"] is not None:
        d, i = _EXT_RULE["tree"].query((x, y))
        if d <= 1e-6:
            sig, half = float(_EXT_RULE["sig"][i]), -1
            if _EXT_RULE.get("q") is not None and len(_EXT_RULE["q"]) > i:
                eq, eth = float(_EXT_RULE["q"][i]), float(_EXT_RULE["th"][i])
                epr = _EXT_RULE["prof"][i] if _EXT_RULE.get("prof") else "gauss"
    eps = 0.0
    if _BF["prof"] is not None and _BF["tree"] is not None and sig == 0:
        d, i = _BF["tree"].query((x, y))
        if d <= _BF["tol"]:
            eps = round(float(np.clip(_BF["lf"][i] - _BF["L0"], -_BF["clip"], _BF["clip"])) / 0.02) * 0.02
    key = (float(x), float(y), taper, half, sig, eps, eq, eth, epr)
    hit = store.get(key)
    if hit is None:
        arr, bb = _rawPsfStamp(psf, x, y, taper)
        if eps:
            yy, xx = np.mgrid[bb.getMinY():bb.getMinY() + arr.shape[0],
                              bb.getMinX():bb.getMinX() + arr.shape[1]]
            add = eps * np.interp(np.hypot(xx - x, yy - y), _BF["r"], _BF["prof"], right=0.0)
            arr = np.clip(arr + add, 0.0, None)
        if half > 0:
            arr = _cropStamp(arr, bb.getMinX(), bb.getMinY(), x, y, half)
        if sig > 0:
            tot = arr.sum()
            if eq < 0.999 or epr != "gauss":
                from scipy.signal import fftconvolve
                arr = fftconvolve(arr, _ellipKernel(sig, eq, eth, epr), mode="same")
            else:
                from scipy.ndimage import gaussian_filter
                arr = gaussian_filter(arr, sig, mode="constant")
            arr *= tot / max(arr.sum(), 1e-30)
        hit = (arr, bb.getMinX(), bb.getMinY(), bb.getMaxX(), bb.getMaxY())
        store[key] = hit
        if len(store) > STAMP_CACHE_MAX:
            store.popitem(last=False)
    else:
        store.move_to_end(key)
    arr, fx0, fy0, fx1, fy1 = hit
    bx0, by0 = max(fx0, clipBbox.getMinX()), max(fy0, clipBbox.getMinY())
    bx1, by1 = min(fx1, clipBbox.getMaxX()), min(fy1, clipBbox.getMaxY())
    if bx0 > bx1 or by0 > by1:
        return None, L.geom.Box2I()
    bb = L.geom.Box2I(L.geom.Point2I(bx0, by0), L.geom.Point2I(bx1, by1))
    return arr[by0 - fy0:by1 - fy0 + 1, bx0 - fx0:bx1 - fx0 + 1], bb


def _psfStampBatchCached(psf, positions, clipBbox, taper=None):
    """Drop-in for `fitLib.psfStampBatch`: `_psfStampCached` for many positions at once.

    Same stamps and the same cache as `_psfStampCached` (identical keys), but the stamp-size,
    extended-source and brightness rules are looked up for all positions in one query each, plain
    cache misses are rendered in one C++ call (`fastKernels.renderStamps`) and cropped in C++
    (``cropStamps``).  Misses of extended sources or with the brightness term, and PSFs without
    the fast path, go through `_psfStampCached` one by one.
    """
    if L.psfStamp is not _psfStampCached:            # psfStamp patched (tests): honour it
        return _ORIG["psfStampBatch"](psf, positions, clipBbox, taper=taper)
    xy = np.asarray(positions, float).reshape(-1, 2)
    n = len(xy)
    if n == 0:
        return []
    ent = _STAMP_CACHE.get(id(psf))
    if ent is None or ent[0] is not psf:
        ent = (psf, OrderedDict())
        _STAMP_CACHE[id(psf)] = ent
    store = ent[1]
    half = np.full(n, -1, dtype=np.int64)
    if _SIZE_RULE["tree"] is not None:
        d, i = _SIZE_RULE["tree"].query(xy)
        near = d <= _SIZE_RULE["tol"]
        half[near] = np.asarray(_SIZE_RULE["half"])[i[near]].astype(np.int64)
    special = np.zeros(n, bool)                   # extended sources or the brightness term
    if _EXT_RULE["tree"] is not None:
        d, _ = _EXT_RULE["tree"].query(xy)
        special |= d <= 1e-6
    if _BF["prof"] is not None and _BF["tree"] is not None:
        d, _ = _BF["tree"].query(xy)
        special |= d <= _BF["tol"]
    fast = _fastFor(psf)
    hits = [None] * n
    miss = []
    for k in range(n):
        x, y = float(xy[k, 0]), float(xy[k, 1])
        if special[k] or fast is None:
            continue
        key = (x, y, taper, int(half[k]), 0.0, 0.0, 1.0, 0.0, "gauss")
        h = store.get(key)
        if h is None:
            miss.append((k, key))
        else:
            store.move_to_end(key)
            hits[k] = h
    if miss:
        from .fastKernels import renderStamps, _lib as _fkLib
        mk = np.array([k for k, _ in miss])
        st, x0, y0 = renderStamps(fast.kernel, xy[mk, 0], xy[mk, 1], fast.order, taper)
        hm = half[mk]
        if (hm > 0).any():
            if _fkLib is not None and hasattr(_fkLib, "cropStamps"):
                _fkLib.cropStamps(st, np.asarray(x0, dtype=np.int64), np.asarray(y0, dtype=np.int64),
                                  np.ascontiguousarray(xy[mk, 0]), np.ascontiguousarray(xy[mk, 1]), hm)
            else:
                for m in np.flatnonzero(hm > 0):
                    st[m] = _cropStamp(st[m], int(x0[m]), int(y0[m]), xy[mk[m], 0], xy[mk[m], 1],
                                       int(hm[m]))
        sny, snx = st.shape[1], st.shape[2]
        for m, (k, key) in enumerate(miss):
            h = (st[m], int(x0[m]), int(y0[m]), int(x0[m]) + snx - 1, int(y0[m]) + sny - 1)
            store[key] = h
            hits[k] = h
        while len(store) > STAMP_CACHE_MAX:
            store.popitem(last=False)
    cx0, cy0, cx1, cy1 = clipBbox.getMinX(), clipBbox.getMinY(), clipBbox.getMaxX(), clipBbox.getMaxY()
    out = []
    for k in range(n):
        h = hits[k]
        if h is None:                             # special cases: the scalar path
            a, bb = _psfStampCached(psf, xy[k, 0], xy[k, 1], clipBbox, taper)
            out.append((None, None) if a is None else
                       (a, (bb.getMinX(), bb.getMinY(), bb.getMaxX(), bb.getMaxY())))
            continue
        arr, fx0, fy0, fx1, fy1 = h
        bx0, by0, bx1, by1 = max(fx0, cx0), max(fy0, cy0), min(fx1, cx1), min(fy1, cy1)
        if bx0 > bx1 or by0 > by1:
            out.append((None, None))
        else:
            out.append((arr[by0 - fy0:by1 - fy0 + 1, bx0 - fx0:bx1 - fx0 + 1], (bx0, by0, bx1, by1)))
    return out


def _invDiag(M):
    """Return diag(M^-1) of a symmetric positive (semi)definite matrix."""
    try:
        c, low = cho_factor(M, lower=True, check_finite=False)
        Linv = solve_triangular(np.tril(c), np.eye(len(M)), lower=True, check_finite=False)
        return np.sum(Linv ** 2, axis=0)
    except (np.linalg.LinAlgError, ValueError):
        return np.diag(np.linalg.pinv(M))


def ampSnrFullFast(fit, noiseScale=1.0):
    """Return honest amplitude S/N values, computed block by block.

    Drop-in for `fitLib.ampSnrFull`: ``S/N = amp / sqrt(diag((A^T W A)^-1))``, inverted per
    independent group of overlapping sources with Cholesky instead of one dense pseudo-inverse.

    Parameters
    ----------
    fit : `dict`
        Joint fit (from `fitLib.jointPsfFitDiag`).
    noiseScale : `float`, optional
        Empirical noise scale dividing the S/N.

    Returns
    -------
    snr : `numpy.ndarray`
        S/N per source.
    """
    comps, var, good = fit["comps"], fit["variance"], fit["good"]
    n = len(comps)
    if fit.get("Aw") is not None and fit["Aw"].shape[1] == n:
        return _snrFromMatrix(fit["Aw"], fit["amps"], noiseScale)
    pix = -np.ones(good.shape, dtype=np.int64)
    idx = np.flatnonzero(good.ravel())
    pix.ravel()[idx] = np.arange(len(idx))
    R, C, V = [], [], []
    for j, c in enumerate(comps):
        if c is None:
            continue
        p = pix[c["ys"], c["xs"]]
        ok = (p >= 0) & (c["stamp"] != 0)
        w = 1.0 / np.sqrt(var[c["ys"], c["xs"]][ok])
        R.append(p[ok]); C.append(np.full(int(ok.sum()), j)); V.append(c["stamp"][ok] * w)
    if not R:
        return np.zeros(n)
    A = coo_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))),
                   shape=(len(idx), n)).tocsr()
    return _snrFromMatrix(A, fit["amps"], noiseScale)


def _snrFromMatrix(A, amps, noiseScale):
    """S/N per column of the weighted design matrix A (see `ampSnrFullFast`)."""
    n = A.shape[1]
    N = (A.T @ A).tocsr()
    _, lab = connected_components(N, directed=False)
    counts = np.bincount(lab)
    order = np.argsort(lab, kind="stable")
    starts = np.cumsum(counts) - counts
    d = N.diagonal()
    varAmp = np.full(n, np.inf)
    single = (counts[lab] == 1) & (d > 0)
    varAmp[single] = 1.0 / d[single]
    for c in np.flatnonzero(counts > 1):
        ii = order[starts[c]:starts[c] + counts[c]]
        varAmp[ii] = _invDiag(N[ii][:, ii].toarray())
    sig = np.sqrt(np.clip(varAmp, 1e-30, None)) * noiseScale
    return np.where(np.isfinite(sig), amps / sig, 0.0)


NNLS_MIN_SOURCES = 300            # below this lsq_linear is already fast (often 0 iterations)

# joint-fit solver state: chosen solver, settings of the sparse solver and running statistics
_SOLVER = {"name": "eigen", "tol": 1e-8, "maxIter": 5000, "maxActiveSet": 50, "warned": False,
           "stats": defaultdict(float)}
JOINT_SOLVERS = ("eigen", "normal", "scipy")


def setJointSolver(name="eigen", tol=None, maxIter=None, maxActiveSet=None):
    """Choose the solver used by every joint flux fit (the ``jointSolver`` option).

    ``runAdaptivePipeline`` calls this with the run's ``jointSolver``; call it yourself to switch
    solvers for functions used outside a run.

    Parameters
    ----------
    name : `str`, optional
        ``"eigen"`` (pipe_crowd's sparse Eigen LSCG with a non-negativity active set, see
        `lsst.meas.crowd.sparseSolver`), ``"normal"`` (dense normal-equation NNLS for >= 300
        sources, scipy ``lsq_linear`` below) or ``"scipy"`` (``lsq_linear`` always).
    tol : `float`, optional
        Sparse solver tolerance on ``||A^T r|| / ||A^T b||`` (default 1e-8).
    maxIter : `int`, optional
        Conjugate-gradient iterations per solve (default 5000).
    maxActiveSet : `int`, optional
        Solves in the active-set loop (default 50).
    """
    if name not in JOINT_SOLVERS:
        raise ValueError(f"jointSolver must be one of {JOINT_SOLVERS}, not {name!r}")
    _SOLVER["name"] = name
    for k, v in (("tol", tol), ("maxIter", maxIter), ("maxActiveSet", maxActiveSet)):
        if v is not None:
            _SOLVER[k] = v


def solverStats(reset=False, verbose=True):
    """Return (and print) the time spent in joint flux fits since the last reset.

    Parameters
    ----------
    reset : `bool`, optional
        Zero the counters after reading them.
    verbose : `bool`, optional
        Print a one-line summary.

    Returns
    -------
    stats : `dict`
        ``solver``, ``calls``, ``seconds``, ``maxSources``, ``cgIterations``, ``fallbacks``
        (sparse solves that did not converge and were redone by the "normal" path).
    """
    st = dict(_SOLVER["stats"])
    out = dict(solver=_SOLVER["name"], calls=int(st.get("calls", 0)),
               seconds=float(st.get("seconds", 0.0)), maxSources=int(st.get("maxSources", 0)),
               cgIterations=int(st.get("cgIterations", 0)), fallbacks=int(st.get("fallbacks", 0)))
    if verbose:
        print(f"joint fits ({out['solver']}): {out['calls']} solves, {out['seconds']:.2f} s, "
              f"up to {out['maxSources']} sources, {out['fallbacks']} fallbacks")
    if reset:
        _SOLVER["stats"].clear()
    return out


def _nnlsNormal(A, b):
    """Solve bounded (x >= 0) least squares exactly through the normal equations.

    With ``N = A^T A = R^T R``, ``||Ax - b||^2 = ||Rx - c||^2 + const`` (``c = R^-T A^T b``), so
    NNLS runs on an n x n problem instead of the (pixels x n) one.
    """
    from scipy.optimize import nnls
    N = (A.T @ A).toarray()
    r = A.T @ b
    s = np.sqrt(np.clip(np.diag(N), 1e-300, None))
    Ns = N / np.outer(s, s)
    Ns[np.diag_indices_from(Ns)] += 1e-10
    rs = r / s
    c, _ = cho_factor(Ns, lower=False, check_finite=False)
    Rm = np.triu(c)
    cc = solve_triangular(Rm.T, rs, lower=True, check_finite=False)
    x = solve_triangular(Rm, cc, lower=False, check_finite=False)
    if (x < 0).any():
        try:
            x, _ = nnls(Rm, cc, maxiter=50 * len(x))
        except TypeError:
            x, _ = nnls(Rm, cc)
    return np.where(np.diag(N) > 0, x / s, 0.0)


def _lsqLinearNormal(A, b, bounds, **kw):
    """Solve a joint fit the previous way: `_nnlsNormal` for >= 300 sources, else lsq_linear."""
    from scipy.optimize import OptimizeResult
    if A.shape[1] < NNLS_MIN_SOURCES:
        return _ORIG["lsq_linear"](A, b, bounds=bounds, **kw)
    try:
        x = _nnlsNormal(A, b)
    except Exception:
        return _ORIG["lsq_linear"](A, b, bounds=bounds, **kw)
    res = A @ x - b
    return OptimizeResult(x=x, status=1, nit=0, cost=0.5 * float(res @ res), success=True)


def _warmStart(n):
    """Starting fluxes for the joint fit now being solved, from the previous one (or None).

    `_jointFitWarm` records the positions being fitted and, afterwards, the fitted fluxes; a
    source starts from the flux of the previous fit's source within 0.5 px of it (0 if none).
    Only the starting point of the iterative solve changes, not its answer.
    """
    cur, last = _SOLVER.get("positions"), _SOLVER.get("last")
    if cur is None or last is None or len(cur[0]) > n or cur[1] != last[2] or not len(last[0]):
        return None
    d, k = cKDTree(last[0]).query(cur[0], distance_upper_bound=0.5)
    ok = np.isfinite(d)
    x0 = np.zeros(n)                       # columns after the sources (sky terms) start at 0
    x0[:len(cur[0])][ok] = np.clip(last[1][k[ok]], 0.0, None)
    return x0


def _jointFitWarm(exposure, psf, peakPositions, badBitmask, **kw):
    """`fitLib.jointPsfFitDiag`, recording positions and fluxes for the next solve's warm start."""
    xy = np.asarray(peakPositions, float).reshape(-1, 2)
    _SOLVER["positions"] = (xy, id(exposure))
    try:
        fit = _ORIG["jointPsfFitDiag"](exposure, psf, peakPositions, badBitmask, **kw)
    finally:
        _SOLVER["positions"] = None
    _SOLVER["last"] = (xy, np.asarray(fit["amps"], float).copy(), id(exposure))
    return fit


def _skyLevel(vals, sig=None):
    """Return the sky level of a set of pixels: their median, or with the pixels' noise ``sig``,
    the 25th percentile + 0.674 sigma (exact for Gaussian noise; positive outliers such as faint
    unmodelled stars move it much less than the median)."""
    if sig is None:
        return float(np.median(vals))
    return float(np.percentile(vals, 25.0) + 0.6745 * np.median(sig))


def _medianSkyPlane(resid, ok, block=32, minPix=64, clip=3.0, nIter=3, sig=None):
    """Fit a tilted plane to block medians of ``resid`` on the ``ok`` pixels.

    Medians make the sky robust to the positive tail of faint, unmodelled stars in crowded fields
    (a least-squares or clipped-mean fit is pulled up by it).  Blocks with fewer than ``minPix``
    usable pixels are skipped; the plane is fitted to the block medians weighted by their pixel
    counts, clipping blocks beyond ``clip`` x the robust scatter.  x and y are scaled to the image
    size and centred (as `refitBackgroundLowfit`).

    Parameters
    ----------
    resid : `numpy.ndarray`
        Image to fit (raw - model).
    ok : `numpy.ndarray` [`bool`]
        Usable pixels.
    block : `int`, optional
        Block size [px].
    minPix : `int`, optional
        Minimum usable pixels per block.
    clip : `float`, optional
        Block clipping threshold.
    nIter : `int`, optional
        Clipping iterations.

    Returns
    -------
    plane : `numpy.ndarray`
        The plane over the image (zeros if fewer than 3 blocks).
    coef : `numpy.ndarray`
        (level at the centre, change across the width, change across the height).
    nBlocks : `int`
        Blocks used.
    """
    ny, nx = resid.shape
    bx, by, med, cnt = [], [], [], []
    for y0 in range(0, ny, block):
        for x0 in range(0, nx, block):
            sub = ok[y0:y0 + block, x0:x0 + block]
            n = int(sub.sum())
            if n < minPix:
                continue
            yy, xx = np.nonzero(sub)
            med.append(_skyLevel(resid[y0:y0 + block, x0:x0 + block][sub],
                                 None if sig is None else sig[y0:y0 + block, x0:x0 + block][sub]))
            bx.append(x0 + xx.mean())
            by.append(y0 + yy.mean())
            cnt.append(n)
    coef = np.zeros(3)
    if len(med) >= 3:
        med, cnt = np.asarray(med), np.asarray(cnt, float)
        X = np.column_stack([np.ones(len(med)), (np.asarray(bx) - nx / 2) / max(nx, 1),
                             (np.asarray(by) - ny / 2) / max(ny, 1)])
        use = np.ones(len(med), bool)
        for _ in range(nIter):
            w = np.sqrt(cnt[use])
            coef = np.linalg.lstsq(X[use] * w[:, None], med[use] * w, rcond=None)[0]
            r = med - X @ coef
            s = 1.4826 * np.median(np.abs(r[use] - np.median(r[use])))
            new = np.abs(r) <= clip * max(s, 1e-12)
            if new.sum() < 3 or np.array_equal(new, use):
                break
            use = new
    yy, xx = np.mgrid[:ny, :nx]
    plane = coef[0] + coef[1] * (xx - nx / 2) / max(nx, 1) + coef[2] * (yy - ny / 2) / max(ny, 1)
    return plane, coef, int(len(med))


def _padLinear(grid, k=1):
    """Pad a 2-d grid by ``k`` cells on each side, extrapolating linearly (a plane stays a plane)."""
    ext = np.asarray(grid, float)
    for _ in range(k):
        ext = np.pad(ext, 1, mode="edge")
        if ext.shape[0] > 3:
            ext[0, :], ext[-1, :] = 2 * ext[1, :] - ext[2, :], 2 * ext[-2, :] - ext[-3, :]
        if ext.shape[1] > 3:
            ext[:, 0], ext[:, -1] = 2 * ext[:, 1] - ext[:, 2], 2 * ext[:, -2] - ext[:, -3]
    return ext


_SKY_EXT = {}   # the neighbouring detectors' border (set by detector.fitTiles; see skyExtension)


def _planeFit(a):
    """Coefficients (c0, cx, cy) of a least-squares plane c0 + cx x + cy y through ``a``'s finite
    pixels (x, y = array column, row)."""
    yy, xx = np.nonzero(np.isfinite(a))
    if len(yy) < 3:
        return np.zeros(3)
    A = np.column_stack([np.ones(len(yy)), xx, yy]).astype(float)
    return np.linalg.lstsq(A, a[yy, xx].astype(float), rcond=None)[0]


def _extendSkyInputs(bbox, resid, quiet, sig, bgSub=None):
    """Grow a tile's sky-mesh inputs by the neighbouring detectors' border (`_SKY_EXT`).

    Only the sides of the tile's fit box that lie on the detector edge are grown, by the border
    width.  There the border pixels (sky only: bad pixels and star cores dropped, on this
    detector's flux scale) stand in for ``resid``; the background already subtracted from this
    pass's image (``bgSub``, e.g. the plane refitted between passes) is extended to them as a
    plane, so they are on the same footing.

    Parameters
    ----------
    bbox : `lsst.geom.Box2I`
        The tile's fit box.
    resid, quiet, sig : `numpy.ndarray`
        The tile's sky-mesh inputs (raw - model, usable sky pixels, pixel sigma).
    bgSub : `numpy.ndarray`, optional
        Background already subtracted from this pass's image over the fit box.

    Returns
    -------
    inputs : `tuple` or `None`
        (resid, quiet, sig over the grown box, slices of the fit box in it, border pixels used);
        None if the tile is not on the detector edge or there is no border.
    """
    E = _SKY_EXT
    if not E:
        return None
    e = int(E["e"])
    dx0, dx1, dy0, dy1 = E["det"]
    X0, Y0, X1, Y1 = bbox.getMinX(), bbox.getMinY(), bbox.getMaxX(), bbox.getMaxY()
    gl, gr = (e if X0 <= dx0 else 0), (e if X1 >= dx1 else 0)
    gb, gt = (e if Y0 <= dy0 else 0), (e if Y1 >= dy1 else 0)
    if not (gl or gr or gb or gt):
        return None
    ex0, ey0 = X0 - gl - E["x0"], Y0 - gb - E["y0"]
    ny, nx = resid.shape
    NY, NX = ny + gb + gt, nx + gl + gr
    sl = (slice(ey0, ey0 + NY), slice(ex0, ex0 + NX))
    img, ok, var = E["img"][sl], E["ok"][sl], E["var"][sl]
    if img.shape != (NY, NX):
        return None
    inner = (slice(gb, gb + ny), slice(gl, gl + nx))
    residE = np.array(img, float)
    if bgSub is not None:                      # the subtracted background, extended as a plane
        c = _planeFit(np.asarray(bgSub, float))
        yy, xx = np.mgrid[-gb:ny + gt, -gl:nx + gr]
        residE = residE - (c[0] + c[1] * xx + c[2] * yy)
    quietE = np.array(ok, bool)
    sigE = np.sqrt(np.where(var > 0, var, np.inf))
    residE[inner], quietE[inner], sigE[inner] = resid, quiet, sig
    nExt = int(quietE.sum() - quiet.sum())
    if nExt <= 0:
        return None
    return residE, quietE, sigE, inner, nExt


def _medianSkyMesh(resid, ok, block=32, minPix=64, smooth=3, sig=None, centroids=False):
    """A smooth background surface from cell medians of ``resid`` on the ``ok`` pixels.

    The image is split into equal cells of about ``block`` px that cover it exactly.  Each cell
    gets the median of its usable pixels (robust to faint unmodelled stars); cells with fewer than
    ``minPix`` usable pixels (dense cores, masks) take the value of the nearest cell that has
    enough; the grid is median-filtered over ``smooth`` x ``smooth`` cells after a linear
    extension (a single noisy cell cannot make a bump, and a plane is left exactly as it is, edges
    included) and interpolated bilinearly between the cell centres, extrapolating linearly to the
    image edges.

    Parameters
    ----------
    resid : `numpy.ndarray`
        Image to fit (raw - model).
    ok : `numpy.ndarray` [`bool`]
        Usable pixels.
    block : `int`, optional
        Approximate cell size [px].
    minPix : `int`, optional
        Minimum usable pixels per cell.
    smooth : `int`, optional
        Median-filter size in cells (1 = none; odd).
    sig : `numpy.ndarray`, optional
        Pixel sigma: the cell level is then the 25th percentile + 0.674 sigma (`_skyLevel`).
    centroids : `bool`, optional
        Move each cell's level from its usable pixels' centroid to the cell centre along the
        grid's gradient (for cells only partly covered).

    Returns
    -------
    surface : `numpy.ndarray`
        The background over the image (zeros if no cell has enough pixels).
    grid : `numpy.ndarray`
        The smoothed cell values.
    nCells : `int`
        Cells with enough usable pixels.
    """
    from scipy.ndimage import distance_transform_edt, map_coordinates, median_filter
    ny, nx = resid.shape
    gy, gx = max(1, int(round(ny / block))), max(1, int(round(nx / block)))
    ey = np.linspace(0, ny, gy + 1).round().astype(int)
    ex = np.linspace(0, nx, gx + 1).round().astype(int)
    grid = np.full((gy, gx), np.nan)
    off = np.zeros((2, gy, gx))                 # centroid of a cell's pixels - its centre (y, x)
    for i in range(gy):
        for j in range(gx):
            sub = ok[ey[i]:ey[i + 1], ex[j]:ex[j + 1]]
            if sub.sum() >= minPix:
                cs = (slice(ey[i], ey[i + 1]), slice(ex[j], ex[j + 1]))
                grid[i, j] = _skyLevel(resid[cs][sub], None if sig is None else sig[cs][sub])
                if centroids:
                    py, px = np.nonzero(sub)
                    off[0, i, j] = py.mean() - (sub.shape[0] - 1) / 2.0
                    off[1, i, j] = px.mean() - (sub.shape[1] - 1) / 2.0
    have = np.isfinite(grid)
    if centroids and have.sum() >= 2 and np.abs(off).max() > 0:
        # a cell's level belongs to its pixels' centroid: move it to the cell centre along the
        # grid's gradient (cells only partly covered, e.g. a border beyond a gap between detectors)
        sy = (ey[-1] - ey[0]) / gy
        sx = (ex[-1] - ex[0]) / gx
        g0 = np.where(have, grid, np.nanmedian(grid))
        for _ in range(6):                      # each round cuts the error by ~off / cell size
            gy_, gx_ = (np.gradient(g0, sy, axis=0) if gy > 1 else np.zeros_like(g0),
                        np.gradient(g0, sx, axis=1) if gx > 1 else np.zeros_like(g0))
            g0 = np.where(have, grid - gy_ * off[0] - gx_ * off[1], g0)
        grid = np.where(have, g0, np.nan)
    nCells = int(have.sum())
    if nCells == 0:
        return np.zeros((ny, nx)), np.zeros((gy, gx)), 0
    if not have.all():                    # fill from the nearest cell with a value
        _, (iy, ix) = distance_transform_edt(~have, return_indices=True)
        grid = grid[iy, ix]
    if smooth > 1:
        k = int(smooth) // 2
        grid = median_filter(_padLinear(grid, k), size=smooth)[k:-k, k:-k]
    # interpolate between the true cell centres, with one extra (extrapolated) cell on each side
    cy = (ey[:-1] + ey[1:] - 1) / 2.0
    cx = (ex[:-1] + ex[1:] - 1) / 2.0
    sy = cy[1] - cy[0] if gy > 1 else float(ny)
    sx = cx[1] - cx[0] if gx > 1 else float(nx)
    cyE = np.concatenate([[cy[0] - sy], cy, [cy[-1] + sy]])
    cxE = np.concatenate([[cx[0] - sx], cx, [cx[-1] + sx]])
    fy = np.interp(np.arange(ny), cyE, np.arange(gy + 2))
    fx = np.interp(np.arange(nx), cxE, np.arange(gx + 2))
    FY, FX = np.meshgrid(fy, fx, indexing="ij")
    surface = map_coordinates(_padLinear(grid, 1), [FY, FX], order=1, mode="nearest")
    return surface, grid, nCells


def _unboundedColumns(bounds, n):
    """Classify lsq_linear bounds: x >= 0 or free per column (lower bound 0 or -inf, no upper
    bound) -> the mask of free columns (all False: plain non-negative); anything else -> None."""
    try:
        lb, ub = bounds
        lb = np.broadcast_to(np.asarray(lb, dtype=float), (n,))
        ub = np.broadcast_to(np.asarray(ub, dtype=float), (n,))
    except (TypeError, ValueError):
        return None
    if not np.all(np.isposinf(ub)):
        return None
    free = np.isneginf(lb)
    if not np.all((lb == 0) | free):
        return None
    return free


def _lsqLinearEigen(A, b, bounds, **kw):
    """Solve a joint fit with the sparse Eigen LSCG solver; "normal" path if it cannot."""
    from scipy.optimize import OptimizeResult
    from .sparseSolver import HAVE_SPARSE_SOLVER, solveSparse
    if not HAVE_SPARSE_SOLVER:
        if not _SOLVER["warned"]:
            print("  jointSolver='eigen' but the C++ sparse solver is not built (needs Eigen; "
                  "rebuild with scons or setup.py) -- using jointSolver='normal'")
            _SOLVER["warned"] = True
        return _lsqLinearNormal(A, b, bounds, **kw)
    free = _unboundedColumns(bounds, A.shape[1])
    r = solveSparse(A, b, nonNegative=True, x0=_warmStart(A.shape[1]), tol=_SOLVER["tol"],
                    maxIter=_SOLVER["maxIter"], maxActiveSet=_SOLVER["maxActiveSet"],
                    unbounded=free if free is not None and free.any() else None)
    _SOLVER["stats"]["cgIterations"] += r.cgIterations
    if not r.converged:
        _SOLVER["stats"]["fallbacks"] += 1
        print(f"  sparse solver did not converge ({r.activeSetIterations} solves, "
              f"{r.cgIterations} CG iterations, error {r.cgError:.1e}) -- redone with 'normal'")
        return _lsqLinearNormal(A, b, bounds, **kw)
    res = A @ r.x - b
    return OptimizeResult(x=r.x, status=1, nit=r.cgIterations, cost=0.5 * float(res @ res),
                          success=True)


def _lsqLinearFast(A, b, bounds=(-np.inf, np.inf), **kw):
    """Drop-in for scipy's lsq_linear that solves non-negative joint fits with the chosen solver.

    The solver is ``_SOLVER["name"]`` (the ``jointSolver`` option, `setJointSolver`); anything
    other than a sparse, non-negative problem goes to scipy's lsq_linear unchanged.
    """
    from scipy.sparse import issparse
    free = _unboundedColumns(bounds, A.shape[1]) if issparse(A) else None
    if free is None:                       # not a (partly) non-negative sparse problem
        return _ORIG["lsq_linear"](A, b, bounds=bounds, **kw)
    t0 = time.perf_counter()
    try:
        if _SOLVER["name"] == "eigen":
            return _lsqLinearEigen(A, b, bounds, **kw)
        if _SOLVER["name"] == "scipy" or free.any():   # the "normal" NNLS has no free columns
            return _ORIG["lsq_linear"](A, b, bounds=bounds, **kw)
        return _lsqLinearNormal(A, b, bounds, **kw)
    finally:
        st = _SOLVER["stats"]
        st["calls"] += 1
        st["seconds"] += time.perf_counter() - t0
        st["maxSources"] = max(st["maxSources"], A.shape[1])


def profile(fn, *args, top=30, **kw):
    """Run a function under cProfile and print where the time goes.

    For example ``runs = crowd.profile(crowd.runSessionGaia, sess, cfg, maxOuter=2)``.

    Parameters
    ----------
    fn : callable
        Function to profile.
    *args
        Positional arguments of ``fn``.
    top : `int`, optional
        Number of entries printed.
    **kw
        Keyword arguments of ``fn``.

    Returns
    -------
    result : `object`
        What ``fn`` returned.
    """
    import cProfile
    import pstats
    pr = cProfile.Profile()
    pr.enable()
    try:
        return fn(*args, **kw)
    finally:
        pr.disable()
        st = pstats.Stats(pr)
        st.strip_dirs()
        print("\n===== most time spent INSIDE these functions (tottime) =====")
        st.sort_stats("tottime").print_stats(top)
        print("\n===== pipeline steps incl. everything they call (cumulative) =====")
        st.sort_stats("cumulative").print_stats(r"cutout_|lsq|detect|computeImage|nnls", top)


_FAST = {"on": True, "cache": {}, "verbose": True}   # fast C++/NumPy stamps for constant PSFs


def _fastFor(psf):
    """Return a validated FastPsf for a spatially constant PSF, else None (cached per PSF)."""
    if not _FAST["on"]:
        return None
    ent = _FAST["cache"].get(id(psf))
    if ent is not None and ent[0] is psf:
        return ent[1]
    from .fastKernels import FastPsf, HAVE_CXX
    fast = None
    try:
        c = psf.getAveragePosition()
        cx, cy = c.getX(), c.getY()
        fast = FastPsf(psf.computeKernelImage(c).array)

        def ref(x, y):
            arr, bb = _ORIG["psfStamp"](psf, x, y, _HUGE, taper=None)
            return arr, (bb.getMinX(), bb.getMinY())

        pos = [(cx + 0.31, cy - 0.17), (cx - 57.45, cy + 33.62), (cx + 81.08, cy + 90.49),
               (cx - 120.5, cy - 64.27)]
        ok, worst = fast.validate(ref, pos)
        if _FAST["verbose"]:
            print(f"  fast PSF stamps ({'C++' if HAVE_CXX else 'NumPy'}): "
                  + (f"ON (max difference to psf.computeImage {worst:.1e} of the peak)" if ok else
                     f"off for this PSF (differs from psf.computeImage by {worst:.1e} of the peak "
                     f"-- spatially varying PSF?)"))
        if not ok:
            fast = None
    except Exception as e:                   # PSF types without these methods etc.
        if _FAST["verbose"]:
            print(f"  fast PSF stamps: off ({type(e).__name__}: {e})")
        fast = None
    _FAST["cache"][id(psf)] = (psf, fast)
    return fast


def _box(b):
    """Convert (xmin, ymin, xmax, ymax) into an `lsst.geom.Box2I`."""
    return L.geom.Box2I(L.geom.Point2I(int(b[0]), int(b[1])), L.geom.Point2I(int(b[2]), int(b[3])))


def _rawPsfStamp(psf, x, y, taper):
    """Return the full PSF stamp at (x, y): fast path for constant PSFs, else psf.computeImage."""
    fast = _fastFor(psf)
    if fast is not None:
        arr, b = fast.stamp(x, y, (-10 ** 8, -10 ** 8, 10 ** 8, 10 ** 8), taper)
        return arr, _box(b)
    return _ORIG["psfStamp"](psf, x, y, _HUGE, taper=taper)


def _psfDerivativesFast(psf, x, y, bboxClip, eps=0.25):
    """Drop-in for `fitLib.computePsfDerivatives` that uses the fast path when possible."""
    fast = _fastFor(psf)
    if fast is None:
        return _ORIG["computePsfDerivatives"](psf, x, y, bboxClip, eps)
    clip = (bboxClip.getMinX(), bboxClip.getMinY(), bboxClip.getMaxX(), bboxClip.getMaxY())
    dx, dy, b = fast.derivatives(x, y, clip, eps)
    if dx is None:
        return None, None, L.geom.Box2I()
    return dx, dy, _box(b)


def enableSpeedups():
    """Patch fitLib with the cached / fast PSF stamps, fast S/N and fast NNLS (idempotent).

    Called by the pipeline itself; also speeds up fitLib's own `fitLib.runCutoutPipeline`.
    """
    global _HUGE
    if "psfStamp" not in _ORIG:
        _ORIG["psfStamp"] = L.psfStamp
        _ORIG["ampSnrFull"] = L.ampSnrFull
        _ORIG["lsq_linear"] = L.lsq_linear
        _ORIG["computePsfDerivatives"] = L.computePsfDerivatives
        _ORIG["jointPsfFitDiag"] = L.jointPsfFitDiag
        _ORIG["psfStampBatch"] = L.psfStampBatch
        _HUGE = L.geom.Box2I(L.geom.Point2I(-10 ** 8, -10 ** 8), L.geom.Extent2I(2 * 10 ** 8, 2 * 10 ** 8))
    L.psfStamp = _psfStampCached
    L.ampSnrFull = ampSnrFullFast
    L.lsq_linear = _lsqLinearFast
    L.computePsfDerivatives = _psfDerivativesFast
    L.jointPsfFitDiag = _jointFitWarm
    L.psfStampBatch = _psfStampBatchCached


def disableSpeedups():
    """Undo `enableSpeedups` and empty the caches."""
    if "psfStamp" in _ORIG:
        L.psfStamp = _ORIG["psfStamp"]
        L.ampSnrFull = _ORIG["ampSnrFull"]
        L.lsq_linear = _ORIG["lsq_linear"]
        L.computePsfDerivatives = _ORIG["computePsfDerivatives"]
        L.jointPsfFitDiag = _ORIG["jointPsfFitDiag"]
        L.psfStampBatch = _ORIG["psfStampBatch"]
    _FAST["cache"].clear()
    _SOLVER["last"] = None
    clearStampCache()


# =====================================================================
# Source state: positions + Gaia bookkeeping, kept aligned through every filter
# =====================================================================
def _state(xy=None, fromGaia=False, gaia=None, gmag=None):
    """Return a new source state.

    Keys: ``xy`` (N, 2) positions, ``fromGaia`` (started from a Gaia position), ``ext``
    (extended-source size, 0 = point source), ``g`` (Gaia G), ``ref`` (Gaia reference
    position), ``gaia`` (catalogue row), ``uid`` (unique id) and ``nextUid``; all arrays stay
    aligned through every filter.
    """
    xy = np.asarray(xy if xy is not None else np.zeros((0, 2)), float).reshape(-1, 2)
    n = len(xy)
    g = np.full(n, np.nan) if gmag is None else np.asarray(gmag, float).reshape(n)
    return dict(xy=xy.copy(), fromGaia=np.full(n, bool(fromGaia)), ext=np.zeros(n), g=g,
                ref=xy.copy() if fromGaia else np.full((n, 2), np.nan),
                gaia=(np.asarray(gaia, np.int64) if gaia is not None else np.full(n, -1, np.int64)),
                uid=np.arange(n, dtype=np.int64), nextUid=n)


def _take(S, keep):
    """Return the source state restricted to ``keep`` (index or boolean array)."""
    keep = np.asarray(keep)
    out = {k: S[k][keep] for k in ("xy", "fromGaia", "ext", "g", "ref", "gaia", "uid")}
    out["nextUid"] = S["nextUid"]
    return out


def _nearBrightFakes(S, amps, snr, bright, radius, maxRatio):
    """Return a mask of the non-Gaia sources that may be fakes around bright stars.

    A source is flagged when it did not start from Gaia, is not bright itself, lies within
    ``radius`` px of a bright star and has less than ``maxRatio`` of that star's flux: the leftover
    light of a bright star fitted without its correction terms is found as such faint "sources".
    """
    n = len(S["xy"])
    out = np.zeros(n, bool)
    bi = np.flatnonzero(bright)
    if n == 0 or len(bi) == 0 or radius <= 0:
        return out
    from scipy.spatial import cKDTree
    tree = cKDTree(S["xy"][bi])
    for j in np.flatnonzero(~np.asarray(S["fromGaia"], bool) & ~bright):
        for b in tree.query_ball_point(S["xy"][j], radius):
            if amps[j] < maxRatio * amps[bi[b]]:
                out[j] = True
                break
    return out


def _add(S, xyNew):
    """Return the source state with non-Gaia sources appended at ``xyNew``."""
    xyNew = np.asarray(xyNew, float).reshape(-1, 2)
    m = len(xyNew)
    out = dict(xy=np.vstack([S["xy"], xyNew]), fromGaia=np.concatenate([S["fromGaia"], np.zeros(m, bool)]),
               ext=np.concatenate([S["ext"], np.zeros(m)]),
               g=np.concatenate([S["g"], np.full(m, np.nan)]),
               ref=np.vstack([S["ref"], np.full((m, 2), np.nan)]),
               gaia=np.concatenate([S["gaia"], np.full(m, -1, np.int64)]),
               uid=np.concatenate([S["uid"], S["nextUid"] + np.arange(m)]),
               nextUid=S["nextUid"] + m)
    return out


def _xy(S):
    """Return the source positions as a list of (x, y) tuples."""
    return [tuple(p) for p in S["xy"]]


def _clampToGaia(S, maxDrift):
    """Pull sources started from Gaia back to within ``maxDrift`` px of their Gaia position (in place)."""
    if not maxDrift or not S["fromGaia"].any():
        return
    s = S["fromGaia"]
    d = S["xy"][s] - S["ref"][s]
    r = np.hypot(d[:, 0], d[:, 1])
    over = r > maxDrift
    d[over] *= (maxDrift / r[over])[:, None]
    S["xy"][s] = S["ref"][s] + d


def estimateGaiaOffset(exposure, S, fwhm, badBitmask, noise, minPeakSnr=20.0,
                       minStars=5, verbose=True):
    """Measure the global offset between the image and the Gaia positions.

    The median (data centroid - Gaia position) of bright, unsaturated, fairly isolated Gaia sources,
    from background-subtracted windowed centroids.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The cutout.
    S : `dict`
        Source state with the Gaia starting positions (see ``_state``).
    fwhm : `float`
        PSF FWHM [px].
    badBitmask : `int`
        Mask bits of pixels to ignore.
    noise : `float`
        Typical pixel noise.
    minPeakSnr : `float`, optional
        Minimum peak S/N of a star used.
    minStars : `int`, optional
        Minimum number of stars; otherwise no offset is applied.
    verbose : `bool`, optional
        Print the result.

    Returns
    -------
    dx, dy : `float`
        Offset (data - Gaia) [px]; 0 if too few stars.
    nUsed : `int`
        Number of stars used.
    """
    data = exposure.image.array
    bad = (exposure.mask.array & badBitmask) != 0
    bb = exposure.getBBox()
    X0, Y0 = bb.getMinX(), bb.getMinY()
    ny, nx = data.shape
    hw = max(3, int(round(1.25 * fwhm)))
    d = []
    others = cKDTree(S["xy"]) if len(S["xy"]) > 1 else None
    for x, y in S["xy"][S["fromGaia"]]:
        ix, iy = int(round(x)) - X0, int(round(y)) - Y0
        if not (hw <= ix < nx - hw and hw <= iy < ny - hw):
            continue
        if others is not None and len(others.query_ball_point([x, y], 1.5 * fwhm)) > 1:
            continue
        st = data[iy - hw:iy + hw + 1, ix - hw:ix + hw + 1]
        if bad[iy - hw:iy + hw + 1, ix - hw:ix + hw + 1].any():
            continue
        border = np.concatenate([st[0], st[-1], st[:, 0], st[:, -1]])
        w = np.clip(st - np.median(border), 0, None)
        if w.max() < minPeakSnr * noise or w.sum() <= 0:
            continue
        yy, xx = np.mgrid[-hw:hw + 1, -hw:hw + 1]
        cx = (xx * w).sum() / w.sum() + ix + X0
        cy = (yy * w).sum() / w.sum() + iy + Y0
        d.append((cx - x, cy - y))
    if len(d) < minStars:
        if verbose:
            print(f"  Gaia offset: only {len(d)} usable stars -- not applied")
        return 0.0, 0.0, len(d)
    d = np.array(d)
    med = np.median(d, axis=0)
    mad = 1.4826 * np.median(np.abs(d - med), axis=0) / np.sqrt(len(d))
    if verbose:
        print(f"  Gaia offset (data - Gaia) from {len(d)} stars: dx={med[0]:+.3f}+/-{mad[0]:.3f}, "
              f"dy={med[1]:+.3f}+/-{mad[1]:.3f} px")
    return float(med[0]), float(med[1]), len(d)


# =====================================================================
# Index-preserving versions of the cleaning steps (Gaia sources protected)
# =====================================================================
def _fit(exposure, psf, S, badBitmask, varModel, fitkw):
    """Run the joint fit of the source state's positions (extended sources broadened).

    With ``fitkw["skyTerms"]``, the sky fitted together with the fluxes is subtracted from the
    exposure's image (in place) and from the model, so everything after sees background-subtracted
    data and a sources-only model.
    """
    _setExtRule(S)
    fit = L.jointPsfFitDiag(exposure, psf, _xy(S), badBitmask, varModel=varModel, **fitkw)
    if fit.get("skyImage") is not None:
        img = exposure.image.array
        img -= fit["skyImage"].astype(img.dtype)
        fit["modelFull"] = fit["modelFull"] - fit["skyImage"]
    return fit


def _refineSubset(exposure, psf, S, fit, idx, maxShift, minAmp, freezeSep, psfSigma):
    """Make one Gauss-Newton position step for the sources ``idx`` against the current residual.

    Sources fainter than ``minAmp``, extended ones and ones with a brighter neighbour within
    ``freezeSep`` stay put.  Returns the new positions of all sources.  The per-source loop runs
    in C++ (``refineCentroids``) when the fast PSF stamps are in use; otherwise in Python
    (`_refineSubsetPython`, the same steps).
    """
    fast = _fastFor(psf)
    lib = _fkLib()
    if (fast is None or lib is None or not hasattr(lib, "refineCentroids")
            or L.psfStamp is not _psfStampCached
            or L.computePsfDerivatives is not _psfDerivativesFast):
        return _refineSubsetPython(exposure, psf, S, fit, idx, maxShift, minAmp, freezeSep, psfSigma)
    eb = exposure.getBBox()
    X0, Y0 = eb.getMinX(), eb.getMinY()
    amps, xy = fit["amps"], S["xy"]
    new = xy.copy()
    idx = np.asarray(idx, dtype=np.int64).ravel()
    cand = idx[(amps[idx] >= minAmp) & ~(S["ext"][idx] > 0)]
    if len(xy) > 1 and freezeSep and len(cand):   # a brighter source within freezeSep: stay put
        tree = cKDTree(xy)
        pairs = tree.query_ball_point(xy[cand], freezeSep)
        frozen = np.array([any(k != j and amps[k] > amps[j] for k in p) for j, p in zip(cand, pairs)],
                          dtype=bool)
        cand = cand[~frozen]
    if not len(cand):
        return new
    R2 = (2.5 * psfSigma) ** 2
    rWin = int(np.ceil(np.sqrt(R2))) + 1
    stamps = _psfStampBatchCached(psf, xy[cand], eb, taper=L.WING_TAPER)
    views = [None if a is None else (a, b[0] - X0, b[1] - Y0) for a, b in stamps]
    resid = exposure.image.array - fit["modelFull"]
    nx_, ny_, moved = lib.refineCentroids(
        fast.kernel, int(fast.order), 0.25, np.ascontiguousarray(xy[cand, 0]),
        np.ascontiguousarray(xy[cand, 1]), np.ascontiguousarray(amps[cand], dtype=float), views,
        np.ascontiguousarray(resid, dtype=float),
        np.ascontiguousarray(fit["variance"], dtype=float),
        np.ascontiguousarray(fit["good"], dtype=np.uint8), X0, Y0, float(R2), rWin, float(maxShift))
    m = moved.astype(bool)
    new[cand[m], 0] = nx_[m]
    new[cand[m], 1] = ny_[m]
    return new


def _fkLib():
    """The C++ extension module, or None."""
    from .fastKernels import _lib
    return _lib


def _refineSubsetPython(exposure, psf, S, fit, idx, maxShift, minAmp, freezeSep, psfSigma):
    """`_refineSubset` in Python (no fast stamps or no C++ extension; the tests' reference)."""
    eb = exposure.getBBox()
    data, var, good, amps = exposure.image.array, fit["variance"], fit["good"], fit["amps"]
    resid = data - fit["modelFull"]
    xy = S["xy"]
    new = xy.copy()
    tree = cKDTree(xy) if len(xy) > 1 else None
    R2 = (2.5 * psfSigma) ** 2
    rWin = int(np.ceil(np.sqrt(R2))) + 1
    for j in idx:
        a = amps[j]
        if a < minAmp or S["ext"][j] > 0:
            continue
        x, y = xy[j]
        if tree is not None and freezeSep:
            if any(k != j and amps[k] > a for k in tree.query_ball_point(xy[j], freezeSep)):
                continue
        # only pixels within sqrt(R2) of the source are fitted: render the derivatives over a
        # window just covering them (identical values, far fewer pixels than the full stamp)
        # (clipped to the exposure with integers: no Box2I.clip between boxes of possibly
        # different types, e.g. a test exposure's box under the real stack)
        ix, iy = int(np.floor(x)), int(np.floor(y))
        wx0, wy0 = max(ix - rWin, eb.getMinX()), max(iy - rWin, eb.getMinY())
        wx1, wy1 = min(ix + rWin + 1, eb.getMaxX()), min(iy + rWin + 1, eb.getMaxY())
        if wx0 > wx1 or wy0 > wy1:
            continue
        win = L.geom.Box2I(L.geom.Point2I(wx0, wy0), L.geom.Point2I(wx1, wy1))
        dpdx, dpdy, bb = L.computePsfDerivatives(psf, x, y, win)
        if dpdx is None:
            continue
        ys, xs = L.bboxToSlices(bb, eb)
        yy, xx = np.mgrid[bb.getMinY():bb.getMaxY() + 1, bb.getMinX():bb.getMaxX() + 1]
        g = good[ys, xs] & (((xx - x) ** 2 + (yy - y) ** 2) < R2)
        if g.sum() < 10:
            continue
        Pm, _ = L.psfStamp(psf, x, y, bb, taper=L.WING_TAPER)
        if Pm is None or Pm.shape != dpdx.shape:
            continue
        w = 1.0 / np.sqrt(var[ys, xs][g])
        J = np.column_stack([Pm[g], a * dpdx[g], a * dpdy[g]]) * w[:, None]
        try:
            delta, *_ = np.linalg.lstsq(J, resid[ys, xs][g] * w, rcond=None)
        except np.linalg.LinAlgError:
            continue
        new[j] = (x + np.clip(delta[1], -maxShift, maxShift),
                  y + np.clip(delta[2], -maxShift, maxShift))
    return new


def _lowCoverage(fit, xy, minCoverage, satNear, X0, Y0):
    """Sources with less than ``minCoverage`` of their PSF stamp's light on usable pixels.

    Such a source (centred on or beside masked detector edges, bleed trails or bad columns) has a
    flux and correction terms constrained by a few pixels and makes nonsense of the model there.
    Sources within ``satNear`` (near saturated pixels, whose cores are masked by design) are
    exempt.  Positions are those the fit used (``fit['comps']``).
    """
    n = len(xy)
    out = np.zeros(n, bool)
    if not minCoverage or fit is None or "comps" not in fit or "good" not in fit:
        return out
    good = fit["good"]
    ny, nx = good.shape
    for j, c in enumerate(fit["comps"][:n]):
        if c is None:
            continue
        ix, iy = int(round(xy[j, 0])) - X0, int(round(xy[j, 1])) - Y0
        if 0 <= iy < ny and 0 <= ix < nx and satNear[iy, ix]:
            continue
        st = np.clip(c["stamp"], 0, None)
        tot = st.sum()
        if tot > 0 and (st * good[c["ys"], c["xs"]]).sum() < minCoverage * tot:
            out[j] = True
    return out


def _pruneMerge(fit, S, minSnr, minSep, bright, nearSep, nearSnr, protect,
                inZone=None, zoneSnr=None):
    """Prune low-S/N sources and merge close pairs, keeping the bookkeeping; return (alive, positions).

    Protected (Gaia) sources are never pruned; a non-protected source within ``minSep`` of a
    protected one is absorbed by it.
    """
    var, amps, good = fit["variance"], fit["amps"], fit["good"]
    xy = S["xy"].copy()
    n = len(xy)
    snr = np.zeros(n)
    for j, c in enumerate(fit["comps"]):
        if c is None:
            continue
        g = good[c["ys"], c["xs"]]
        snr[j] = amps[j] * np.sqrt(np.sum(c["stamp"][g] ** 2 / var[c["ys"], c["xs"]][g]))
    thresh = np.full(n, float(minSnr))
    if nearSep and bright is not None and np.any(bright):
        dd, _ = cKDTree(xy[bright]).query(xy)
        near = (dd > 0.5) & (dd < nearSep)
        thresh[near] = np.maximum(thresh[near], nearSnr)
    nZoneLow = 0
    if inZone is not None and zoneSnr and inZone.any():
        thresh[inZone] = np.maximum(thresh[inZone], zoneSnr)
        nZoneLow = int((inZone & (snr < thresh) & ~S["fromGaia"]).sum())
    prot = S["fromGaia"] if protect else np.zeros(n, bool)
    alive = (snr >= thresh) | prot
    nLow = int((~alive).sum())
    tree = cKDTree(S["xy"]) if n else None
    for a in np.lexsort((-amps, ~prot)):          # protected first, then brightest first
        if not alive[a]:
            continue
        for b in tree.query_ball_point(S["xy"][a], minSep):
            if b == a or not alive[b] or prot[b]:
                continue
            if not prot[a] and amps[a] + amps[b] > 0:
                xy[a] = (amps[a] * xy[a] + amps[b] * xy[b]) / (amps[a] + amps[b])
            alive[b] = False
    print(f"  prune/merge: {n} -> {int(alive.sum())} ({nLow} low S/N"
          + (f", of which {nZoneLow} in saturated-star zones" if nZoneLow else "")
          + f", {n - nLow - int(alive.sum())} merged)")
    return alive, xy


def _eliminateWeak(exposure, psf, S, fit, badBitmask, P, fitkw, fwhm=None):
    """Backward elimination on the honest S/N for non-Gaia sources (Gaia sources are kept)."""
    n0 = len(S["xy"])
    rounds = 0
    scale = L.empiricalNoiseScale(fit, exposure)
    minSnr = P["minSnr"]
    for _ in range(40):
        n = len(S["xy"])
        if n <= 1:
            break
        snr = ampSnrFullFast(fit, scale)
        cand = ~S["fromGaia"] if P["protectGaia"] else np.ones(n, bool)
        weak = np.flatnonzero(cand & (snr < minSnr))
        if len(weak) == 0:
            break
        rounds += 1
        hopeless = snr[weak] < P["hopelessFrac"] * minSnr
        isolated = np.ones(len(weak), bool)          # no other weak source nearby: removing
        if fwhm and len(weak) > 1:                   # it barely changes anyone else's S/N
            cnt = np.array([len(l) for l in cKDTree(S["xy"][weak]).query_ball_point(
                S["xy"][weak], 2.0 * fwhm)])
            isolated = cnt <= 1
        rest = weak[~(hopeless | isolated)]
        rest = rest[np.argsort(snr[rest])][:int(np.ceil(P["elimDropFrac"] * len(rest)))]
        drop = np.concatenate([weak[hopeless | isolated], rest])[:n - 1]
        keep = np.ones(n, bool)
        keep[drop] = False
        S = _take(S, keep)
        fit = _fit(exposure, psf, S, badBitmask, fit["modelFull"], fitkw)
    print(f"  eliminateWeak: noiseScale={scale:.2f}, {n0} -> {len(S['xy'])} sources in "
          f"{rounds} round(s) (honest S/N>={minSnr:g}{', Gaia protected' if P['protectGaia'] else ''})")
    return S, fit


def _shapeCut(exposure, psf, S, fit, badBitmask, P, fitkw, dropFrac=0.25, maxRounds=15,
              judgeUids=None, psfSigma=None):
    """Remove non-PSF-like non-Gaia sources; too-broad ones become extended sources if allowed.

    ``judgeUids``: only these sources are judged (None = all non-Gaia point sources).
    """
    kw = dict(P["shapeKwargs"] or {})
    mkw = {k: kw.pop(k) for k in ("bgSigma", "widthScales", "minPix") if k in kw}
    if not P["shapeSnrTest"]:
        kw["minSnrLocal"] = 1e-3
    n0, rejected, nExt = len(S["xy"]), [], 0
    why = dict(snr=0, chi2=0, width=0, contrast=0)
    scale = L.empiricalNoiseScale(fit, exposure)
    pscale = L.empiricalNoiseScale(fit, exposure, matched=False)
    for _ in range(maxRounds):
        n = len(S["xy"])
        ok = (S["ext"] == 0) & (~S["fromGaia"] if P["protectGaia"] else True)
        if judgeUids is not None:
            ok &= np.isin(S["uid"], list(judgeUids))
        cand = np.flatnonzero(ok)
        if n <= 1 or len(cand) == 0:
            break
        sub = dict(fit, comps=[fit["comps"][j] for j in cand])
        m = L.shapeMetrics(exposure, psf, [tuple(S["xy"][j]) for j in cand], sub,
                           noiseScale=scale, chi2Scale=pscale, **mkw)
        fail, score, flags = L.judgeShape(m, **kw)
        bad = np.flatnonzero(fail)
        if len(bad) == 0:
            break
        broad = (flags["width"] & ~flags["chi2"] & ~flags["contrast"] &
                 (np.nan_to_num(m["bestScale"]) > 1.0))
        if P["keepExtended"] and psfSigma and broad[bad].any():
            conv = bad[broad[bad]]
            S["ext"][cand[conv]] = psfSigma * np.sqrt(np.clip(m["bestScale"][conv] ** 2 - 1, 0.05, None))
            nExt += len(conv)
            bad = bad[~broad[bad]]
            if len(bad) == 0:
                fit = _fit(exposure, psf, S, badBitmask, fit["modelFull"], fitkw)
                continue
        order = bad[np.argsort(-score[bad])]
        sel = order[:min(max(1, int(np.ceil(dropFrac * len(bad)))), n - 1)]
        for i in sel:
            for k in why:
                why[k] += int(flags[k][i])
        drop = cand[sel]
        rejected += [(S["xy"][j][0], S["xy"][j][1], float(score[i])) for j, i in zip(drop, sel)]
        keep = np.ones(n, bool)
        keep[drop] = False
        S = _take(S, keep)
        fit = _fit(exposure, psf, S, badBitmask, fit["modelFull"], fitkw)
    print(f"  shape cut: {n0} -> {len(S['xy'])} ({len(rejected)} removed, {nExt} kept as extended; "
          f"removed for chi2 {why['chi2']}, width {why['width']}, contrast {why['contrast']}"
          + (f", S/N {why['snr']}" if P["shapeSnrTest"] else "") + ")")
    return S, fit, rejected


def _satlike(exposure):
    """Return the SAT (and NEARSAT, if present) pixels of an exposure."""
    m = exposure.mask
    out = (m.array & m.getPlaneBitMask("SAT")) != 0
    try:
        out |= (m.array & m.getPlaneBitMask("NEARSAT")) != 0
    except Exception:
        pass
    return out


def trailWingMask(image, mask, trailBits, maxGrow=10, minLen=30, nSigma=3.0, maxExtend=60):
    """Pixels beside masked bleed trails that still carry trail light (data-driven).

    Every masked region (``trailBits``) at least ``minLen`` px long and three times longer than
    wide is a trail, along its columns or its rows.  Beside it, at 1, 2, ... ``maxGrow`` px from
    its edge in every line, the median of the data along the trail is compared with the median of
    a reference band further out (``maxGrow`` + 3 .. + 8 px); the trail is widened, on each side,
    by the offsets that are in a row significantly brighter than the reference (stars on the
    trail hardly move the medians).  Beyond each end, line by line, the trail's columns (with
    their wings) are compared with bands of sky on both sides of them, and the trail is extended
    while they stay significantly brighter (up to ``maxExtend`` px): the bleed continues past the
    saturated pixels; the extension covers the wings too.

    Parameters
    ----------
    image : `numpy.ndarray`
        Data.
    mask : `numpy.ndarray` [`int`]
        Mask bits.
    trailBits : `int`
        Bits of the trail pixels (e.g. SAT | INTRP).
    maxGrow : `int`, optional
        Largest widening per side [px].
    minLen : `int`, optional
        Shortest region counted as a trail [px].
    nSigma : `float`, optional
        Significance of an elevated offset.
    maxExtend : `int`, optional
        Largest extension beyond each end [px].

    Returns
    -------
    wing : `numpy.ndarray` [`bool`]
        Pixels to mask in addition.
    info : `list` [`tuple`]
        Per changed trail: (x0, x1, y0, y1, px grown on the low side, on the high side, px
        extended beyond the low end, beyond the high end).
    """
    from scipy.ndimage import find_objects, label
    trail = (np.asarray(mask) & trailBits) != 0
    wing = np.zeros(trail.shape, bool)
    info = []
    if not trail.any():
        return wing, info
    lab, n = label(trail)
    img = np.asarray(image, float)
    for k, sl in enumerate(find_objects(lab)):
        if sl is None:
            continue
        h, w = sl[0].stop - sl[0].start, sl[1].stop - sl[1].start
        if h >= minLen and h >= 3 * w:
            vertical = True
        elif w >= minLen and w >= 3 * h:
            vertical = False
        else:
            continue
        L_ = lab if vertical else lab.T
        I_ = img if vertical else img.T
        W_ = wing if vertical else wing.T
        rows = range(sl[0].start, sl[0].stop) if vertical else range(sl[1].start, sl[1].stop)
        lo, hi = [], []
        for r in rows:
            c = np.flatnonzero(L_[r] == k + 1)
            if len(c):
                lo.append((r, c.min()))
                hi.append((r, c.max()))
        grown, sigs = [], []
        ncol, nrow = I_.shape[1], I_.shape[0]
        for edges, sgn in ((lo, -1), (hi, +1)):
            def band(d):
                v = [I_[r, e + sgn * d] for r, e in edges if 0 <= e + sgn * d < ncol]
                return np.asarray(v, float)
            ref = np.concatenate([band(d) for d in range(maxGrow + 3, maxGrow + 9)])
            ref = ref[np.isfinite(ref)]
            if len(ref) < 20:
                grown.append(0)
                continue
            med = np.median(ref)
            sig = 1.4826 * np.median(np.abs(ref - med))
            sigs.append(sig)
            g = 0
            for d in range(1, maxGrow + 1):
                v = band(d)
                v = v[np.isfinite(v)]
                if len(v) < 10 or not (np.median(v) - med > nSigma * 1.25 * sig / np.sqrt(len(v))):
                    break
                g = d
            for r, e in edges:
                for d in range(1, g + 1):
                    if 0 <= e + sgn * d < ncol:
                        W_[r, e + sgn * d] = True
            grown.append(g)
        # beyond each end: the trail's columns (with their wings) against sky on both sides
        ext = []
        sig = float(np.median(sigs)) if sigs else 0.0
        for (r0, c0), (_, c1), sgn in ((lo[0], hi[0], -1), (lo[-1], hi[-1], +1)):
            a, b = c0 - grown[0], c1 + grown[1]
            e = 0
            for d in range(1, maxExtend + 1 if sig > 0 else 1):
                rr = r0 + sgn * d
                if not 0 <= rr < nrow:
                    break
                v = I_[rr, max(c0, 0):min(c1, ncol - 1) + 1]     # the trail's own columns
                rv = np.concatenate([I_[rr, max(a - maxGrow - 8, 0):max(a - maxGrow - 3, 0)],
                                     I_[rr, min(b + maxGrow + 3, ncol):min(b + maxGrow + 8, ncol)]])
                v, rv = v[np.isfinite(v)], rv[np.isfinite(rv)]
                if len(v) < 2 or len(rv) < 4:
                    break
                err = 1.25 * sig * np.sqrt(1.0 / len(v) + 1.0 / len(rv))
                if not (np.median(v) - np.median(rv) > nSigma * err):
                    break
                W_[rr, max(a, 0):min(b, ncol - 1) + 1] = True
                e = d
            ext.append(e)
        if any(grown) or any(ext):
            info.append((sl[1].start, sl[1].stop - 1, sl[0].start, sl[0].stop - 1, *grown, *ext))
    return wing & ~trail, info


def interpolatedSatBitmask(mask, badBitmask, mode):
    """Return the bad-pixel bitmask for a ``satPixels`` mode.

    Parameters
    ----------
    mask : `lsst.afw.image.Mask`
        The cutout's mask (for the plane bits).
    badBitmask : `int`
        Bits of pixels to ignore.
    mode : `str`
        ``"mask"``: unchanged; ``"interpolated"``: without SAT and INTRP, so the ISR's interpolated
        values are used like data (as the LSST pipeline does).

    Returns
    -------
    badBitmask : `int`
        The bits to ignore.
    """
    if mode != "interpolated":
        return int(badBitmask)
    drop = 0
    for nm in ("SAT", "INTRP"):
        try:
            drop |= mask.getPlaneBitMask(nm)
        except Exception:
            pass
    return int(badBitmask) & ~int(drop)


def saturationLevel(exposure, P):
    """Estimate the saturation level of an image.

    ``nearSatLevel`` if given; else the median of the SAT-flagged pixels, unless those look
    interpolated (below the brightest unflagged pixel), in which case the brightest unflagged
    pixel, a lower bound.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The image.
    P : `dict`
        Pipeline options (uses ``nearSatLevel``).

    Returns
    -------
    level : `float` or `None`
        Saturation level in image units (None if it cannot be estimated).
    how : `str`
        How it was obtained.
    """
    if P.get("nearSatLevel"):
        return float(P["nearSatLevel"]), "given (nearSatLevel)"
    data = exposure.image.array
    sat = (exposure.mask.array & exposure.mask.getPlaneBitMask("SAT")) != 0
    fin = np.isfinite(data)
    if (sat & fin).sum() < 5:
        return None, "no saturated pixels in this cutout -- set nearSatLevel to use option B"
    lvl = float(np.nanmedian(data[sat & fin]))
    top = float(np.nanmax(data[~sat & fin]))
    if lvl >= 0.9 * top:
        return lvl, "median of the SAT-flagged pixels"
    return top, "brightest unflagged pixel (SAT pixel values look interpolated; a lower bound)"


def measureModelError(exposure, res, P, verbose=True):
    """Measure the PSF model error as a fraction of the model per pixel.

    Around unsaturated point sources with peak S/N >= ``modelErrMinSnr``, the robust (MAD)
    variance of residual/sigma in bins of model value is fitted as ``1 + eps^2 * model^2 / var``.
    Values not significant at 2 sigma give eps = 0.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The fitted exposure.
    res : `dict`
        Result of `runInnerAdaptive`.
    P : `dict`
        Pipeline options.
    verbose : `bool`, optional
        Print the result.

    Returns
    -------
    eps : `float`
        Model error (0 if not significant).
    table : `list` [`tuple`]
        Per model bin: (model, number of pixels, robust variance of residual/sigma, model^2/var).
    """
    fit = res["snaps"][-1]["fit"]
    S = res["S"]
    model = np.clip(res["modelFull"], 0, None)
    data = exposure.image.array
    var = exposure.variance.array + P["poissonK"] * model
    bb = exposure.getBBox()
    c = bb.getCenter()
    X0, Y0 = bb.getMinX(), bb.getMinY()
    psf = exposure.getPsf()
    kern = psf.computeKernelImage(c).array
    fwhm = L._fwhm(psf, c)
    noise = float(np.sqrt(np.nanmedian(exposure.variance.array)))
    amps = fit["amps"]
    snr = amps * kern.max() / noise
    sel = np.flatnonzero((snr >= P["modelErrMinSnr"]) & (S["ext"] == 0))
    satl = _satlike(exposure)
    if satl.any() and len(sel):
        from scipy.ndimage import binary_dilation
        near = binary_dilation(satl, iterations=int(np.ceil(3 * fwhm)))
        ix = np.clip(np.round(S["xy"][sel, 0]).astype(int) - X0, 0, satl.shape[1] - 1)
        iy = np.clip(np.round(S["xy"][sel, 1]).astype(int) - Y0, 0, satl.shape[0] - 1)
        sel = sel[~near[iy, ix]]
    if len(sel) < 3:
        return 0.0, []
    use = _starMask(data.shape, X0, Y0, S["xy"][sel], 2.5 * fwhm) & fit["good"] & ~satl
    use &= np.isfinite(data) & (var > 0)
    m, r, v = model[use], (data - res["modelFull"])[use], var[use]
    lo, hi = 5 * noise, m.max() if m.size else 0
    if hi <= lo * 2:
        return 0.0, []
    edges = np.geomspace(lo, hi, 13)
    rows, num, den, vv = [], 0.0, 0.0, 0.0
    z = r / np.sqrt(v)
    for a, b in zip(edges[:-1], edges[1:]):
        k = (m >= a) & (m < b)
        if k.sum() < 30:
            continue
        # robust variance of residual/sigma: 1 + eps^2 * model^2 / var
        zv = (1.4826 * np.median(np.abs(z[k] - np.median(z[k])))) ** 2
        q = float(np.median(m[k] ** 2 / v[k]))
        rows.append((float(np.median(m[k])), int(k.sum()), zv, q))
        num += k.sum() * (zv - 1.0) * q
        den += k.sum() * q * q
        vv += k.sum() * q * q * 2.7          # var(MAD variance) ~ 2.7 / n per bin
    if den <= 0:
        return 0.0, rows
    e2, se2 = num / den, np.sqrt(vv) / den
    signif = e2 > 2 * se2
    eps = float(np.sqrt(e2)) if signif else 0.0
    if verbose and rows:
        if signif:
            msg = f"eps = {100 * eps:.2f}% of the model per pixel"
        else:
            msg = (f"not significant (eps < {100 * np.sqrt(max(e2, 0) + 2 * se2):.2f}%, "
                   f"consistent with 0) -> eps = 0")
        print(f"  PSF model error: {msg} ({len(sel)} stars, S/N >= {P['modelErrMinSnr']:g}); "
              f"fit weights use sysFrac = {P['sysFrac']:.3g}")
    return eps, rows


def satZones(exposure, fwhm, P):
    """Find the zones around saturated stars.

    The zone band follows the SAT mask's shape: pixels within
    ``w = satZoneFwhm * FWHM + satZoneScale * inscribed radius`` of each blob.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The cutout.
    fwhm : `float`
        PSF FWHM [px].
    P : `dict`
        Pipeline options (``sat_zone_*``).

    Returns
    -------
    centres : `numpy.ndarray`
        (x, y, halo radius) per saturated blob, shape (N, 3).
    mask : `numpy.ndarray` [`bool`]
        The zone band.
    """
    from scipy.ndimage import label, center_of_mass, distance_transform_edt
    shape = exposure.image.array.shape
    empty = (np.zeros((0, 3)), np.zeros(shape, bool))
    if not P["satZoneFwhm"]:
        return empty
    sat = (exposure.mask.array & exposure.mask.getPlaneBitMask("SAT")) != 0
    if not sat.any():
        return empty
    lab, n = label(sat, structure=np.ones((3, 3)))
    area = np.bincount(lab.ravel())
    inner = distance_transform_edt(sat)             # depth inside the saturated region
    bb = exposure.getBBox()
    mask = np.zeros(shape, bool)
    cen = []
    for l in range(1, n + 1):
        if area[l] < P["satZoneMinPx"]:
            continue
        blob = lab == l
        rIn = float(inner[blob].max())
        w = P["satZoneFwhm"] * fwhm + P["satZoneScale"] * rIn
        mask |= distance_transform_edt(~blob) <= w
        cy, cx = center_of_mass(blob)
        cen.append((cx + bb.getMinX(), cy + bb.getMinY(), 2.0 * rIn + w))
        print(f"  saturated region at ({cen[-1][0]:7.1f}, {cen[-1][1]:7.1f}): {int(area[l])} px, "
              f"half-width {rIn:4.1f}px -> zone band {w:4.1f}px around it")
    if cen:
        print(f"  saturated-star zones cover {100 * mask.mean():.1f}% of the cutout; non-Gaia "
              f"sources there need S/N >= {P['satZoneSnr']:g}")
    return np.array(cen).reshape(-1, 3), mask


def satCoreLabels(exposure, fwhm, minPx=4):
    """Label the saturated cores, each grown by max(3 px, FWHM/2).

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The cutout.
    fwhm : `float`
        PSF FWHM [px].
    minPx : `int`, optional
        Ignore saturated blobs smaller than this (hot pixels, cosmic rays).

    Returns
    -------
    labels : `numpy.ndarray` [`int`]
        Core label per pixel (0 = none).
    """
    from scipy.ndimage import label, binary_dilation
    sat = (exposure.mask.array & exposure.mask.getPlaneBitMask("SAT")) != 0
    lab = np.zeros(sat.shape, np.int32)
    if not sat.any():
        return lab
    l0, n = label(sat, structure=np.ones((3, 3)))
    area = np.bincount(l0.ravel())
    grow = max(3, int(round(0.5 * fwhm)))
    k = 0
    for l in range(1, n + 1):
        if area[l] < minPx:
            continue
        k += 1
        lab[binary_dilation(l0 == l, iterations=grow) & (lab == 0)] = k
    return lab


def _labelAt(xy, lab, X0, Y0):
    """Return the label image's value at each source position (0 outside)."""
    xy = np.asarray(xy, float).reshape(-1, 2)
    if not len(xy) or not lab.any():
        return np.zeros(len(xy), np.int32)
    ix = np.round(xy[:, 0]).astype(int) - X0
    iy = np.round(xy[:, 1]).astype(int) - Y0
    ok = (ix >= 0) & (ix < lab.shape[1]) & (iy >= 0) & (iy < lab.shape[0])
    out = np.zeros(len(xy), np.int32)
    out[ok] = lab[iy[ok], ix[ok]]
    return out


def _onePerCore(S, amps, lab, X0, Y0):
    """Return a keep-mask with one source per saturated core.

    The brightest Gaia star if Gaia has one there (its position is good to milliarcseconds; the
    faint Gaia entries around bright stars are usually spurious), otherwise the source closest to
    the core's centre -- never by fitted flux, which is degenerate when the centre is masked.
    """
    keep = np.ones(len(S["xy"]), bool)
    core = _labelAt(S["xy"], lab, X0, Y0)
    for l in np.unique(core[core > 0]):
        idx = np.flatnonzero(core == l)
        if len(idx) <= 1:
            continue
        keep[idx] = False
        g = S["g"][idx]
        if np.isfinite(g).any():
            keep[idx[np.nanargmin(g)]] = True
        else:
            cy, cx = np.argwhere(lab == l).mean(axis=0)
            d = np.hypot(S["xy"][idx, 0] - (cx + X0), S["xy"][idx, 1] - (cy + Y0))
            keep[idx[np.argmin(d)]] = True
    return keep


def _refineSaturated(exposure, psf, S, fit, coreLab, X0, Y0, fwhm, nIter=6, maxStep=2.0):
    """Fit the positions of saturated stars without Gaia positions on their unsaturated wings.

    Gauss-Newton on an annulus out to ~3 FWHM beyond the core, other sources held fixed.  Returns
    the new positions of all sources and the number moved.
    """
    eb = exposure.getBBox()
    data, var, good = exposure.image.array, fit["variance"], fit["good"]
    amps = fit["amps"]
    core = _labelAt(S["xy"], coreLab, X0, Y0)
    xy = S["xy"].copy()
    moved = 0
    for j in np.flatnonzero(core > 0):
        if S["fromGaia"][j] and np.isfinite(S["g"][j]):
            continue
        a = amps[j]
        if a <= 0 or fit["comps"][j] is None:
            continue
        c = fit["comps"][j]
        own = np.zeros_like(data)
        own[c["ys"], c["xs"]] = a * c["stamp"]
        others = fit["modelFull"] - own
        rcore = np.sqrt((coreLab == core[j]).sum() / np.pi)
        x, y = xy[j]
        for _ in range(nIter):
            dpdx, dpdy, bb = L.computePsfDerivatives(psf, x, y, eb)
            if dpdx is None:
                break
            ys, xs = L.bboxToSlices(bb, eb)
            Pm, _ = L.psfStamp(psf, x, y, bb, taper=L.WING_TAPER)
            if Pm is None or Pm.shape != dpdx.shape:
                break
            yy, xx = np.mgrid[bb.getMinY():bb.getMaxY() + 1, bb.getMinX():bb.getMaxX() + 1]
            g = good[ys, xs] & (np.hypot(xx - x, yy - y) < rcore + 3 * fwhm)
            if g.sum() < 30:
                break
            w = 1.0 / np.sqrt(var[ys, xs][g])
            r = (data[ys, xs] - others[ys, xs] - a * Pm)[g] * w
            J = np.column_stack([Pm[g], a * dpdx[g], a * dpdy[g]]) * w[:, None]
            try:
                d, *_ = np.linalg.lstsq(J, r, rcond=None)
            except np.linalg.LinAlgError:
                break
            a = a + d[0]
            step = np.clip(d[1:], -maxStep, maxStep)
            x, y = x + step[0], y + step[1]
            if np.hypot(*step) < 0.02:
                break
        if np.hypot(x - xy[j, 0], y - xy[j, 1]) > 0.05:
            moved += 1
        xy[j] = (x, y)
    return xy, moved


def _zoneFlags(xy, zoneMask, X0, Y0):
    """Return whether each source lies in the saturated-star zone band."""
    xy = np.asarray(xy, float).reshape(-1, 2)
    if not len(xy) or not zoneMask.any():
        return np.zeros(len(xy), bool)
    ix = np.clip(np.round(xy[:, 0]).astype(int) - X0, 0, zoneMask.shape[1] - 1)
    iy = np.clip(np.round(xy[:, 1]).astype(int) - Y0, 0, zoneMask.shape[0] - 1)
    return zoneMask[iy, ix]


def _ownSat(d):
    """True if a corrected star's own core is saturated (``nSatCore``; ``nSat`` for old info)."""
    return bool(d.get("nSatCore", d.get("nSat", 0)))


def shareCorrections(bcorr, fit):
    """Share the correction light of overlapping corrected stars out by their PSF models.

    Each corrected star's terms are fitted to the residual around it, one star after another, so
    where two corrected stars overlap the light between them can be split between their
    correction images in many ways that fit the image equally well -- one star's rings positive,
    the other's negative.  ``brightCorrFlux = "total"`` counts each star's share in its
    ``psfFlux``, so an arbitrary split becomes a flux error (the aperture, which sees the image,
    disagrees).  Here the correction images of the unsaturated corrected stars are summed and
    every pixel's sum is given to the stars in proportion to their PSF models there
    (``amp * stamp``).  The total correction light, and so the model, is unchanged; a star with
    no corrected star overlapping keeps its own image exactly.

    Parameters
    ----------
    bcorr : `dict` [`int`, `dict`]
        `brightStarCorrections`' info, updated in place: ``img`` and ``fluxTotal`` become the
        shared image and its sum; the fitted ones are kept as ``imgFit`` and ``fluxTotalFit``.
    fit : `dict`
        The joint fit (``comps``, ``amps``) the corrections belong to.

    Returns
    -------
    nShared : `int`
        Number of stars whose image changed (they overlap another corrected star).
    """
    comps, amps = fit["comps"], fit["amps"]
    js = []
    for j, d in bcorr.items():
        c = comps[j] if j < len(comps) else None
        if ("img" in d and not _ownSat(d) and c is not None
                and c["stamp"].shape == d["img"].shape and amps[j] > 0):
            js.append(j)
    if len(js) < 2:
        return 0
    y0 = min(bcorr[j]["ys"].start for j in js)
    x0 = min(bcorr[j]["xs"].start for j in js)
    y1 = max(bcorr[j]["ys"].stop for j in js)
    x1 = max(bcorr[j]["xs"].stop for j in js)
    C = np.zeros((y1 - y0, x1 - x0))
    W = np.zeros_like(C)
    N = np.zeros(C.shape, np.int32)
    loc = {}
    for j in js:
        d = bcorr[j]
        sl = (slice(d["ys"].start - y0, d["ys"].stop - y0), slice(d["xs"].start - x0, d["xs"].stop - x0))
        loc[j] = sl
        C[sl] += d["img"]
        W[sl] += np.clip(amps[j] * comps[j]["stamp"], 0.0, None)
        N[sl] += 1
    n = 0
    for j in js:
        d, sl = bcorr[j], loc[j]
        if not np.any(N[sl] > 1):
            continue                                   # no corrected star overlaps: unchanged
        Pj = np.clip(amps[j] * comps[j]["stamp"], 0.0, None)
        new = np.where(N[sl] > 1, np.divide(C[sl] * Pj, W[sl], out=np.zeros_like(Pj), where=W[sl] > 0),
                       d["img"])
        d["imgFit"], d["fluxTotalFit"] = d["img"], d["fluxTotal"]
        d["img"] = new.astype(np.float32)
        d["fluxTotal"] = float(new.sum())
        n += 1
    return n


def brightStarCorrections(exposure, S, fit, model, psfPeak, noise, fwhm, badBitmask,
                          sigmaMin=100.0, radiusFwhm=4.0, sweeps=2, radial=True,
                          zones=None, haloModes=0, brightModes=0, coreRings=(),
                          coreSigma=0.6, coreModes=0, cache=None):
    """Fit local correction terms for every bright or saturated star.

    On top of the joint model, within ``radiusFwhm`` FWHM, each bright star's residual is fitted
    with ``amp * (a*P + bx*dP/dx + by*dP/dy + cxx*d2P/dx2 + cyy*d2P/dy2 + cxy*d2P/dxdy)`` (flux,
    position, size and ellipticity), optional radial rings with angular modes (halo and wing
    structure) and optional narrow core terms (core sharper than the PSF, possibly off-centre).
    Weighted by the pixel variance (not the sysFrac-inflated one) so the core, where the
    mismatch is, counts.  Two sweeps, brightest first, for overlapping bright stars.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The fitted exposure.
    S : `dict`
        Source state.
    fit : `dict`
        Joint fit.
    model : `numpy.ndarray`
        Joint model.
    psfPeak : `float`
        Peak value of the unit-flux PSF.
    noise : `float`
        Typical pixel noise.
    fwhm : `float`
        PSF FWHM [px].
    badBitmask : `int`
        Mask bits of pixels to ignore.
    sigmaMin : `float`, optional
        Stars with peak S/N above this (or saturated) are corrected.
    radiusFwhm : `float`, optional
        Fit radius [FWHM].
    sweeps : `int`, optional
        Number of sweeps.
    radial : `bool`, optional
        Add radial ring terms.
    zones : `numpy.ndarray`, optional
        Saturated-star zones (see `satZones`); stars in them get halo terms out to the zone.
    haloModes : `int`, optional
        Angular modes of the saturated stars' rings.
    brightModes : `int`, optional
        Angular modes of the unsaturated stars' rings.
    coreRings : `tuple` [`float`], optional
        Radii [px] of the narrow core terms (unsaturated stars).
    coreSigma : `float`, optional
        Width [px] of the narrow core terms.
    coreModes : `int`, optional
        Angular modes of the narrow core terms.
    cache : `dict`, optional
        Per-star fit bases kept between calls within a pass (same PSF, weights and zones): a
        star's basis is reused while its position, stamp and good pixels are unchanged.  The correction image
        does not depend on the flux the basis was built with; the reported flux, shift and
        percentage are rescaled to the current flux.

    Returns
    -------
    corr : `numpy.ndarray`
        Correction image (add to the joint model).
    info : `dict` [`int`, `dict`]
        Per corrected star: ``x``, ``y``, ``snr``, ``nSat``, ``nSatCore``, ``flux``, ``dfluxPct``, ``dx``,
        ``dy``, ``chi2Before``, ``chi2After``.
    """
    data, good = exposure.image.array, fit["good"]
    var = exposure.variance.array
    bb = exposure.getBBox()
    X0, Y0 = bb.getMinX(), bb.getMinY()
    amps = fit["amps"]
    sat = (exposure.mask.array & exposure.mask.getPlaneBitMask("SAT")) != 0
    corr = np.zeros_like(model)
    snr = amps * psfPeak / noise
    picks = set(np.flatnonzero(snr > sigmaMin).tolist())
    if sat.any() and len(S["xy"]):                 # sources on a saturated pixel
        ix = np.array([int(round(x)) for x in S["xy"][:, 0]]) - X0
        iy = np.array([int(round(y)) for y in S["xy"][:, 1]]) - Y0
        inside = (iy >= 0) & (iy < sat.shape[0]) & (ix >= 0) & (ix < sat.shape[1])
        onSat = np.zeros(len(ix), bool)
        onSat[inside] = sat[iy[inside], ix[inside]]
        picks |= set(np.flatnonzero(onSat & (amps > 0)).tolist())
    order = sorted(picks, key=lambda j: -amps[j])
    R = radiusFwhm * fwhm
    imgs, info = {}, {}
    basis = {}                 # per star: terms, fit pixels, weights and the factorised matrix,
    for sweep in range(sweeps):  # built once and reused by every sweep (only the residual changes)
        for j in order:
            c = fit["comps"][j]
            if c is None or amps[j] <= 0:
                continue
            ys, xs = c["ys"], c["xs"]
            if j not in basis:
                key = (round(float(S["xy"][j, 0]), 6), round(float(S["xy"][j, 1]), 6),
                       ys.start, ys.stop, xs.start, xs.stop,
                       hash(np.ascontiguousarray(good[ys, xs]).tobytes()),
                       hash(c["stamp"].tobytes()))
                if cache is not None and key in cache:
                    basis[j] = cache[key]
                else:
                    basis[j] = _brightBasis(c["stamp"], ys, xs, S["xy"][j, 0] - X0,
                                            S["xy"][j, 1] - Y0, S["xy"][j], amps[j], good, var, R,
                                            fwhm, zones, radial, haloModes, brightModes, coreRings,
                                            coreSigma, coreModes)
                    if basis[j] is not None:
                        basis[j]["amp"] = float(amps[j])
                    if cache is not None:
                        cache[key] = basis[j]
            B = basis[j]
            if j in imgs:
                corr[ys, xs] -= imgs[j]
            if B is None:
                continue
            T, sel, w = B["T"], B["sel"], B["w"]
            r = (data[ys, xs] - model[ys, xs] - corr[ys, xs])[sel] * w
            coef = B["solve"](r)
            imgs[j] = np.tensordot(coef, T, axes=1)
            corr[ys, xs] += imgs[j]
            if sweep == sweeps - 1:
                r2 = r - (imgs[j][sel] * w)
                ring = B["rr"] < R
                k = B.get("amp", amps[j]) / amps[j]     # the basis may carry an earlier flux
                info[j] = dict(x=float(S["xy"][j, 0]), y=float(S["xy"][j, 1]), snr=float(snr[j]),
                               nSat=int((sat[ys, xs] & ring).sum()),
                               # SAT pixels in this star's own core (a saturated neighbour
                               # within R does not make it saturated)
                               nSatCore=int((sat[ys, xs] & (B["rr"] < max(2.0, fwhm))).sum()),
                               flux=float(coef[0] * amps[j] * k), dfluxPct=float(100 * coef[0] * k),
                               fluxTotal=float(imgs[j].sum()),
                               # the flux a PSF fit would give the correction image: measured the
                               # way the stars without terms are (`brightCorrFlux = "projected"`)
                               fluxProj=_psfProjection(imgs[j], c["stamp"]),
                               img=imgs[j].astype(np.float32), ys=ys, xs=xs,   # this star's own correction
                               dx=float(-coef[1] * k), dy=float(-coef[2] * k),
                               chi2Before=float(np.mean(r ** 2)), chi2After=float(np.mean(r2 ** 2)))
    return corr, info


def _psfProjection(img, stamp):
    """Flux of the PSF-shaped part of ``img``: ``sum(img * P) / sum(P * P)``, P = the unit-flux stamp.

    The flux an unweighted PSF fit gives ``img``; for a sky-limited star without correction terms
    this is how its own light that differs from the PSF model counts in ``psfFlux``.
    """
    P = np.asarray(stamp, float)
    den = float(np.sum(P * P))
    if img is None or np.shape(img) != P.shape or not den > 0:
        return float("nan")
    return float(np.sum(np.asarray(img, float) * P) / den)


def _lstsqSolver(A, rcond=1e-8, maxCond=1e4):
    """Return ``f(r)`` = the minimum-norm least-squares solution of ``A x = r``, for any r.

    Same answer as ``numpy.linalg.lstsq(A, r, rcond=rcond)``, with A factorised once so that
    several right-hand sides cost only matrix-vector products.  When A (columns scaled to unit
    length) has a condition number below ``maxCond``, lstsq would not drop any singular value and
    the solution is unique, so it is computed from the small Gram matrix ``A^T A`` (much faster
    than a QR / SVD of the tall A; agrees to ~``maxCond^2`` x machine precision).  Otherwise the
    exact path is used: QR, then the SVD of R, dropping singular values below ``rcond`` x the
    largest, as lstsq does.
    """
    m, n = A.shape
    cn = np.sqrt(np.einsum("ij,ij->j", A, A))
    if m >= n and np.all(cn > 0):
        As = A / cn
        lam, V = np.linalg.eigh(As.T @ As)
        if lam[0] > lam[-1] / maxCond ** 2:
            Ginv = (V / lam) @ V.T

            def solveGram(r):
                return (Ginv @ (As.T @ r)) / cn
            return solveGram
    if m >= n:
        Q, Rm = np.linalg.qr(A)
        U, s, Vt = np.linalg.svd(Rm)
        U = Q @ U
    else:
        U, s, Vt = np.linalg.svd(A, full_matrices=False)
    keep = s > rcond * (s[0] if len(s) else 0.0)
    U, Vt, sInv = U[:, keep], Vt[keep], 1.0 / s[keep]

    def solve(r):
        return Vt.T @ (sInv * (U.T @ r))
    return solve


def _brightBasis(Pm, ys, xs, px, py, xyj, amp, good, var, R, fwhm, zones, radial, haloModes,
                 brightModes, coreRings, coreSigma, coreModes):
    """Build one bright star's correction terms and factorised fit matrix (`brightStarCorrections`).

    Returns None if fewer than 30 good pixels lie inside the fit radius.
    """
    gy, gx = np.gradient(Pm)
    gyy, gyx = np.gradient(gy)
    _, gxx = np.gradient(gx)
    yy, xx = np.mgrid[ys.start:ys.stop, xs.start:xs.stop]
    rr = np.hypot(xx - px, yy - py)
    Rj, rks, isSat = R, (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5), False
    if zones is not None and len(zones):           # saturated star: model its halo
        dz = np.hypot(zones[:, 0] - xyj[0], zones[:, 1] - xyj[1])
        k = int(np.argmin(dz))
        if dz[k] < 0.5 * zones[k, 2]:
            Rj = max(R, zones[k, 2])
            rks = tuple(np.arange(0.5, Rj / fwhm + 0.01, 0.75))
            isSat = True
    okpix = good[ys, xs] & (var[ys, xs] > 0)
    pmax = Pm.max()
    terms = [Pm, gx, gy, gxx, gyy, gyx]
    trig = {}                                       # cos / sin (m theta), computed once per star

    def modes(nm):
        if nm not in trig:
            th = np.arctan2(yy - py, xx - px)
            trig[nm] = [(np.cos(mm * th), np.sin(mm * th)) for mm in range(1, int(nm) + 1)]
        return trig[nm]

    if radial:                  # smooth rings: core/halo profile differs from the PSF
        for rk in rks:
            ring = np.exp(-0.5 * ((rr - rk * fwhm) / (0.5 * fwhm)) ** 2)
            if (okpix & (ring > 0.5)).sum() >= 10:     # skip rings inside the mask
                terms.append(pmax * ring)
                nm = (haloModes if isSat else (brightModes if rk <= 4.0 else 0))
                if nm:                                 # non-circular structure
                    for cm, sm in modes(nm):
                        terms += [pmax * ring * cm, pmax * ring * sm]
    if coreRings and not isSat:   # narrow core structure (1-2 px scale)
        for rk in coreRings:
            ring = np.exp(-0.5 * ((rr - rk) / coreSigma) ** 2)
            if (okpix & (ring > 0.5)).sum() >= 1:
                terms.append(pmax * ring)
                base = ring * (rr / coreSigma if rk == 0 else 1.0)  # spike: its own dipole
                if coreModes:
                    for cm, sm in modes(coreModes):
                        terms += [pmax * base * cm, pmax * base * sm]
    T = np.array(terms) * amp
    sel = okpix & (rr < Rj)
    if sel.sum() < 30:
        return None
    w = 1.0 / np.sqrt(var[ys, xs][sel])
    return dict(T=T, sel=sel, w=w, rr=rr, solve=_lstsqSolver(T[:, sel].T * w[:, None]))


def printBrightCorrections(info, maxRows=15):
    """Print the table of bright-star corrections.

    Parameters
    ----------
    info : `dict` [`int`, `dict`]
        Second output of `brightStarCorrections`.
    maxRows : `int`, optional
        Number of (brightest) stars printed.
    """
    if not info:
        print("  no bright stars corrected")
        return
    print(f"  bright-star corrections ({len(info)} stars; chi2/px inside the fit radius with "
          f"the pixel variance, ~1 = residual at the noise level):")
    print(f"    {'x':>8s} {'y':>8s} {'peak S/N':>9s} {'SAT px':>6s} {'dx':>6s} {'dy':>6s} "
          f"{'dflux%':>7s} {'chi2 before':>11s} {'after':>7s}")
    for d in sorted(info.values(), key=lambda d: -d["snr"])[:maxRows]:
        print(f"    {d['x']:8.1f} {d['y']:8.1f} {d['snr']:9.0f} {d['nSat']:6d} {d['dx']:+6.2f} "
              f"{d['dy']:+6.2f} {d['dfluxPct']:+7.2f} {d['chi2Before']:11.2f} {d['chi2After']:7.2f}")


def _detect(workingResidual, threshold, minPixels, localBgPx=16):
    """Detect positive footprints on the working residual (None if detection fails).

    ``localBgPx``: bin size of the temporary local background removed before thresholding
    (0 = none).  In dense fields a small bin takes the light of faint groups with it.
    """
    cfg = L.SourceDetectionTask.ConfigClass()
    cfg.thresholdValue = threshold
    cfg.thresholdType = "pixel_stdev"
    cfg.minPixels = minPixels
    cfg.doTempLocalBackground = bool(localBgPx)
    if localBgPx:
        cfg.tempLocalBackground.binSize = int(localBgPx)
    cfg.reEstimateBackground = False
    schema = L.afwTable.SourceTable.makeMinimalSchema()
    task = L.SourceDetectionTask(schema=schema, config=cfg)
    try:
        return task.run(L.afwTable.SourceTable.make(schema), workingResidual).positive.getFootprints()
    except L.TooManyMaskedPixelsError:
        return None


def _slim(fit):
    """Return a fit without its large per-source arrays (for older snapshots)."""
    return {k: v for k, v in fit.items() if k not in ("comps", "chi2map", "groupMap", "Aw")}


# =====================================================================
# Adaptive inner loop
# =====================================================================
def ringMimics(exposure, S, fit, modelFull, P, fwhm, psfPeak, noise):
    """Find faint non-Gaia sources that are fakes absorbing a bright star's wing excess.

    A faint source near a bright star must stand out from the residual's wing level at its
    distance from the star (including angular modes) and from the same spot rotated by 90, 180
    and 270 degrees (four-fold diffraction structure).

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The fitted exposure.
    S : `dict`
        Source state.
    fit : `dict`
        Joint fit.
    modelFull : `numpy.ndarray`
        Model including the bright-star corrections.
    P : `dict`
        Pipeline options (``ring_*``).
    fwhm : `float`
        PSF FWHM [px].
    psfPeak : `float`
        Peak value of the unit-flux PSF.
    noise : `float`
        Typical pixel noise.

    Returns
    -------
    drop : `list` [`int`]
        Indices of the sources to remove.
    nChecked : `int`
        Number of sources checked.
    """
    data = exposure.image.array
    var, good, amps = fit["variance"], fit["good"], fit["amps"]
    xy = S["xy"]
    bb = exposure.getBBox()
    X0, Y0 = bb.getMinX(), bb.getMinY()
    snr = amps * psfPeak / noise
    bright = np.flatnonzero((snr >= P["ringCheckSnr"]) & (S["ext"] == 0))
    if not len(bright) or len(xy) < 2:
        return [], 0
    tree = cKDTree(xy)
    rmax = P["ringCheckFwhm"] * fwhm
    drop, nChecked = set(), 0
    for b in bright:
        cand = [k for k in tree.query_ball_point(xy[b], rmax)
                if k != b and not S["fromGaia"][k] and S["ext"][k] == 0 and amps[k] > 0
                and amps[k] < P["ringMaxRatio"] * amps[b]
                and np.hypot(*(xy[k] - xy[b])) >= fwhm and fit["comps"][k] is not None]
        if not cand:
            continue
        x, y = xy[b]
        R = rmax + 2 * fwhm
        xa, xb = max(int(x - R) - X0, 0), min(int(x + R) + 2 - X0, data.shape[1])
        ya, yb = max(int(y - R) - Y0, 0), min(int(y + R) + 2 - Y0, data.shape[0])
        sl = (slice(ya, yb), slice(xa, xb))
        base = (data - modelFull)[sl]
        owns = {}
        for k in cand:
            ck = fit["comps"][k]
            own = np.zeros(data.shape)
            own[ck["ys"], ck["xs"]] = amps[k] * ck["stamp"]
            owns[k] = own[sl]
        res = base + sum(owns.values())              # ring level: ALL candidates out of the model
        yy, xx = np.mgrid[ya + Y0:yb + Y0, xa + X0:xb + X0]
        r = np.hypot(xx - x, yy - y)
        g = good[sl] & (var[sl] > 0)
        away = np.ones(r.shape, bool)
        for k in cand:
            away &= np.hypot(xx - xy[k, 0], yy - xy[k, 1]) > 1.0 * fwhm
        rb = np.floor(r).astype(int)
        nb = rb.max() + 1
        th = np.arctan2(yy - y, xx - x)
        M = int(P.get("ringBgModes", 0) or 0)
        nc = 1 + 2 * M
        coef = np.full((nb, nc), np.nan)
        for i in range(nb):
            m = g & (rb == i)
            use = m & away if (m & away).sum() >= 8 else m
            if use.sum() < 8:
                continue
            Mi = M if use.sum() >= 4 * nc else 0          # too few pixels: azimuthal level only
            X = np.column_stack([np.ones(use.sum())] +
                                [f(mm * th[use]) for mm in range(1, Mi + 1) for f in (np.cos, np.sin)])
            yv = res[use]
            w = np.ones(len(yv))
            for _ in range(3):                             # robust: down-weight outliers
                c_, *_ = np.linalg.lstsq(X * w[:, None], yv * w, rcond=None)
                e = yv - X @ c_
                s_ = 1.4826 * np.median(np.abs(e)) + 1e-12
                w = 1.0 / np.maximum(1.0, np.abs(e) / (2.5 * s_))
            coef[i, :] = 0.0
            coef[i, :X.shape[1]] = c_
        okb = np.isfinite(coef[:, 0])
        if okb.sum() < 3:
            continue
        rc = np.flatnonzero(okb) + 0.5
        bg = np.interp(r, rc, coef[okb, 0])
        for q in range(1, nc):
            mm = (q + 1) // 2
            f = np.cos if q % 2 else np.sin
            bg = bg + np.interp(r, rc, coef[okb, q]) * f(mm * th)
        for k in cand:
            nChecked += 1
            ck = fit["comps"][k]
            w = np.zeros(data.shape)
            w[ck["ys"], ck["xs"]] = ck["stamp"]
            w = w[sl]
            ap = g & (np.hypot(xx - xy[k, 0], yy - xy[k, 1]) < 1.5 * fwhm) & (w > 0)
            if ap.sum() < 5:
                continue
            v = var[sl][ap]
            rk = base + owns[k]                      # only this source out; neighbours stay modelled
            den = np.sum(w[ap] ** 2 / v)
            f = np.sum(w[ap] * (rk[ap] - bg[ap]) / v) / den
            snrK = f * np.sqrt(den)
            if P.get("ringSym", False):
                from scipy.ndimage import map_coordinates
                dx, dy = xx[ap] - x, yy[ap] - y
                rot = []
                for c_, s_ in ((0, 1), (-1, 0), (0, -1)):        # 90, 180, 270 deg
                    xr, yr = x + dx * c_ - dy * s_, y + dx * s_ + dy * c_
                    rot.append(map_coordinates(res, [yr - (ya + Y0), xr - (xa + X0)], order=1,
                                               mode="nearest"))
                bsym = np.median(np.array(rot), axis=0)
                fs = np.sum(w[ap] * (rk[ap] - bsym) / v) / den
                snrK = min(snrK, fs * np.sqrt(den))
            if snrK < P["ringSnr"]:
                drop.add(k)
    return sorted(drop), nChecked


def splitTest(exposure, psf, S, fit, modelFull, P, fwhm, psfPeak, noise, badBitmask, fitkw):
    """Split unresolved pairs.

    For each source with ``splitMinSnr <= peak S/N < brightCorrSigma``, a positive residual
    peak (matched-filter S/N >= ``splitPeakSnr``) 0.5-1.5 FWHM away and away from other sources
    gets a trial source.  All trials are fitted together; a trial is kept if the chi2 within
    2 FWHM drops by at least ``splitDchi2`` and its S/N is at least ``minSnr``.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The fitted exposure.
    psf : `lsst.afw.detection.Psf`
        PSF model.
    S : `dict`
        Source state.
    fit : `dict`
        Joint fit.
    modelFull : `numpy.ndarray`
        Model including the bright-star corrections.
    P : `dict`
        Pipeline options (``split_*``).
    fwhm : `float`
        PSF FWHM [px].
    psfPeak : `float`
        Peak value of the unit-flux PSF.
    noise : `float`
        Typical pixel noise.
    badBitmask : `int`
        Mask bits of pixels to ignore.
    fitkw : `dict`
        Keyword arguments of the joint fit.

    Returns
    -------
    S : `dict`
        Source state with the kept second sources.
    fit : `dict`
        Joint fit (the input object if nothing was kept).
    n_tried : `int`
        Number of trial sources.
    nKept : `int`
        Number kept.
    """
    data = exposure.image.array
    var, good, amps = fit["variance"], fit["good"], fit["amps"]
    bb = exposure.getBBox()
    X0, Y0 = bb.getMinX(), bb.getMinY()
    xy = S["xy"]
    resid = data - modelFull
    usable = good & np.isfinite(resid) & (var > 0)
    zmap = ca._matchedSnr(np.where(usable, resid, 0.0), np.where(usable, var, 1.0), usable, fwhm,
                          usable)[0]
    snr = amps * psfPeak / noise
    hosts = np.flatnonzero((snr >= P["splitMinSnr"]) & (snr < P["brightCorrSigma"])
                           & (S["ext"] == 0))
    tree = cKDTree(xy)
    trials, hostOf = [], []
    r1 = 1.5 * fwhm
    for j in hosts:
        x, y = xy[j]
        xa, xb = max(int(x - r1) - X0, 1), min(int(x + r1) + 2 - X0, data.shape[1] - 1)
        ya, yb = max(int(y - r1) - Y0, 1), min(int(y + r1) + 2 - Y0, data.shape[0] - 1)
        if xb <= xa or yb <= ya:
            continue
        yy, xx = np.mgrid[ya + Y0:yb + Y0, xa + X0:xb + X0]
        d = np.hypot(xx - x, yy - y)
        z = np.where((d >= 0.5 * fwhm) & (d <= r1) & usable[ya:yb, xa:xb], zmap[ya:yb, xa:xb], -np.inf)
        k = np.unravel_index(np.argmax(z), z.shape)
        if not np.isfinite(z[k]) or z[k] < P["splitPeakSnr"]:
            continue
        iy, ix = k[0] + ya, k[1] + xa
        w = np.clip(resid[iy - 1:iy + 2, ix - 1:ix + 2], 0, None)
        if w.sum() <= 0:
            continue
        oy, ox = np.mgrid[-1:2, -1:2]
        px = X0 + ix + float(np.sum(w * ox) / w.sum())
        py = Y0 + iy + float(np.sum(w * oy) / w.sum())
        if tree.query((px, py))[0] < 0.7 * fwhm:              # another source already there
            continue
        if trials and np.min(np.hypot(*(np.array(trials) - (px, py)).T)) < 0.7 * fwhm:
            continue
        trials.append((px, py))
        hostOf.append(j)
    if not trials:
        return S, fit, 0, 0
    S2 = _add(S, trials)
    f2 = _fit(exposure, psf, S2, badBitmask, fit["modelFull"], fitkw)
    n0 = len(xy)
    keep = np.ones(len(S2["xy"]), bool)
    yy, xx = np.mgrid[Y0:Y0 + data.shape[0], X0:X0 + data.shape[1]]
    for t, (px, py) in enumerate(trials):
        jn = n0 + t
        x0_, x1_ = int(px - 2 * fwhm) - X0, int(px + 2 * fwhm) + 2 - X0
        y0_, y1_ = int(py - 2 * fwhm) - Y0, int(py + 2 * fwhm) + 2 - Y0
        sl = (slice(max(y0_, 0), max(y1_, 0)), slice(max(x0_, 0), max(x1_, 0)))
        m = good[sl] & (np.hypot(xx[sl] - px, yy[sl] - py) < 2 * fwhm) & (var[sl] > 0)
        c0 = np.sum((data[sl] - fit["modelFull"][sl])[m] ** 2 / var[sl][m])
        c1 = np.sum((data[sl] - f2["modelFull"][sl])[m] ** 2 / f2["variance"][sl][m])
        cj = f2["comps"][jn]
        if cj is None or f2["amps"][jn] <= 0:
            keep[jn] = False
            continue
        g = f2["good"][cj["ys"], cj["xs"]]
        sNew = f2["amps"][jn] * np.sqrt(np.sum(cj["stamp"][g] ** 2 / f2["variance"][cj["ys"], cj["xs"]][g]))
        if (c0 - c1) < P["splitDchi2"] or sNew < P["minSnr"]:
            keep[jn] = False
    nKept = int(keep[n0:].sum())
    if not nKept:
        return S, fit, len(trials), 0
    S3 = _take(S2, keep)
    f3 = _fit(exposure, psf, S3, badBitmask, fit["modelFull"], fitkw)
    return S3, f3, len(trials), nKept


def _ellipModel(psf, x, y, sa, q, th, shape, X0, Y0, prof="gauss"):
    """Return the image of a unit-flux PSF convolved with an elliptical 'gauss' or 'exp' profile."""
    from scipy.signal import fftconvolve
    arr, bb = _rawPsfStamp(psf, x, y, None)
    arr = fftconvolve(arr, _ellipKernel(sa, q, th, prof), mode="same")
    arr = arr / max(arr.sum(), 1e-30)
    out = np.zeros(shape)
    ya, xa = bb.getMinY() - Y0, bb.getMinX() - X0
    y0_, x0_ = max(ya, 0), max(xa, 0)
    y1_, x1_ = min(ya + arr.shape[0], shape[0]), min(xa + arr.shape[1], shape[1])
    if y1_ > y0_ and x1_ > x0_:
        out[y0_:y1_, x0_:x1_] = arr[y0_ - ya:y1_ - ya, x0_ - xa:x1_ - xa]
    return out


def ellipTest(exposure, psf, S, fit, modelFull, P, fwhm, psfPeak, noise, badBitmask, fitkw,
              psfSigma, verboseEllip=True, only=None, explain=False):
    """Model badly fitted sources as small galaxies.

    A badly fitted source (local chi2/px >= ``ellipChi2Min``, S/N between ``ellipMinSnr`` and
    ``brightCorrSigma``) and the points within ``ellipGroupFwhm`` FWHM (at most one Gaia
    source) are refitted with alternative models: 'one' (one extended source replaces all of
    them) and 'star+gal' (the Gaia source stays a point, one extended source replaces the
    others), each with a Gaussian or exponential elliptical profile convolved with the PSF.  The
    best model, penalised by 5 per extra fitted number, must beat the point sources by at least
    ``ellipDchi2``.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The fitted exposure.
    psf : `lsst.afw.detection.Psf`
        PSF model.
    S : `dict`
        Source state.
    fit : `dict`
        Joint fit.
    modelFull : `numpy.ndarray`
        Model including the bright-star corrections.
    P : `dict`
        Pipeline options (``ellip_*``).
    fwhm : `float`
        PSF FWHM [px].
    psfPeak : `float`
        Peak value of the unit-flux PSF.
    noise : `float`
        Typical pixel noise.
    badBitmask : `int`
        Mask bits of pixels to ignore.
    fitkw : `dict`
        Keyword arguments of the joint fit.
    psfSigma : `float`
        PSF sigma [px].
    verboseEllip : `bool`, optional
        Print every model tried.
    only : `list` [`int`], optional
        Only try these source indices.
    explain : `bool`, optional
        Print why sources are not tried, and tracebacks of failed fits.

    Returns
    -------
    S : `dict`
        Source state with the extended sources.
    fit : `dict`
        Joint fit.
    n_tried : `int`
        Number of sources tried.
    nKept : `int`
        Number of extended sources kept.
    """
    from scipy.optimize import least_squares
    data = exposure.image.array
    var, good, amps = fit["variance"], fit["good"], fit["amps"]
    bb = exposure.getBBox()
    X0, Y0 = bb.getMinX(), bb.getMinY()
    xy = S["xy"]
    resid = data - modelFull
    snr = amps * psfPeak / noise
    tree = cKDTree(xy)
    yy, xx = np.mgrid[Y0:Y0 + data.shape[0], X0:X0 + data.shape[1]]
    hosts = np.flatnonzero((snr >= P["ellipMinSnr"]) & (snr < P["brightCorrSigma"])
                           & (S["ext"] == 0) & (amps > 0))
    if only is not None:
        for k in only:
            if explain and k not in hosts:
                print(f"    source {k} at ({xy[k, 0]:.1f}, {xy[k, 1]:.1f}) is not a candidate: peak S/N "
                      f"{snr[k]:.1f} (needs {P['ellipMinSnr']:g}..{P['brightCorrSigma']:g}), "
                      f"extended={S['ext'][k] > 0}, flux {amps[k]:.3g}")
        hosts = np.array([k for k in only if k in hosts], int)
    used, accepted, nTry = set(), [], 0
    for k0 in hosts[np.argsort(-amps[hosts])]:
        j = int(k0)
        if j in used:
            continue
        x, y = xy[j]
        m2 = good & (np.hypot(xx - x, yy - y) < 2 * fwhm) & (var > 0)
        c2Loc = np.mean(resid[m2] ** 2 / var[m2]) if m2.sum() else np.nan
        if m2.sum() < 20 or c2Loc < P["ellipChi2Min"]:
            if explain:
                print(f"    ({x:.1f}, {y:.1f}): local chi2/px {c2Loc:.2f} < {P['ellipChi2Min']:g} "
                      f"(fit variance incl. sysFrac) -> not tried")
            continue
        near = [k for k in tree.query_ball_point(xy[j], P["ellipGroupFwhm"] * fwhm)
                if k != j and k not in used and S["ext"][k] == 0 and amps[k] > 0
                and fit["comps"][k] is not None]
        gaiaNear = [k for k in near if S["fromGaia"][k]]
        if (S["fromGaia"][j] and gaiaNear) or len(gaiaNear) > 1:
            if explain:
                print(f"    ({x:.1f}, {y:.1f}): another Gaia source within {P['ellipGroupFwhm']:g} "
                      f"FWHM -> not merged (two Gaia stars)")
            continue
        gsrc = j if S["fromGaia"][j] else (gaiaNear[0] if gaiaNear else None)
        grp = list(dict.fromkeys(([gsrc] if gsrc is not None else []) +
                                 [k for k in [j] + near if not S["fromGaia"][k]]))
        if any(fit["comps"][k] is None for k in grp):
            continue
        stamps = {}
        own = np.zeros(data.shape)
        for k in grp:
            ck = fit["comps"][k]
            st = np.zeros(data.shape)
            st[ck["ys"], ck["xs"]] = ck["stamp"]
            stamps[k] = st
            own += amps[k] * st
        T = resid + own                                # the group's light alone
        f_ = amps[grp]
        cx, cy = np.sum(f_ * xy[grp, 0]) / f_.sum(), np.sum(f_ * xy[grp, 1]) / f_.sum()
        reg = good & (np.hypot(xx - cx, yy - cy) < 3 * fwhm) & (var > 0)
        if reg.sum() < 30:
            continue
        w = 1.0 / var[reg]
        Tr = T[reg]
        chiPt = float(np.sum((Tr - own[reg]) ** 2 * w))
        pPt = 3 * len(grp)
        nTry += 1
        others = [k for k in grp if k != gsrc]
        variants = [("one", None, grp)]
        if gsrc is not None and others:
            variants.append(("star+gal", gsrc, others))
        best = None
        for vname, keepPt, repl in variants:
            fr = amps[repl]
            gx = np.sum(fr * xy[repl, 0]) / fr.sum()
            gy = np.sum(fr * xy[repl, 1]) / fr.sum()
            fixed = stamps[keepPt][reg] if keepPt is not None else None
            for prof in ("gauss", "exp"):
                def comps_(p):
                    m = _ellipModel(psf, p[0], p[1], np.exp(p[2]), 0.1 + 0.9 / (1 + np.exp(-p[3])),
                                    p[4], data.shape, X0, Y0, prof)[reg]
                    A = [m] if fixed is None else [m, fixed]
                    A = np.array(A)
                    M = (A * w) @ A.T
                    try:
                        fl = np.linalg.solve(M + 1e-12 * np.eye(len(A)), (A * w) @ Tr)
                    except np.linalg.LinAlgError:
                        fl = np.zeros(len(A))
                    return A, fl

                def resFn(p):
                    A, fl = comps_(p)
                    return (Tr - fl @ A) * np.sqrt(w)

                s0 = np.log(0.7 * psfSigma if prof == "gauss" else 0.5 * psfSigma)
                try:
                    sol = least_squares(resFn, [gx, gy, s0, 1.0, 0.0],
                                        x_scale=[0.5, 0.5, 0.3, 0.5, 0.3],
                                        bounds=([gx - fwhm, gy - fwhm, np.log(0.15), -6, -10],
                                                [gx + fwhm, gy + fwhm, np.log(3 * fwhm), 6, 10]),
                                        max_nfev=200)
                except Exception as e:
                    print(f"    elliptical fit ({vname}, {prof}) at ({gx:.1f}, {gy:.1f}) FAILED: "
                          f"{type(e).__name__}: {e}")
                    if explain:
                        traceback.print_exc()
                    continue
                A, fl = comps_(sol.x)
                chi = float(np.sum((Tr - fl @ A) ** 2 * w))
                sa, q, th = float(np.exp(sol.x[2])), float(0.1 + 0.9 / (1 + np.exp(-sol.x[3]))), float(sol.x[4])
                pM = 6 + (3 if keepPt is not None else 0)
                need = P["ellipDchi2"] + 5.0 * max(0, pM - pPt)
                ok_ = (np.all(fl > 0) and chiPt - chi >= need and sa >= 0.3 * psfSigma
                       and q >= 0.15)
                if verboseEllip:
                    print(f"    try {vname:8s} {prof:5s} at ({sol.x[0]:.1f}, {sol.x[1]:.1f}): "
                          f"{len(grp)} point(s) chi2 {chiPt:.0f} -> {chi:.0f} (needs -{need:.0f}); "
                          f"scale {sa:.2f} px, q {q:.2f}, PA {np.degrees(th) % 180:.0f} deg"
                          f"{'' if np.all(fl > 0) else ', negative flux'} -> {'ok' if ok_ else 'no'}")
                score = chi - chiPt + need
                if ok_ and (best is None or score < best[0]):
                    best = (score, vname, keepPt, repl, sol.x[0], sol.x[1], sa, q, th, prof, chi)
        if best is not None:
            _, vname, keepPt, repl, ex, ey, sa, q, th, prof, chi = best
            accepted.append((vname, keepPt, repl, ex, ey, sa, q, th, prof, chiPt, chi))
            used.update(grp)
    if not accepted:
        return S, fit, nTry, 0
    S = dict(S, xy=S["xy"].copy(), ext=S["ext"].copy(), ref=S["ref"].copy())
    keep = np.ones(len(S["xy"]), bool)
    for vname, keepPt, repl, ex, ey, sa, q, th, prof, c0, c1 in accepted:
        host = repl[0] if keepPt is not None else (next((k for k in repl if S["fromGaia"][k]), repl[0]))
        S["xy"][host] = (ex, ey)
        if S["fromGaia"][host]:            # a galaxy's Gaia centroid is unreliable: no drift limit
            S["ref"][host] = (ex, ey)
        S["ext"][host] = sa
        _ELLIP[int(S["uid"][host])] = (float(q), float(th), prof)
        for k in repl:
            if k != host:
                keep[k] = False
        print(f"    extended source ({vname}, {prof}) at ({ex:.1f}, {ey:.1f}) replaces {len(repl)} point "
              f"source(s){' next to the Gaia star' if keepPt is not None else ''}: scale {sa:.2f} px, "
              f"axis ratio {q:.2f}, PA {np.degrees(th) % 180:.0f} deg; local chi2 {c0:.0f} -> {c1:.0f}")
    S = _take(S, keep)
    _clampToGaia(S, P["gaiaMaxDriftPx"])
    f2 = _fit(exposure, psf, S, badBitmask, fit["modelFull"], fitkw)
    return S, f2, nTry, len(accepted)


def tryElliptical(run, xy, chi2Min=None, dchi2=None):
    """Try the elliptical-source test on one source of a finished run, printing every step.

    Shows why the source is or is not tried, the fitted models, the chi2 change and any error.
    The run is not changed.

    Parameters
    ----------
    run : `lsst.meas.crowd.session.CutoutRun`
        A finished run.
    xy : `tuple` [`float`, `float`]
        Position; the nearest source is tested.
    chi2Min : `float`, optional
        Override the trigger (``ellipChi2Min``).
    dchi2 : `float`, optional
        Override the acceptance bar (``ellipDchi2``).

    Returns
    -------
    result : `dict` or `None`
        ``kept``, ``S`` and ``fit`` (with the extended source if it was kept); None if the run's
        last fit has no per-source stamps.
    """
    if not _ORIG or _HUGE is None:
        enableSpeedups()
    final = run.outerHistory[-1]
    exp, res = final["exposure"], final["result"]
    S, fit = res["S"], res["snaps"][-1]["fit"]
    if fit.get("comps") is None:
        print("this run's last fit has no per-source stamps -- cannot test")
        return None
    P = dict(_params(run.config))
    P["poissonK"] = float(final.get("poissonK", 0.0) or 0.0)
    if chi2Min is not None:
        P["ellipChi2Min"] = chi2Min
    if dchi2 is not None:
        P["ellipDchi2"] = dchi2
    psf = exp.getPsf()
    c = exp.getBBox().getCenter()
    fwhm = L._fwhm(psf, c)
    psfSigma = fwhm / 2.355
    psfPeak = psf.computeKernelImage(c).array.max()
    noise = float(np.sqrt(np.nanmedian(exp.variance.array)))
    j = int(cKDTree(S["xy"]).query(xy)[1])
    print(f"nearest source: index {j} at ({S['xy'][j, 0]:.1f}, {S['xy'][j, 1]:.1f}), "
          f"{'Gaia' if S['fromGaia'][j] else 'non-Gaia'}, flux {fit['amps'][j]:.3g}, "
          f"peak S/N {fit['amps'][j] * psfPeak / noise:.1f}; FWHM {fwhm:.2f} px")
    S = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in S.items()}
    fitkw = dict(supportFrac=P["supportFrac"], sysFrac=P["sysFrac"], poissonK=P["poissonK"])
    nBefore = len(_ELLIP)
    S2, f2, nTry, nKeep = ellipTest(exp, psf, S, fit, res["modelFull"], P, fwhm, psfPeak, noise,
                                    run.badBitmask, fitkw, psfSigma, only=[j], explain=True)
    if nKeep:                       # do not leave the what-if in the global table
        for u in list(_ELLIP)[nBefore:]:
            _ELLIP.pop(u, None)
    print(f"tried {nTry}, kept {nKeep}")
    return dict(kept=bool(nKeep), S=S2, fit=f2)


def finalPositionPolish(exposure, psf, S, fit, badBitmask, P, fitkw, fwhm, psfSigma):
    """Re-optimise all source positions jointly.

    Gauss-Newton steps (capped at ``finalPolishCap`` px, Gaia drift limit kept) and refit,
    repeated while the total chi2 drops.  Fixes dipoles from positions that went stale when
    neighbours were added or removed.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The fitted exposure.
    psf : `lsst.afw.detection.Psf`
        PSF model.
    S : `dict`
        Source state.
    fit : `dict`
        Joint fit of ``S``.
    badBitmask : `int`
        Mask bits of pixels to ignore.
    P : `dict`
        Pipeline options (``final_polish_*``).
    fitkw : `dict`
        Keyword arguments of the joint fit.
    fwhm : `float`
        PSF FWHM [px].
    psfSigma : `float`
        PSF sigma [px].

    Returns
    -------
    S : `dict`
        Source state with the polished positions.
    fit : `dict`
        Joint fit (the input object if nothing improved).
    info : `dict`
        ``rounds``, ``moved``, ``chi0`` and ``chi1`` (total chi2 before / after).
    """
    data = exposure.image.array

    def chiAll(f):
        g = f["good"]
        return float(np.sum((data - f["modelFull"])[g] ** 2 / f["variance"][g]))

    S = dict(S)
    c0 = cPrev = chiAll(fit)
    best = fit
    allidx = np.arange(len(S["xy"]))
    moved, nR = 0, 0
    for r in range(1, P["finalPolishRounds"] + 1):
        before = S["xy"].copy()
        S["xy"] = _refineSubset(exposure, psf, S, best, allidx, P["finalPolishCap"],
                                P["centroidMinAmp"], P["freezeFwhm"] * fwhm, psfSigma)
        _clampToGaia(S, P["gaiaMaxDriftPx"])
        fNew = _fit(exposure, psf, S, badBitmask, best["modelFull"], fitkw)
        cNew = chiAll(fNew)
        if cNew >= cPrev:
            S["xy"] = before
            break
        d = np.hypot(*(S["xy"] - before).T)
        moved = max(moved, int((d > 0.01).sum()))
        best, cPrev, nR = fNew, cNew, r
        if d.max() < P["centroidShiftTol"]:
            break
    return S, best, dict(rounds=nR, moved=moved, chi0=c0, chi1=cPrev)


def runInnerAdaptive(exposure, psf, badBitmask, S, P, outerIdx=0, thresholdStart=None,
                     shapeNow=False, timer=None):
    """Run one outer pass of the adaptive pipeline.

    A warm fit of the current sources (Gaia starting positions or the previous pass), then detect -> add ->
    joint fit -> refine -> clean, repeated until the residual check says stop; then the halo,
    ring, position-polish, pair-split and galaxy tests.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        Background-subtracted cutout.
    psf : `lsst.afw.detection.Psf`
        PSF model.
    badBitmask : `int`
        Mask bits of pixels to ignore.
    S : `dict`
        Starting source state.
    P : `dict`
        Pipeline options.
    outerIdx : `int`, optional
        Outer-pass index.
    thresholdStart : `float`, optional
        First detection threshold [sigma].
    shapeNow : `bool`, optional
        Apply the shape cut in this pass.
    timer : `lsst.meas.crowd.fitLib.StepTimer`, optional
        Timer collecting the step durations.

    Returns
    -------
    result : `dict`
        Compatible with `fitLib.runInnerLoopVerbose`'s result (``modelFull``,
        ``residualFull``, ``peaks``, ``amps``, histories, ``snaps``), plus ``S``,
        ``brightCorr``, ``adaptive`` (the loop decisions), ``isGaia`` and ``gaiaIndex``.
    """
    if P["skyStat"] not in ("median", "q25"):
        raise ValueError(f"skyStat must be 'median' or 'q25', not {P['skyStat']!r}")
    if P["skyMedian"] not in (None, False, True, "plane", "mesh"):
        raise ValueError(f"skyMedian must be False, 'plane' (True) or 'mesh', not {P['skyMedian']!r}")
    timer = timer or L.TIMER
    bbox = exposure.getBBox()
    ny, nx = bbox.getHeight(), bbox.getWidth()
    X0, Y0 = bbox.getMinX(), bbox.getMinY()
    data = exposure.image.array
    badMask = (exposure.mask.array & badBitmask) != 0
    sh = psf.computeShape(bbox.getCenter())
    psfSigma = math.sqrt(0.5 * (sh.getIxx() + sh.getIyy()))
    fwhm = 2.355 * psfSigma
    psfPeak = psf.computeKernelImage(bbox.getCenter()).array.max()
    noise = float(np.sqrt(np.nanmedian(exposure.variance.array)))
    fitkw = dict(supportFrac=P["supportFrac"], sysFrac=P["sysFrac"], poissonK=P["poissonK"])
    if P["skyTerms"]:
        fitkw["skyTerms"] = int(P["skyTerms"])
    if P["skyJointMeshPx"]:
        fitkw["skyMeshPx"] = float(P["skyJointMeshPx"])
    target = float(P["targetSnr"] if P["targetSnr"] is not None else P["minSnr"])
    tFloor, thrMin, step = P["tFloor"], P["thresholdMin"], P["thresholdStep"]
    thr = float(thresholdStart if thresholdStart is not None else P["thresholdStart"])
    edgePx = (P["edgeMarginFwhm"] or 0.0) * fwhm
    padPx = P["gaiaPadFwhm"] * fwhm
    mergeSep = (P["mergeSeparationSigma"] or 2.0) * psfSigma
    sched = list(P["centroidShiftSchedule"] or [1.5, 0.8, 0.4, 0.2, 0.1])
    sched += [sched[-1]] * max(0, P["nCentroidRounds"] - len(sched))
    ts = sorted({3.0, 3.5, 4.0, 4.5, 5.0, 6.0, target, tFloor})

    coreLab = (satCoreLabels(exposure, fwhm, P["satZoneMinPx"]) if P["oneSourcePerSat"]
               else np.zeros((ny, nx), np.int32))
    okpix = ~badMask & np.isfinite(data)
    satNear = np.zeros((ny, nx), bool)              # near saturated pixels: exempt from the PSF
    try:                                            #   coverage cut (their cores are masked)
        satPix = (exposure.mask.array & exposure.mask.getPlaneBitMask("SAT")) != 0
        if satPix.any():
            from scipy.ndimage import distance_transform_edt
            satNear = distance_transform_edt(~satPix) <= 2.0 * fwhm
    except Exception:
        pass

    def rstd(img):                  # residual std over usable pixels only
        return float(np.nanstd(img[okpix]))

    zones = P.get("_satZones", np.zeros((0, 3)))
    zoneMask = P.get("_satZoneMask")
    if zoneMask is None or zoneMask.shape != (ny, nx):
        zoneMask = np.zeros((ny, nx), bool)
    if P["maskPadFwhm"] and badMask.any():           # flux of sources centred in the mask
        from scipy.ndimage import distance_transform_edt
        zoneMask = zoneMask | (distance_transform_edt(~badMask) <= P["maskPadFwhm"] * fwhm)

    def check(fit, model):
        resid = data - model
        return ca.residualExcess(resid, fit["variance"], fit["good"] & ~zoneMask, S["xy"],
                                 fit["amps"],
                                 X0, Y0, fwhm, psfPeak, noise, thresholds=ts,
                                 edgeFwhm=P["edgeFwhm"], brightSigma=P["brightPeakSigma"],
                                 haloFwhm=P["haloFwhm"], minSepFwhm=P["minSepFwhm"])

    fit, modelFull = None, np.zeros((ny, nx))
    skyRaw = data.copy() if P["skyMedian"] else None      # the cutout as handed to this pass
    if skyRaw is not None:
        skyBits = 0
        for name in BG_STATS_MASK:
            if name != "DETECTED":
                try:
                    skyBits |= exposure.mask.getPlaneBitMask(name)
                except Exception:
                    pass
        skyOk = ((exposure.mask.array & skyBits) == 0) & np.isfinite(skyRaw)
        satm = (exposure.mask.array & exposure.mask.getPlaneBitMask("SAT")) != 0
        if P["bgSatMaskFwhm"] and satm.any():
            from scipy.ndimage import distance_transform_edt
            skyOk &= distance_transform_edt(~satm) > P["bgSatMaskFwhm"] * fwhm
        skySig = np.sqrt(np.where(exposure.variance.array > 0, exposure.variance.array, np.inf))

    def updateSky(label):
        """Set the working image to raw - (median sky of raw - model between the stars)."""
        quiet = skyOk & (modelFull < P["skyQuietSigma"] * skySig)
        sigQ = skySig if P["skyStat"] == "q25" else None
        if P["skyMedian"] == "mesh":
            resid = skyRaw - modelFull
            ext = (_extendSkyInputs(bbox, resid, quiet, skySig, P.get("_bgSub"))
                   if P["skyExtendPx"] else None)
            if ext is not None:                       # an edge tile: + the neighbours' border
                residE, quietE, sigE, inner, nExt = ext
                surfE, grid, nb = _medianSkyMesh(residE, quietE, block=int(P["skyMeshPx"]),
                                                 minPix=int(P["skyMeshMinPix"]),
                                                 smooth=int(P["skyMeshSmooth"]),
                                                 sig=sigE if sigQ is not None else None,
                                                 centroids=True)
                plane = surfE[inner]
                extNote = f" + {nExt} px of the neighbouring detectors"
            else:
                plane, grid, nb = _medianSkyMesh(resid, quiet, block=int(P["skyMeshPx"]),
                                                 minPix=int(P["skyMeshMinPix"]),
                                                 smooth=int(P["skyMeshSmooth"]), sig=sigQ)
                extNote = ""
            coef = np.array([float(np.median(plane)), float(plane.min()), float(plane.max())])
            print(f"  sky ({label}, mesh {P['skyMeshPx']} px): median {coef[0]:+.3f}, range "
                  f"{coef[1]:+.2f} .. {coef[2]:+.2f}, from {nb}/{grid.size} cells of "
                  f"{int(quiet.sum())} px with model < {P['skyQuietSigma']:g} sigma{extNote}")
        else:
            plane, coef, nb = _medianSkyPlane(skyRaw - modelFull, quiet, sig=sigQ)
            print(f"  sky ({label}): {coef[0]:+.3f} (slopes {coef[1]:+.2f}, {coef[2]:+.2f} per "
                  f"width) from {nb} blocks of {int(quiet.sum())} px with model < "
                  f"{P['skyQuietSigma']:g} sigma")
        data[:] = skyRaw - plane.astype(data.dtype)
        return coef

    skyCoef = np.zeros(3)
    if skyRaw is not None and P["skyInitial"]:          # e.g. the visit's background added back:
        skyCoef = updateSky("initial, nothing modelled yet")   # a first sky before the first fit
    hist = dict(residStd=[rstd(data)], nPeaks=[0], nZero=[0])
    snaps, firstSeen, log = [], {}, []
    bcorr = {}
    bcCache = {} if P["brightCorrCache"] else None      # bright-star fit bases, kept for this pass
    stampPt = bbox.getCenter()

    def corrected(fit):
        """Return the model with the bright-star correction terms (updates the stamp sizes)."""
        nonlocal bcorr
        setStampSizes(S["xy"], fit["amps"], psf, stampPt, noise, fwhm, P["stampFloorSigma"])
        _setBfFluxes(S["xy"], fit["amps"])
        if not P["brightCorr"]:
            bcorr = {}
            return fit["modelFull"]
        with timer.step("[nested] bright-star corrections", outer=outerIdx):
            corr, bcorr = brightStarCorrections(exposure, S, fit, fit["modelFull"], psfPeak,
                                                noise, fwhm, badBitmask, P["brightCorrSigma"],
                                                P["brightCorrRadiusFwhm"],
                                                radial=P["brightCorrRadial"], zones=zones,
                                                haloModes=P["satHaloModes"],
                                                brightModes=P["brightAngularModes"],
                                                coreRings=P["brightCoreRingsPx"],
                                                coreSigma=P["brightCoreRingSigma"],
                                                coreModes=P["brightCoreModes"], cache=bcCache)
        return fit["modelFull"] + corr
    prevAmpUid = {}
    diag, stop, noProg = None, "maxInner", 0
    prevN, prevE = None, None
    rejected = np.asarray(P.get("_haloRejects", np.zeros((0, 2))), float).reshape(-1, 2).copy()
    shapeJudgedOnce = False

    if len(S["xy"]):
        with timer.step("warm-start fit", outer=outerIdx):
            fit = _fit(exposure, psf, S, badBitmask, None, fitkw)
            fit = _fit(exposure, psf, S, badBitmask, fit["modelFull"], fitkw)
        modelFull = corrected(fit)
        prevAmpUid = dict(zip(S["uid"].tolist(), fit["amps"]))
        hist = dict(residStd=[rstd(data - modelFull)], nPeaks=[len(S["xy"])],
                    nZero=[fit["nAtZero"]])
        print(f"  warm start: {len(S['xy'])} sources ({int(S['fromGaia'].sum())} Gaia), residual "
              f"std {hist['residStd'][0]:.3f}")

    for it in range(P["maxInner"]):
        times = {}

        def T(label):
            return timer.step(label, outer=outerIdx, inner=it)

        if skyRaw is not None and fit is not None:
            with T("sky (block medians)"):
                for r_ in range(max(1, int(P["skyRounds"]))):
                    if r_:                        # refit the fluxes on the new sky, then again
                        fit = _fit(exposure, psf, S, badBitmask, fit["modelFull"], fitkw)
                        modelFull = corrected(fit)
                    skyCoef = updateSky("block medians" + (f", round {r_ + 1}" if r_ else ""))

        print(f"\n--- outer {outerIdx + 1} | inner {it + 1} (cap {P['maxInner']}) | "
              f"threshold={thr:.2f}σ | sources={len(S['xy'])} ---")
        detIn = data - P["detectGain"] * modelFull
        wr = exposure.clone()
        wr.image.array[:] = detIn
        if fit is not None:
            wr.variance.array[:] = fit["variance"]
        wr.setPsf(psf)
        with T("detect on residual") as rec:
            fps = _detect(wr, thr, P["minPixels"], P["detectLocalBgPx"])
        times["detect"] = rec["seconds"]
        if fps is None:
            stop = "detection failed (background estimation)"
            break
        rawPeaks = [(pk.getFx(), pk.getFy()) for fp in fps for pk in fp.getPeaks()]

        # ---- filter the new candidates
        with T("filter new peaks") as rec:
            new, _ = L.collapseSaturatedPeaks(rawPeaks, exposure)
            if len(S["xy"]) and len(new) and fit is not None:
                isBright = fit["amps"] * psfPeak > P["brightPeakSigma"] * noise
                new, nRej = L.rejectNearBright(new, _xy(S), isBright, P["rejectFwhm"] * fwhm)
            if P["coarseCentroid"] and new:
                hw = max(int(round(P["coarseCentroidHwSigma"] * psfSigma)), 3)
                new = [L.windowedCentroid(detIn, (X0, Y0), x, y, hw) for x, y in new]
            new, _ = L.dropMaskedPeaks(new, exposure)
            new = [(x, y) for x, y in new
                   if X0 + edgePx <= x <= bbox.getMaxX() - edgePx
                   and Y0 + edgePx <= y <= bbox.getMaxY() - edgePx]
            if len(new) > 1:
                new = L.mergeClosePeaks(new, exposure, minSeparation=mergeSep)
            if new and len(S["xy"]):
                dd, _ = cKDTree(S["xy"]).query(np.asarray(new))
                new = [p for p, di in zip(new, dd) if di >= mergeSep]
            nRem = 0
            if new and coreLab.any() and len(S["xy"]):     # core already has its source
                taken = set(_labelAt(S["xy"], coreLab, X0, Y0).tolist()) - {0}
                lc = _labelAt(new, coreLab, X0, Y0)
                new = [p for p, l in zip(new, lc) if l not in taken]
            if new and P["rememberRejects"] and len(rejected):
                dd, _ = cKDTree(rejected).query(np.asarray(new))
                nRem = int((dd < mergeSep).sum())
                new = [p for p, di in zip(new, dd) if di >= mergeSep]
        times["filter"] = rec["seconds"]
        print(f"  {len(rawPeaks)} raw peaks -> {len(new)} new candidate(s)"
              + (f" ({nRem} skipped: already rejected this pass)" if nRem else ""))

        nAdded = 0
        if (new or snaps == []) and (len(S["xy"]) + len(new)) > 0:
            firstNewUid = S["nextUid"]
            S = _add(S, new)
            with T("joint fit") as rec:
                fit = _fit(exposure, psf, S, badBitmask, modelFull if fit is not None else None,
                           fitkw)
            times["fit"] = rec["seconds"]

            if P["refineCentroids"]:
                first = not snaps
                nRounds = P["nCentroidRounds"] if first else P["centroidRoundsAfterFirst"]
                if first:
                    idx = np.arange(len(S["xy"]))
                else:                          # new sources + their neighbours only
                    isnew = S["uid"] >= firstNewUid
                    idx = np.arange(len(S["xy"]))
                    if isnew.any():
                        dd, _ = cKDTree(S["xy"][isnew]).query(S["xy"])
                        idx = np.flatnonzero(dd < 2.0 * fwhm)
                    else:
                        idx = idx[:0]
                r, shift = -1, 0.0
                with T("refine centroids") as rec:
                    for r in range(nRounds if len(idx) else 0):
                        before = S["xy"].copy()
                        cap = sched[r] if first else P["laterShiftCap"]
                        S["xy"] = _refineSubset(exposure, psf, S, fit, idx, cap,
                                                P["centroidMinAmp"], P["freezeFwhm"] * fwhm,
                                                psfSigma)
                        _clampToGaia(S, P["gaiaMaxDriftPx"])
                        fit = _fit(exposure, psf, S, badBitmask, fit["modelFull"], fitkw)
                        shift = float(np.max(np.hypot(*(S["xy"] - before).T))) if len(before) else 0.0
                        if shift < P["centroidShiftTol"]:
                            break
                if P["satRefineWings"] and coreLab.any():
                    S["xy"], nMv = _refineSaturated(exposure, psf, S, fit, coreLab, X0, Y0, fwhm)
                    if nMv:
                        fit = _fit(exposure, psf, S, badBitmask, fit["modelFull"], fitkw)
                        print(f"    saturated stars: {nMv} position(s) refined from the wings")
                times["centroids"] = rec["seconds"]
                print(f"    centroids: {len(idx)} source(s), {r + 1} round(s), last max shift "
                      f"{shift:.3f}px")

            with T("prune + merge + bounds") as rec:
                bright = fit["amps"] * psfPeak > P["brightPeakSigma"] * noise
                alive, S["xy"] = _pruneMerge(fit, S, P["minSnr"], P["pruneSepSigma"] * psfSigma,
                                             bright, P["nearBrightFwhm"] * fwhm,
                                             P["nearBrightSnr"], P["protectGaia"],
                                             inZone=_zoneFlags(S["xy"], zoneMask, X0, Y0),
                                             zoneSnr=P["satZoneSnr"])
                x, y = S["xy"][:, 0], S["xy"][:, 1]
                m = np.where(S["fromGaia"], padPx, -edgePx)        # Gaia sources may sit just outside
                inside = ((x >= X0 - m) & (x <= bbox.getMaxX() + m) &
                          (y >= Y0 - m) & (y <= bbox.getMaxY() + m))
                nEdge = int((alive & ~inside).sum())
                lowCov = alive & inside & _lowCoverage(fit, S["xy"], P["minPsfCoverage"], satNear,
                                                       X0, Y0)
                nCov = int(lowCov.sum())
                S = _take(S, alive & inside & ~lowCov)
                if coreLab.any() and len(S["xy"]):
                    ampsNow = fit["amps"][np.flatnonzero(alive & inside)]
                    one = _onePerCore(S, ampsNow, coreLab, X0, Y0)
                    if not one.all():
                        print(f"  saturated cores: removed {int((~one).sum())} extra source(s) "
                              f"({int((~one & S['fromGaia']).sum())} of them Gaia entries)")
                        S = _take(S, one)
                if nEdge:
                    print(f"  dropped {nEdge} source(s) outside / within the edge margin")
                if nCov:
                    print(f"  dropped {nCov} source(s) with < {P['minPsfCoverage']:g} of their PSF "
                          f"on usable pixels (masked edges, trails, bad columns)")
                fit = _fit(exposure, psf, S, badBitmask, fit["modelFull"], fitkw) if len(S["xy"]) else None
            times["prune"] = rec["seconds"]
            if fit is None:
                stop = "everything pruned"
                break

            if P["useEliminateWeak"]:
                with T("eliminate weak") as rec:
                    S, fit = _eliminateWeak(exposure, psf, S, fit, badBitmask, P, fitkw, fwhm)
                times["eliminate weak"] = rec["seconds"]
            shapeRejected = []
            if shapeNow:
                with T("shape cut") as rec:
                    ju = None
                    if shapeJudgedOnce:          # only new sources and their neighbours
                        isnew = S["uid"] >= firstNewUid
                        ju = set()
                        if isnew.any():
                            dd, _ = cKDTree(S["xy"][isnew]).query(S["xy"])
                            ju = set(S["uid"][dd < 2.0 * fwhm].tolist())
                    S, fit, shapeRejected = _shapeCut(exposure, psf, S, fit, badBitmask, P, fitkw,
                                                      judgeUids=ju, psfSigma=psfSigma)
                    shapeJudgedOnce = True
                times["shape cut"] = rec["seconds"]

            modelFull = corrected(fit)
            resid = data - modelFull
            nAdded = int((S["uid"] >= firstNewUid).sum())
            if new:
                kept = set(S["uid"].tolist())
                lost = [p for k, p in enumerate(new) if firstNewUid + k not in kept]
                if lost:
                    rejected = np.vstack([rejected, np.asarray(lost, float).reshape(-1, 2)])
            isNew = S["uid"] >= firstNewUid
            prevAmp = np.array([prevAmpUid.get(u, np.nan) for u in S["uid"].tolist()])
            prevAmpUid = dict(zip(S["uid"].tolist(), fit["amps"]))
            for x, y in S["xy"]:
                firstSeen.setdefault((round(x, 1), round(y, 1)), it)
            oldStd, newStd = hist["residStd"][-1], rstd(resid)
            hist["residStd"].append(newStd)
            hist["nPeaks"].append(len(S["xy"]))
            hist["nZero"].append(fit["nAtZero"])
            if snaps and not P["keepAllFits"]:
                snaps[-1]["fit"] = _slim(snaps[-1]["fit"])
            snaps.append(dict(it=it, threshold=thr, detIn=detIn, rawPeaks=rawPeaks,
                              collapsedPeaks=new, mergedPeaks=_xy(S), mergedArr=S["xy"].copy(),
                              isNew=isNew, prevAmp=prevAmp,
                              footprintMask=L._footprintsToMask(fps, exposure), fit=fit,
                              residual=resid.copy(), stdBefore=oldStd, stdAfter=newStd,
                              times=times, badMask=badMask, shapeRejected=shapeRejected,
                              isGaia=S["fromGaia"].copy()))
            with T("residual check"):
                diag = check(fit, modelFull)
            print(f"  {len(S['xy'])} sources ({int(S['fromGaia'].sum())} Gaia, "
                  f"{int((S['ext'] > 0).sum())} extended, {nAdded} new kept), "
                  f"residual std {oldStd:.3f} -> {newStd:.3f}; time "
                  + ", ".join(f"{k}={v:.1f}s" for k, v in times.items()))
        elif not len(S["xy"]):
            print("  no sources yet")

        # ---- adaptive decision ---------------------------------------------------
        N = len(S["xy"])
        if diag is not None:
            missing, e, err = ca.isMissing(diag, target, P["zSig"], P["minExcess"])
            p_, n_ = ca.countsAt(diag, target)
        else:
            missing, e, err, p_, n_ = True, 0, 0.0, 0, 0
        growing = nAdded >= max(P["growMin"], P["growFrac"] * N)
        progress = nAdded > 0 and (prevN is None or N > prevN or (prevE is not None and e < prevE))
        atFloor = thr <= thrMin + 1e-9
        thrOld = thr
        print(f"  residual check at >={target:g}σ: +{p_}/-{n_} peaks, excess {e:+d} ± {err:.1f} "
              f"-> {'MISSING sources' if missing else 'consistent with noise'}")
        if growing and not atFloor:
            action = f"still finding sources ({nAdded} added) -> hold threshold {thr:.2f}σ"
        elif not atFloor:
            thr = max(thr + step, thrMin)
            action = f"lower threshold {thrOld:.2f} -> {thr:.2f}σ"
        elif growing and noProg < P["patience"]:
            action = f"at threshold floor, still adding ({nAdded}) -> continue"
        elif missing and thr > tFloor + 1e-9 and diag is not None:
            tNew = ca.pickThreshold(diag, P["fdr"], tFloor, thr)
            if tNew < thr - 1e-9:
                thr = tNew
                action = f"excess remains -> go deeper: threshold {thrOld:.2f} -> {thr:.2f}σ"
            else:
                stop, action = "excess remains, cannot go deeper (false-positive limit)", "STOP"
        else:
            stop = "residual clean" if not missing else "stalled (no progress)"
            action = "STOP"
        noProg = 0 if (progress or thr != thrOld) else noProg + 1
        if action != "STOP" and atFloor and noProg >= P["patience"] and thr == thrOld:
            stop, action = f"no progress for {noProg} iterations", "STOP"
        log.append(dict(it=it, threshold=thrOld, n=N, added=nAdded, pos=p_, neg=n_, excess=e,
                        missing=missing, action=action))
        print(f"  => {action}" + (f" ({stop})" if action == "STOP" else ""))
        prevN, prevE = N, e
        if action == "STOP":
            break
    else:
        print(f"  WARNING: hit maxInner={P['maxInner']} while still working -- raise maxInner")

    if skyRaw is not None and fit is not None:          # final sky for the final model, then fluxes
        with timer.step("sky (block medians)", outer=outerIdx):
            for r_ in range(max(1, int(P["skyRounds"]))):
                skyCoef = updateSky("final" + (f", round {r_ + 1}" if r_ else ""))
                fit = _fit(exposure, psf, S, badBitmask, fit["modelFull"], fitkw)
                modelFull = corrected(fit)
            diag = check(fit, modelFull)
            if snaps:
                snaps[-1].update(fit=fit, residual=(data - modelFull).copy())

    if P["dropHaloMimics"] and fit is not None and snaps and len(S["xy"]):
        import contextlib
        import io
        import types
        fake = types.SimpleNamespace(outerHistory=[dict(
            exposure=exposure, result=dict(S=S, snaps=[dict(fit=fit)], modelFull=modelFull))])
        with contextlib.redirect_stdout(io.StringIO()), \
                timer.step("end of pass: halo check", outer=outerIdx):
            tb = checkBrightNeighbours(fake, brightSnr=P["haloCheckSnr"],
                                       withinFwhm=P["haloCheckFwhm"], plot=False,
                                       verbose=False, similarMin=P["haloSimilarMin"])
        badIds = ([int(r["id"]) for r in tb if r["verdict"] == "doubtful"] if len(tb) else [])
        if badIds:
            keep = np.ones(len(S["xy"]), bool)
            keep[badIds] = False
            P["_haloRejects"] = np.vstack([np.asarray(P.get("_haloRejects", np.zeros((0, 2)))
                                                      ).reshape(-1, 2), S["xy"][~keep]])
            nTot = len(tb)
            S = _take(S, keep)
            fit = _fit(exposure, psf, S, badBitmask, fit["modelFull"], fitkw)
            modelFull = corrected(fit)
            diag = check(fit, modelFull)
            last = snaps[-1]
            last.update(fit=fit, mergedArr=S["xy"].copy(), mergedPeaks=_xy(S),
                        residual=(data - modelFull).copy(), isGaia=S["fromGaia"].copy(),
                        isNew=np.asarray(last["isNew"])[keep] if len(last["isNew"]) == len(keep)
                        else np.zeros(len(S["xy"]), bool),
                        prevAmp=np.asarray(last["prevAmp"])[keep] if len(last["prevAmp"]) == len(keep)
                        else np.full(len(S["xy"]), np.nan))
            print(f"  halo check: removed {len(badIds)} of {nTot} non-Gaia source(s) next to bright "
                  f"stars as halo mimics (repeat at >= {P['haloSimilarMin']} control angles or "
                  f"significance < 3); they will not be re-detected")
    if P["dropRingMimics"] and fit is not None and snaps and len(S["xy"]):
        with timer.step("end of pass: ring check", outer=outerIdx):
            badIds, nChk = ringMimics(exposure, S, fit, modelFull, P, fwhm, psfPeak, noise)
        if badIds:
            keep = np.ones(len(S["xy"]), bool)
            keep[badIds] = False
            P["_haloRejects"] = np.vstack([np.asarray(P.get("_haloRejects", np.zeros((0, 2)))
                                                      ).reshape(-1, 2), S["xy"][~keep]])
            S = _take(S, keep)
            fit = _fit(exposure, psf, S, badBitmask, fit["modelFull"], fitkw)
            modelFull = corrected(fit)
            diag = check(fit, modelFull)
            last = snaps[-1]
            last.update(fit=fit, mergedArr=S["xy"].copy(), mergedPeaks=_xy(S),
                        residual=(data - modelFull).copy(), isGaia=S["fromGaia"].copy(),
                        isNew=np.asarray(last["isNew"])[keep] if len(last["isNew"]) == len(keep)
                        else np.zeros(len(S["xy"]), bool),
                        prevAmp=np.asarray(last["prevAmp"])[keep] if len(last["prevAmp"]) == len(keep)
                        else np.full(len(S["xy"]), np.nan))
        print(f"  ring check: removed {len(badIds)} of {nChk} faint non-Gaia source(s) around bright "
              f"stars that do not stand out from the star's wing at their radius (S/N < "
              f"{P['ringSnr']:g}); they will not be re-detected")
    def _polish(label):
        nonlocal S, fit, modelFull, diag
        with timer.step("end of pass: position polish", outer=outerIdx):
            S, fNew, info = finalPositionPolish(exposure, psf, S, fit, badBitmask, P, fitkw, fwhm,
                                                psfSigma)
        if fNew is not fit:
            fit = fNew
            modelFull = corrected(fit)
            diag = check(fit, modelFull)
            snaps[-1].update(fit=fit, mergedArr=S["xy"].copy(), mergedPeaks=_xy(S),
                             residual=(data - modelFull).copy(), isGaia=S["fromGaia"].copy())
        print(f"  {label}: {info['rounds']} round(s), up to {info['moved']} source(s) "
              f"moved, total chi2 {info['chi0']:.4g} -> {info['chi1']:.4g} "
              f"({100 * (info['chi0'] - info['chi1']) / max(info['chi0'], 1e-12):+.2f}%)")

    if P["finalPolish"] and fit is not None and snaps and len(S["xy"]):
        _polish("final position polish")
    if P["splitTest"] and fit is not None and snaps and len(S["xy"]):
        with timer.step("end of pass: split test", outer=outerIdx):
            S_new, fNew, nTry, nKeep = splitTest(exposure, psf, S, fit, modelFull, P, fwhm,
                                                 psfPeak, noise, badBitmask, fitkw)
        print(f"  split test: {nTry} source(s) with a lopsided residual tried as pairs, "
              f"{nKeep} second source(s) kept")
        if nKeep:
            S, fit = S_new, fNew
            modelFull = corrected(fit)
            diag = check(fit, modelFull)
            snaps[-1].update(fit=fit, mergedArr=S["xy"].copy(), mergedPeaks=_xy(S),
                             residual=(data - modelFull).copy(), isGaia=S["fromGaia"].copy(),
                             isNew=np.zeros(len(S["xy"]), bool),
                             prevAmp=np.full(len(S["xy"]), np.nan))
            if P["finalPolish"]:
                _polish("position polish after split")
    if P["ellipTest"] and fit is not None and snaps and len(S["xy"]):
        with timer.step("end of pass: elliptical test", outer=outerIdx):
            S_new, fNew, nTry, nKeep = ellipTest(exposure, psf, S, fit, modelFull, P, fwhm,
                                                 psfPeak, noise, badBitmask, fitkw, psfSigma)
        print(f"  elliptical test: {nTry} badly fitted source(s) tried as elliptical extended "
              f"sources, {nKeep} kept")
        if nKeep:
            S, fit = S_new, fNew
            modelFull = corrected(fit)
            diag = check(fit, modelFull)
            snaps[-1].update(fit=fit, mergedArr=S["xy"].copy(), mergedPeaks=_xy(S),
                             residual=(data - modelFull).copy(), isGaia=S["fromGaia"].copy(),
                             isNew=np.zeros(len(S["xy"]), bool),
                             prevAmp=np.full(len(S["xy"]), np.nan))
    finalMissing = bool(ca.isMissing(diag, target, P["zSig"], P["minExcess"])[0]) if diag else True
    ampsOut = np.array([]) if fit is None else fit["amps"].copy()
    if P["brightCorrFlux"] not in ("psf", "total", "shared", "projected"):
        raise ValueError("brightCorrFlux must be 'psf', 'total', 'shared' or 'projected', not "
                         f"{P['brightCorrFlux']!r}")
    if P["brightCorrFlux"] == "shared" and fit is not None:
        nShared = shareCorrections(bcorr, fit)
        if nShared:
            print(f"  bright-star corrections: the light of {nShared} overlapping corrected "
                  f"star(s) shared out by their PSF models")
    fluxKey = {"psf": "flux", "projected": "fluxProj"}.get(P["brightCorrFlux"], "fluxTotal")
    for j, d in bcorr.items():
        if j < len(ampsOut):
            # saturated stars: the correction is constrained only around the masked core, so its
            # total light there is an extrapolation -- they keep the PSF-shaped flux term
            add = d.get(fluxKey, np.nan)
            ampsOut[j] += d["flux"] if (_ownSat(d) or not np.isfinite(add)) else add
    if P["brightCorr"]:
        printBrightCorrections(bcorr)
    return dict(modelFull=modelFull, residualFull=data - modelFull, peaks=_xy(S),
                amps=ampsOut, brightCorr=bcorr,
                residStdHistory=hist["residStd"], nPeaksHistory=hist["nPeaks"],
                nZeroAmpHistory=hist["nZero"], firstSeen=firstSeen, snaps=snaps,
                S=S, isGaia=S["fromGaia"].copy(), gaiaIndex=S["gaia"].copy(),
                adaptive=dict(final=diag, target=target, missing=finalMissing, stop=stop,
                              log=log, nInner=len(log)), skyPlane=skyCoef.copy())


# =====================================================================
# Adaptive outer loop
# =====================================================================
def psfStarImage(exposure, fit, idx):
    """Return the image with every source's model subtracted except the PSF stars ``idx``.

    Each PSF star is left alone on (data - neighbours' models): the input for a standard PSF
    determiner in a crowded field.  The joint fit's own model is used (without the bright-star
    correction terms, which describe the PSF mismatch the new PSF should capture).

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The fitted exposure (not changed).
    fit : `dict`
        Joint fit (`fitLib.jointPsfFitDiag`) of that exposure.
    idx : sequence [`int`]
        The PSF stars (indices into the fit).

    Returns
    -------
    image : `numpy.ndarray`
        The data minus the model, plus the PSF stars' models.
    """
    out = np.array(exposure.image.array, dtype=float) - fit["modelFull"]
    for j in idx:
        c = fit["comps"][j]
        if c is not None:
            out[c["ys"], c["xs"]] += fit["amps"][j] * c["stamp"]
    return out


def refitPsfPiff(exposure, psf, res, P, point, verbose=True):
    """Refit the PSF with PIFF (the Rubin pipelines' PSF determiner) on neighbour-subtracted stars.

    The clean PSF stars of the pass (`selectPsfStars`) are left alone on an image with every other
    source's model subtracted (`psfStarImage`), turned into PSF candidates at their fitted
    positions (``MakePsfCandidatesTask``) and handed to ``PiffPsfDeterminerTask``
    (``lsst.meas.extensions.piff``).  The wings beyond PIFF's stamp and the regularisation are
    applied afterwards, as for the other refits.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The fitted exposure of the pass.
    psf : `lsst.afw.detection.Psf`
        The pass's PSF.
    res : `dict`
        Result of `runInnerAdaptive`.
    P : `dict`
        Pipeline options (``psfStack*`` for the star selection, ``piff*``).
    point : `lsst.geom.Point2D`
        Where the PSF is evaluated (the cutout centre).
    verbose : `bool`, optional
        Print what was done.

    Returns
    -------
    psf : `lsst.afw.detection.Psf`
        The PIFF PSF.

    Raises
    ------
    RuntimeError
        Too few PSF stars, or no usable candidates.
    """
    fit = res["snaps"][-1]["fit"]
    fwhm = L._fwhm(psf, point)
    k = psf.computeKernelImage(point).array
    psfPeak = float(k.max() / k.sum())
    noise = float(np.sqrt(np.nanmedian(exposure.variance.array)))
    idx = selectPsfStars(exposure, res, fwhm, psfPeak, noise, P, verbose=verbose)
    if len(idx) < P["piffMinStars"]:
        raise RuntimeError(f"{len(idx)} clean PSF stars, PIFF needs >= {P['piffMinStars']}")
    clean = exposure.clone()
    keepLight = np.union1d(idx, np.asarray(res.get("lightFakes", []), int))   # fakes' light is the
    clean.image.array[:] = psfStarImage(exposure, fit, keepLight).astype(     # stars' own wings
        clean.image.array.dtype)
    clean.setPsf(psf)
    xy = np.asarray(res["S"]["xy"], float)[idx]
    amps = np.asarray(fit["amps"], float)
    peaks = np.array([amps[j] * psfPeak if j < len(amps) else 0.0 for j in idx])
    psfNew, nCands, cfg, model, stamp = fitPiff(clean, xy, peaks, P, verbose=verbose)
    if verbose:
        print(f"  PIFF PSF refit: {nCands} neighbour-subtracted stars (of {len(idx)} selected), "
              f"spatial order {cfg.spatialOrder}, model {model} px, stamps {stamp} px; FWHM {fwhm:.3f} -> "
              f"{L._fwhm(psfNew, point):.3f} px")
    return psfNew


def fitPiff(clean, xy, peaks, P, spatialOrder=None, verbose=True):
    """Fit a PIFF PSF to stars on a neighbour-subtracted image.

    Each star becomes a PSF candidate at its position, with a circular footprint and peak (the
    stack's candidate code needs them); stars whose stamp does not fit in the image are left out.
    The PIFF model is ``piffStampSize`` px on stamps 2 px larger (PIFF's own size check rejects a
    star whose stamp is not larger than the model, by a rounding error).

    Parameters
    ----------
    clean : `lsst.afw.image.Exposure`
        Image with the stars alone (every other source subtracted); its PSF is the starting one.
    xy : `numpy.ndarray`
        Star positions (parent px), shape (N, 2).
    peaks : `numpy.ndarray`
        Peak value of every star (for the footprints).
    P : `dict`
        Pipeline options (``piffStampSize``, ``piffSpatialOrder``).
    spatialOrder : `int`, optional
        Polynomial order of the PSF's variation over the image (default ``piffSpatialOrder``).
    verbose : `bool`, optional
        Print a report if PIFF fails.

    Returns
    -------
    psf : `lsst.afw.detection.Psf`
        The PIFF PSF.
    nCands : `int`
        Stars given to PIFF.
    cfg : `lsst.pex.config.Config`
        The PIFF determiner's configuration.
    model, stamp : `int`
        PIFF model size and star stamp size [px].
    """
    from lsst.daf.base import PropertyList
    from lsst.meas.extensions.piff.piffPsfDeterminer import PiffPsfDeterminerTask
    xy = np.asarray(xy, float).reshape(-1, 2)
    schema = L.afwTable.SourceTable.makeMinimalSchema()
    centroid = L.afwTable.Point2DKey.addFields(schema, "centroid", "fitted position", "pixel")
    schema.getAliasMap().set("slot_Centroid", "centroid")
    cat = L.afwTable.SourceCatalog(schema)
    model = int(P["piffStampSize"])               # PIFF's model size
    stamp = model + 2                             # star stamps a little larger: PIFF rejects a star
    #   whose stamp is not larger than the model by its own floating-point check (25 px stamps
    #   failed as "smaller than 25.000000000000004 px" on one side of a detector)
    ebox = clean.getBBox()
    for (x, y), pk in zip(xy, peaks):
        # every candidate needs a footprint with a peak: the stack's PSF-candidate code reads it
        # without checking (a catalogue of bare positions crashes the kernel)
        center = L.geom.Point2I(int(round(x)), int(round(y)))
        h = stamp // 2 + 1                       # the whole stamp must fit (the stack's candidate
        if (center.getX() - h < ebox.getMinX() or center.getX() + h > ebox.getMaxX()   # code fails
                or center.getY() - h < ebox.getMinY() or center.getY() + h > ebox.getMaxY()):
            continue                             #   on the rest, then on its own warning)
        spans = L.afwGeom.SpanSet.fromShape(stamp // 2, L.afwGeom.Stencil.CIRCLE,
                                            offset=center).clippedTo(ebox)
        if spans.getArea() == 0:
            continue
        fp = L.afwDetect.Footprint(spans, ebox)
        fp.addPeak(float(x), float(y), float(pk))
        rec = cat.addNew()
        rec.setFootprint(fp)
        rec.set(centroid, L.geom.Point2D(float(x), float(y)))
    if not len(cat):
        raise RuntimeError("no PSF star inside the image")
    cat = cat.copy(deep=True)                     # contiguous, as the tasks require
    mkCfg = L.MakePsfCandidatesTask.ConfigClass()
    mkCfg.kernelSize = stamp
    cands = L.MakePsfCandidatesTask(config=mkCfg).run(cat, exposure=clean).psfCandidates
    cands = L._filterValidPsfCandidates(cands, verbose=verbose)
    if not cands:
        raise RuntimeError("no usable PSF candidates")
    cfg = PiffPsfDeterminerTask.ConfigClass()
    cfg.spatialOrder = int(P["piffSpatialOrder"] if spatialOrder is None else spatialOrder)
    for name in ("stampSize", "kernelSize"):     # the field's name depends on the stack version
        if hasattr(cfg, name):
            setattr(cfg, name, stamp)
    if hasattr(cfg, "modelSize"):
        cfg.modelSize = model
    try:
        out = PiffPsfDeterminerTask(config=cfg).determinePsf(clean, cands, PropertyList())
    except Exception:
        if verbose:
            _piffFailureReport(clean, xy, stamp, cfg)
            _piffWhy(PiffPsfDeterminerTask, cfg, clean, cands, PropertyList)
        raise
    psfNew = out[0] if isinstance(out, tuple) else out
    return psfNew, len(cands), cfg, model, stamp


def psfFitQuality(run, minSnr=50.0, half=8, core=4.0, minStars=8, interior=None):
    """How well a tile's PSF fits its bright stars: chi2 of their stacked residual.

    The residual of the joint fit (without the bright-star correction terms, which would absorb a
    PSF error) is cut out around every star with peak S/N >= ``minSnr`` whose box has no bad pixel,
    divided by the star's flux and stacked.  Each pixel's mean is compared with its star-to-star
    scatter / sqrt(N): noise and neighbours (crowding) average away and give a chi2 per core pixel
    of about 1, a PSF error is the same in every star and gives much more.  Each box's level (the
    median of its edge ring) is subtracted first, so the light of unmodelled faint stars under all
    of them does not count as a PSF error.

    Parameters
    ----------
    run : `lsst.meas.crowd.session.CutoutRun`
        A fitted tile (its last pass is used).
    minSnr : `float`, optional
        Stars with at least this peak S/N are used.
    half : `int`, optional
        Half-size of the stacked boxes [px].
    core : `float`, optional
        Radius [px] within which the chi2 is averaged.
    minStars : `int`, optional
        Fewer usable stars: chi2 is NaN (cannot judge).
    interior : `lsst.geom.Box2I`, optional
        Only stars inside it.

    Returns
    -------
    quality : `dict`
        ``chi2`` (mean over the core pixels of (stack mean / its error)^2), ``nStars`` and
        ``peakFrac`` (largest core residual as a fraction of the PSF peak).
    """
    h = run.outerHistory[-1]
    exposure, res, psf = h["exposure"], h["result"], h["psf"]
    fit = res["snaps"][-1]["fit"]
    data = np.asarray(exposure.image.array, float)
    var = np.asarray(exposure.variance.array, float)
    bad = ~np.isfinite(data) | ~(var > 0) | ((exposure.mask.array & run.badBitmask) != 0)
    resid = data - np.asarray(fit["modelFull"], float)
    eb = exposure.getBBox()
    X0, Y0 = eb.getMinX(), eb.getMinY()
    point = eb.getCenter()
    k = psf.computeKernelImage(point).array
    psfPeak = float(k.max() / k.sum())
    noise = float(np.sqrt(np.nanmedian(var)))
    amps = np.asarray(fit["amps"], float)
    xy = np.asarray(res["S"]["xy"], float)
    snr = amps * psfPeak / noise
    ny, nx = data.shape
    yy, xx = np.mgrid[-half:half + 1, -half:half + 1]
    rr = np.hypot(xx, yy)
    outer = rr > half - 1.5                      # each box's edge ring: its local level
    stamps = []
    for j in np.flatnonzero(snr >= minSnr):
        x, y = xy[j]
        if interior is not None and not (interior.getMinX() <= x <= interior.getMaxX()
                                         and interior.getMinY() <= y <= interior.getMaxY()):
            continue
        ix, iy = int(round(x)) - X0, int(round(y)) - Y0
        if ix - half < 0 or iy - half < 0 or ix + half >= nx or iy + half >= ny:
            continue
        sl = (slice(iy - half, iy + half + 1), slice(ix - half, ix + half + 1))
        if bad[sl].any():
            continue
        r = resid[sl]
        stamps.append((r - np.median(r[outer])) / amps[j])   # unmodelled faint light: a pedestal
    n = len(stamps)
    if n < max(minStars, 2):
        return dict(chi2=float("nan"), nStars=n, peakFrac=float("nan"))
    st = np.array(stamps)
    mean = st.mean(axis=0)
    err = st.std(axis=0, ddof=1) / np.sqrt(n)
    inCore = (rr <= core) & (err > 0)
    return dict(chi2=float(np.mean((mean[inCore] / err[inCore]) ** 2)), nStars=n,
                peakFrac=float(np.abs(mean[inCore]).max() / psfPeak))


def _piffWhy(task, cfg, exposure, cands, PropertyList, maxLines=40):
    """Rerun a failed PIFF fit with PIFF's own logging on and print what it says about the stars.

    PIFF reports why it flags a star through Python logging, which the pipeline's log does not
    capture; this collects it (distinct lines, at most ``maxLines``) and prints it.
    """
    import io
    import logging
    import sys
    buf = io.StringIO()
    handler = logging.StreamHandler(buf)
    handler.setLevel(logging.DEBUG)
    handler.setFormatter(logging.Formatter("%(name)s %(levelname)s: %(message)s"))
    root = logging.getLogger()
    oldLevel = root.level
    root.addHandler(handler)
    root.setLevel(logging.DEBUG)
    err = None
    try:
        if hasattr(cfg, "piffLoggingLevel"):       # the highest level this stack's config allows
            for level in (3, 2, 1):
                try:
                    cfg.piffLoggingLevel = level
                    if hasattr(cfg, "validate"):
                        cfg.validate()
                    break
                except Exception:
                    continue
        task(config=cfg).determinePsf(exposure, cands, PropertyList())
    except Exception as e:
        err = e
    finally:
        root.removeHandler(handler)
        root.setLevel(oldLevel)
    seen, lines = set(), []
    for line in buf.getvalue().splitlines():
        key = line.strip()
        if key and key not in seen and not key.startswith(("matplotlib", "PIL", "asyncio")):
            seen.add(key)
            lines.append(line)
    print(f"  PIFF's own messages on the rerun ({len(lines)} distinct; rerun "
          f"{'failed: ' + type(err).__name__ if err else 'succeeded'}):", file=sys.stdout)
    for line in lines[:maxLines]:
        print("    | " + line[:300])
    if len(lines) > maxLines:
        print(f"    | ... {len(lines) - maxLines} more")


def _hsmCheck(exposure, xy, stamp, maxShow=5):
    """Measure every star's adaptive moments (GalSim HSM, as PIFF does when it sets a star up) and
    print how many fail and why."""
    try:
        import galsim
    except ImportError:
        print("    (GalSim not available: no HSM check)")
        return
    box = exposure.getBBox()
    X0, Y0 = box.getMinX(), box.getMinY()
    img, var = exposure.image.array, exposure.variance.array
    ny, nx = img.shape
    h = stamp // 2
    ok, fails, sigmas = 0, [], []
    for x, y in np.asarray(xy, float):
        ix, iy = int(round(x)) - X0, int(round(y)) - Y0
        if ix - h < 0 or iy - h < 0 or ix + h >= nx or iy + h >= ny:
            fails.append((x, y, "stamp beyond the cutout"))
            continue
        sub = np.ascontiguousarray(img[iy - h:iy + h + 1, ix - h:ix + h + 1], float)
        w = np.ascontiguousarray(1.0 / np.where(var[iy - h:iy + h + 1, ix - h:ix + h + 1] > 0,
                                                 var[iy - h:iy + h + 1, ix - h:ix + h + 1], np.inf))
        try:
            m = galsim.hsm.FindAdaptiveMom(galsim.Image(sub), weight=galsim.Image(w), strict=True)
            ok += 1
            sigmas.append(m.moments_sigma)
        except Exception as e:
            fails.append((x, y, f"{type(e).__name__}: {str(e).splitlines()[0][:120]}"))
    msg = f"    HSM moments (as PIFF measures them): {ok} ok"
    if sigmas:
        msg += f" (sigma median {np.median(sigmas):.2f} px)"
    print(msg + f", {len(fails)} failed")
    for x, y, why in fails[:maxShow]:
        print(f"      ({x:.1f}, {y:.1f}): {why}")


def _piffFailureReport(exposure, xy, stamp, cfg):
    """Print what PIFF saw under its stars: mask planes, variance and flux in their stamps."""
    try:
        box = exposure.getBBox()
        X0, Y0 = box.getMinX(), box.getMinY()
        ny, nx = exposure.image.array.shape
        h = stamp // 2
        sel = np.zeros((ny, nx), bool)
        sums, negs = [], 0
        for x, y in np.asarray(xy, float):
            ix, iy = int(round(x)) - X0, int(round(y)) - Y0
            ys, xs = slice(max(iy - h, 0), min(iy + h + 1, ny)), slice(max(ix - h, 0), min(ix + h + 1, nx))
            sel[ys, xs] = True
            sums.append(float(exposure.image.array[ys, xs].sum()))
        sums = np.asarray(sums)
        negs = int((sums <= 0).sum())
        m = exposure.mask
        planes = []
        for name, bit in sorted(m.getMaskPlaneDict().items(), key=lambda kv: kv[1]):
            frac = float(((m.array[sel] & (1 << bit)) != 0).mean())
            if frac > 0:
                planes.append(f"{name} {100 * frac:.1f}%")
        var = exposure.variance.array[sel]
        print(f"  PIFF failure report: {len(sums)} stars, stamp {stamp} px; stamp flux sum median "
              f"{np.median(sums):.4g}, {negs} with sum <= 0; variance in stamps min {var.min():.4g}, "
              f"median {np.median(var):.4g}, {int((~(var > 0)).sum())} px not > 0")
        print("    mask planes set in the stars' stamps: " + (", ".join(planes) or "none"))
        _hsmCheck(exposure, xy, stamp)
        bad = getattr(cfg, "badMaskPlanes", None)
        if bad is not None:
            print(f"    PIFF ignores pixels with: {list(bad)}")
        for name in ("minimumUnmaskedFraction", "maxSNR", "useCoordinates", "modelSize",
                     "samplingSize", "outlierNSigma", "outlierMaxRemove"):
            if hasattr(cfg, name):
                print(f"    PIFF {name} = {getattr(cfg, name)}")
    except Exception as e:                   # the report must never hide PIFF's own error
        print(f"  (PIFF failure report failed: {type(e).__name__}: {e})")


def selectPsfStars(exposure, res, fwhm, psfPeak, noise, P, verbose=True):
    """Select clean, bright, isolated, unsaturated point sources for the PSF stack.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The fitted exposure.
    res : `dict`
        Result of `runInnerAdaptive`.
    fwhm : `float`
        PSF FWHM [px].
    psfPeak : `float`
        Peak value of the unit-flux PSF.
    noise : `float`
        Typical pixel noise.
    P : `dict`
        Pipeline options (``psf_stack_*``).
    verbose : `bool`, optional
        Print the selection.

    Returns
    -------
    idx : `numpy.ndarray` [`int`]
        Indices of the selected stars, brightest first.
    """
    S = res["S"]
    fit = res["snaps"][-1]["fit"]
    amps = fit["amps"]
    xy = S["xy"]
    bb = exposure.getBBox()
    X0, Y0 = bb.getMinX(), bb.getMinY()
    snr = amps * psfPeak / noise
    ok = (snr >= P["psfStackMinSnr"]) & (S["ext"] == 0)
    sat = _satlike(exposure)
    if sat.any():
        from scipy.ndimage import binary_dilation
        nearSat = binary_dilation(sat, iterations=int(np.ceil(3 * fwhm)))
        ix = np.clip(np.round(xy[:, 0]).astype(int) - X0, 0, sat.shape[1] - 1)
        iy = np.clip(np.round(xy[:, 1]).astype(int) - Y0, 0, sat.shape[0] - 1)
        ok &= ~nearSat[iy, ix]
    h = 0.5 * fwhm * 4                                   # keep the stamp core inside the image
    ok &= ((xy[:, 0] > X0 + h) & (xy[:, 0] < bb.getMaxX() - h) &
           (xy[:, 1] > Y0 + h) & (xy[:, 1] < bb.getMaxY() - h))
    if len(xy) > 1:
        tree = cKDTree(xy)
        for j in np.flatnonzero(ok):
            nb = [k for k in tree.query_ball_point(xy[j], P["psfStackIsoFwhm"] * fwhm) if k != j]
            if any(amps[k] > 0.1 * amps[j] for k in nb):
                ok[j] = False
    rej = np.asarray(P.get("_haloRejects", np.zeros((0, 2))), float).reshape(-1, 2)
    if len(rej):                    # their light is back in the residual -> would bias the stack
        dd, _ = cKDTree(rej).query(xy)
        ok &= dd > 3.0 * fwhm
    idx = np.flatnonzero(ok)
    idx = idx[np.argsort(-amps[idx])][:P["psfStackN"]]
    if verbose:
        print(f"  PSF stack: {len(idx)} clean star(s) (of {int((snr >= P['psfStackMinSnr']).sum())} "
              f"with peak S/N >= {P['psfStackMinSnr']:g}; saturated / crowded / extended excluded)")
    return idx


def _starMask(shape, X0, Y0, pos, r):
    """Return the pixels within ``r`` px of any of the positions."""
    yy, xx = np.mgrid[Y0:Y0 + shape[0], X0:X0 + shape[1]]
    m = np.zeros(shape, bool)
    for x, y in pos:
        m |= (xx - x) ** 2 + (yy - y) ** 2 < r * r
    return m


def _chi2On(exposure, f, m):
    """Return the mean chi2 per pixel of a fit over a pixel mask."""
    m = m & f["good"]
    return float(np.mean((exposure.image.array - f["modelFull"])[m] ** 2
                         / exposure.variance.array[m])) if m.any() else np.nan


def _residualStack(resid, good, xy, amps, idx, X0, Y0, half, withErr=False):
    """Return the median residual/flux of stars on a grid centred on each (and optionally its error).

    Sampled at each star's sub-pixel position on a (2*half+1)^2 grid; NaN where fewer than three
    stars contribute.
    """
    from scipy.ndimage import map_coordinates
    u = np.arange(-half, half + 1)
    V, U = np.meshgrid(u, u, indexing="ij")
    g = good.astype(float)
    st = []
    for j in idx:
        x, y = xy[j]
        co = [(y - Y0 + V).ravel(), (x - X0 + U).ravel()]
        r = map_coordinates(resid, co, order=3, mode="nearest").reshape(V.shape)
        ok = map_coordinates(g, co, order=1, mode="nearest").reshape(V.shape) > 0.99
        st.append(np.where(ok, r / amps[j], np.nan))
    if not st:
        return None
    st = np.array(st)
    med = np.nanmedian(st, axis=0)
    nn = np.sum(np.isfinite(st), axis=0)
    med = np.where(nn >= 3, med, np.nan)
    if not withErr:
        return med
    # error of the median: 1.25 * robust sigma / sqrt(n)
    err = 1.2533 * 1.4826 * np.nanmedian(np.abs(st - med), axis=0) / np.sqrt(np.maximum(nn, 1))
    return med, err


def refinePsfMedian(exposure, psf, res, badBitmask, P, fitkw, fit0=None, verbose=True):
    """Correct the PSF core with the median residual/flux of the bright clean stars.

    The median is robust to neighbours, cosmic rays and per-star noise, so it keeps the shape
    error shared by the bright stars.  Applied within ``psfCoreRadiusFwhm`` FWHM (cosine
    taper), soft-thresholded, smoothed and cross-validated on two halves of the stars.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The fitted exposure.
    psf : `lsst.afw.detection.Psf`
        Current PSF.
    res : `dict`
        Result of `runInnerAdaptive`.
    badBitmask : `int`
        Mask bits of pixels to ignore.
    P : `dict`
        Pipeline options (``psf_core_*``).
    fitkw : `dict`
        Keyword arguments of the joint fit.
    fit0 : `dict`, optional
        Joint fit with ``psf`` (computed if not given).
    verbose : `bool`, optional
        Print each cycle.

    Returns
    -------
    psf : `lsst.afw.detection.Psf`
        The corrected PSF (the input PSF if no correction was kept).
    """
    from scipy.ndimage import gaussian_filter
    bb = exposure.getBBox()
    c = bb.getCenter()
    X0, Y0 = bb.getMinX(), bb.getMinY()
    kernel = psf.computeKernelImage(c).array.astype(float).copy()
    fwhm = L._fwhm(psf, c)
    noise = float(np.sqrt(np.nanmedian(exposure.variance.array)))
    S = res["S"]
    fit = fit0 if fit0 is not None else _fit(exposure, psf, S, badBitmask,
                                             res["snaps"][-1]["fit"]["modelFull"], fitkw)
    Pq = dict(P, psfStackMinSnr=P["psfCoreMinSnr"], psfStackN=60)
    idx = selectPsfStars(exposure, dict(res, snaps=[dict(fit=fit)]), fwhm, kernel.max(),
                         noise, Pq, verbose=False)
    if len(idx) < 6:
        if verbose:
            print(f"  PSF core: {len(idx)} bright clean star(s) (S/N >= {P['psfCoreMinSnr']:g}) "
                  f"-- too few, not corrected")
        return psf
    rmax = P["psfCoreRadiusFwhm"] * fwhm
    half = int(np.ceil(rmax)) + 1
    H = kernel.shape[0] // 2
    half = min(half, H)
    u = np.arange(-half, half + 1)
    R = np.hypot(*np.meshgrid(u, u))
    taper = np.where(R <= 0.6 * rmax, 1.0,
                     np.where(R >= rmax, 0.0, 0.5 * (1 + np.cos(np.pi * (R - 0.6 * rmax) / (0.4 * rmax)))))
    data = exposure.image.array
    A_, B_ = idx[0::2], idx[1::2]
    mA = _starMask(data.shape, X0, Y0, S["xy"][A_], rmax)
    mB = _starMask(data.shape, X0, Y0, S["xy"][B_], rmax)

    def corrected(f, sel, kbase):
        d, e = _residualStack(data - f["modelFull"], f["good"], S["xy"], f["amps"], sel, X0, Y0,
                              half, withErr=True)
        d, e = np.nan_to_num(d), np.nan_to_num(e, nan=np.inf)
        # keep only significant pixels (soft threshold): the outer, noise-dominated part of the
        # median punched holes into the kernel
        d = np.sign(d) * np.clip(np.abs(d) - P["psfSoftSigma"] * e, 0.0, None) * taper
        if P["psfSmoothPx"]:
            d = gaussian_filter(d, P["psfSmoothPx"])
        k = kbase.copy()
        sub = k[H - half:H + half + 1, H - half:H + half + 1]
        # never remove more than 70% of the PSF at a pixel (no holes)
        k[H - half:H + half + 1, H - half:H + half + 1] = np.maximum(sub + d, 0.3 * sub)
        if P.get("psfRegularize"):
            k = smoothPsfKernel(k, fwhm, P["psfRegCoreFwhm"], P["psfRegSigma"])
        return k / k.sum()

    cur = psf
    for cyc in range(max(1, P["psfCoreCycles"])):
        try:
            fA = _fit(exposure, L.kernelToLsstPsf(corrected(fit, A_, kernel)), S, badBitmask,
                      fit["modelFull"], fitkw)
            fB = _fit(exposure, L.kernelToLsstPsf(corrected(fit, B_, kernel)), S, badBitmask,
                      fit["modelFull"], fitkw)
        except ValueError as e:
            print(f"    PSF core cycle {cyc + 1}: {e}")
            break
        before = _chi2On(exposure, fit, mB) + _chi2On(exposure, fit, mA)
        after = _chi2On(exposure, fA, mB) + _chi2On(exposure, fB, mA)
        gain = (before - after) / max(before, 1e-12)
        keep = gain >= P["psfCvMinGain"]
        if verbose:
            print(f"    PSF core cycle {cyc + 1}: median of {len(idx)} bright stars, held-out "
                  f"chi2/px {before / 2:.2f} -> {after / 2:.2f} ({100 * gain:+.1f}%) "
                  f"({'kept' if keep else 'rejected'})")
        if not keep:
            break
        kernel = corrected(fit, idx, kernel)
        cur = L.kernelToLsstPsf(kernel)
        fit = _fit(exposure, cur, S, badBitmask, fit["modelFull"], fitkw)
    return cur


def smoothPsfKernel(kernel, fwhm, coreFwhm=1.5, sigma=1.0, maxPattern=1.5):
    """Return a hole-free, smooth version of a PSF kernel.

    Inside ``coreFwhm`` FWHM the kernel is kept.  Outside it is rebuilt as
    ``radial profile(r) * exp(angular pattern)``: the profile is the median of each 1-px ring
    (so a few holed pixels cannot pull it down), forced to decrease outwards; the pattern is
    ``log(kernel / profile)`` median-filtered over 5x5 px (removes isolated holes and hot pixels),
    smoothed by ``sigma`` px and clipped to +-``maxPattern``.  Smooth structure (ellipticity,
    lobes, spikes wider than ~2 px) survives; pixel-scale defects do not.

    Parameters
    ----------
    kernel : `numpy.ndarray`
        PSF kernel (odd size, centred).
    fwhm : `float`
        PSF FWHM [px].
    coreFwhm : `float`, optional
        Radius kept unchanged [FWHM].
    sigma : `float`, optional
        Smoothing of the angular pattern [px].
    maxPattern : `float`, optional
        Clip of the log angular pattern.

    Returns
    -------
    kernel : `numpy.ndarray`
        Smoothed, non-negative kernel summing to 1.
    """
    from scipy.ndimage import median_filter, gaussian_filter
    k = np.asarray(kernel, float)
    H = k.shape[0] // 2
    u = np.arange(-H, H + 1)
    R = np.hypot(*np.meshgrid(u, u))
    floor = max(k.max(), 1e-30) * 1e-9
    rb = np.round(R).astype(int)
    nr = rb.max() + 1
    prof = np.array([np.median(k[rb == i]) if np.any(rb == i) else np.nan for i in range(nr)])
    r0 = coreFwhm * fwhm
    i0 = int(np.ceil(r0))
    for i in range(i0 + 1, nr):                    # monotone non-increasing outside the core
        if np.isfinite(prof[i - 1]):
            prof[i] = min(prof[i], prof[i - 1]) if np.isfinite(prof[i]) else prof[i - 1]
    prof = np.maximum(np.nan_to_num(prof, nan=floor), floor)
    base = np.exp(np.interp(R, np.arange(nr), np.log(prof)))
    pat = np.log(np.maximum(k, floor) / base)
    pat = gaussian_filter(median_filter(pat, size=5, mode="nearest"), sigma, mode="nearest")
    smooth = base * np.exp(np.clip(pat, -maxPattern, maxPattern))
    w = np.clip((r0 + 2.0 - R) / 2.0, 0.0, 1.0)
    out = w * k + (1.0 - w) * smooth
    out = np.clip(out, 0.0, None)
    return out / out.sum()


def regularizePsf(psf, point, P, verbose=True, label=""):
    """Return the PSF with its kernel passed through `smoothPsfKernel`.

    Parameters
    ----------
    psf : `lsst.afw.detection.Psf`
        PSF.
    point : `lsst.geom.Point2D`
        Position at which the kernel is taken.
    P : `dict`
        Pipeline options (``psfRegularize``, ``psf_reg_*``); no-op if regularisation is off.
    verbose : `bool`, optional
        Print how much flux moved.
    label : `str`, optional
        Suffix for the printed line.

    Returns
    -------
    psf : `lsst.afw.detection.Psf`
        The regularised (constant) PSF, or the input PSF.
    """
    if not P.get("psfRegularize"):
        return psf
    k = psf.computeKernelImage(point).array.astype(float)
    fwhm = L._fwhm(psf, point)
    new = smoothPsfKernel(k, fwhm, P["psfRegCoreFwhm"], P["psfRegSigma"])
    if verbose:
        H = k.shape[0] // 2
        u = np.arange(-H, H + 1)
        out = np.hypot(*np.meshgrid(u, u)) > P["psfRegCoreFwhm"] * fwhm
        ks = k / k.sum()
        print(f"  PSF regularised{label}: {100 * np.abs(new - ks)[out].sum():.2f}% of the flux "
              f"moved outside {P['psfRegCoreFwhm'] * fwhm:.1f}px (holes / pixel noise)")
    return L.kernelToLsstPsf(new)


def _radialProfile(img, ok, x, y, X0, Y0, edges):
    """Return the median of an image in annuli around (x, y); NaN where fewer than 5 good pixels."""
    R = edges[-1]
    ix0, iy0 = int(round(x)) - X0, int(round(y)) - Y0
    xa, xb = max(ix0 - int(R) - 1, 0), min(ix0 + int(R) + 2, img.shape[1])
    ya, yb = max(iy0 - int(R) - 1, 0), min(iy0 + int(R) + 2, img.shape[0])
    if xb <= xa or yb <= ya:
        return np.full(len(edges) - 1, np.nan)
    yy, xx = np.mgrid[Y0 + ya:Y0 + yb, X0 + xa:X0 + xb]
    r = np.hypot(xx - x, yy - y)
    v, m = img[ya:yb, xa:xb], ok[ya:yb, xa:xb]
    out = np.full(len(edges) - 1, np.nan)
    idx = np.digitize(r, edges) - 1
    for b in range(len(edges) - 1):
        sel = m & (idx == b)
        if sel.sum() >= 5:
            out[b] = np.median(v[sel])
    return out


def _azimuthalMean(k):
    """Return the image of a kernel's azimuthal mean (1-px annuli about the centre)."""
    h = k.shape[0] // 2
    u = np.arange(-h, h + 1)
    rb = np.round(np.hypot(*np.meshgrid(u, u))).astype(int)
    prof = np.bincount(rb.ravel(), k.ravel()) / np.maximum(np.bincount(rb.ravel()), 1)
    return prof[rb]


def _angularPattern(k, support):
    """Return a kernel's angular modulation, kernel / ring average (1 beyond ``support`` px)."""
    h = k.shape[0] // 2
    u = np.arange(-h, h + 1)
    R = np.hypot(*np.meshgrid(u, u))
    az = _azimuthalMean(k)
    pat = np.where(az > 1e-12 * max(k.max(), 1e-30), k / np.where(az > 0, az, 1.0), 1.0)
    pat = np.where(R <= support - 1, pat, 1.0)
    return np.clip(pat, 0.0, 50.0)


def extendPsfWingsKeep(psf, point, size=81, blend=(12.0, 16.0), keepAngular=False, verbose=True):
    """Extend a PSF with a Moffat tail, optionally keeping its angular structure.

    Like `fitLib.extendPsfWings`, but with ``keepAngular`` only the kernel's azimuthal mean is
    replaced by the Moffat beyond the blend radius, so spikes and other non-circular structure
    are kept.

    Parameters
    ----------
    psf : `lsst.afw.detection.Psf`
        PSF.
    point : `lsst.geom.Point2D`
        Position at which the kernel is taken.
    size : `int`, optional
        Size of the extended kernel [px].
    blend : `tuple` [`float`, `float`], optional
        Radial range of the cross-fade to the Moffat [px].
    keepAngular : `bool`, optional
        Keep the kernel's angular pattern in the tail.
    verbose : `bool`, optional
        Print the fitted tail.

    Returns
    -------
    psf : `lsst.afw.detection.Psf`
        The extended constant PSF (the input PSF if the fit fails).
    """
    kernel = psf.computeKernelImage(point).array.astype(float).copy()
    kernel /= kernel.sum()
    try:
        _, info = L.extendKernelWithMoffat(kernel, newSize=size)
    except Exception as e:
        print(f"  PSF wing extension failed ({type(e).__name__}: {e}) -- keeping current PSF")
        return psf
    if "floor" in info:          # a degenerate first fit: the kernel had a floor (pedestal)
        kernel -= info["floor"]
        kernel /= kernel.sum()
        if verbose:
            print(f"  PSF wing fit degenerate ({info['firstFit']}): removed the kernel's floor "
                  f"({info['floor']:.2e} of the flux per px) and refitted")
    A, a, b = info["A"], info["a"], info["beta"]
    H, h = size // 2, kernel.shape[0] // 2
    emb = np.zeros((2 * H + 1, 2 * H + 1))
    hh = min(h, H)
    emb[H - hh:H + hh + 1, H - hh:H + hh + 1] = kernel[h - hh:h + hh + 1, h - hh:h + hh + 1]
    v = np.arange(-H, H + 1)
    R = np.hypot(*np.meshgrid(v, v))
    b1 = min(blend[1], hh - 1.0)
    b0 = min(blend[0], b1 - 2.0)
    w = np.clip((b1 - R) / (b1 - b0), 0.0, 1.0)
    pat = _angularPattern(emb, hh) if keepAngular else 1.0
    new = w * emb + (1.0 - w) * A * (1.0 + (R / a) ** 2) ** (-b) * pat
    new /= new.sum()
    if verbose:
        print(f"  PSF wings extended{' (angular pattern kept)' if keepAngular else ''}: "
              f"{kernel.shape[0]}px -> {size}px; "
              f"Moffat a={a:.2f}px, beta={b:.2f}")
    return L.kernelToLsstPsf(new)


def wingProfilePsf(exposure, res, psf, P, verbose=True):
    """Return a PSF whose outer wings are measured from the stars.

    Neighbour-subtracted radial profiles of unsaturated bright stars (peak S/N >=
    ``wingMinSnr``), divided by their flux, give the normalised profile where they have signal;
    saturated stars are scaled to it where both are measured and extend it outwards.  A Moffat
    fitted to the combined profile replaces the kernel beyond ``wingBlendFwhm``.  Degenerate fits
    are rejected.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The fitted exposure.
    res : `dict`
        Result of `runInnerAdaptive`.
    psf : `lsst.afw.detection.Psf`
        Current PSF.
    P : `dict`
        Pipeline options (``wing_*``, ``psfWingSize``).
    verbose : `bool`, optional
        Print the fitted profile.

    Returns
    -------
    psf : `lsst.afw.detection.Psf` or `None`
        The new PSF, or None if there are too few stars or the fit is degenerate.
    """
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)      # all-NaN annuli are expected
        return _wingProfilePsf(exposure, res, psf, P, verbose)


def _wingProfilePsf(exposure, res, psf, P, verbose=True):
    """Implement `wingProfilePsf` (warnings about empty annuli are silenced by the caller)."""
    from scipy.optimize import curve_fit
    bb = exposure.getBBox()
    c = bb.getCenter()
    X0, Y0 = bb.getMinX(), bb.getMinY()
    kernel = psf.computeKernelImage(c).array.astype(float).copy()
    size = int(P["psfWingSize"] or kernel.shape[0]) | 1
    if kernel.shape[0] < size:                         # embed a smaller kernel
        big = np.zeros((size, size))
        o = (size - kernel.shape[0]) // 2
        big[o:o + kernel.shape[0], o:o + kernel.shape[0]] = kernel
        kernel = big
    H = kernel.shape[0] // 2
    fwhm = L._fwhm(psf, c)
    fit = res["snaps"][-1]["fit"]
    S = res["S"]
    amps, model, good = fit["amps"], fit["modelFull"], fit["good"]
    data = exposure.image.array
    psfPeak = kernel.max()
    noise = float(np.sqrt(np.nanmedian(exposure.variance.array)))
    coreLab = satCoreLabels(exposure, fwhm, P["satZoneMinPx"])
    core = _labelAt(S["xy"], coreLab, X0, Y0)
    snr = amps * psfPeak / noise
    edges = np.arange(0.0, H + 0.01, 1.0)
    rc = 0.5 * (edges[1:] + edges[:-1])
    U, Sat = [], []
    for j in np.flatnonzero(((snr >= P["wingMinSnr"]) | (core > 0)) & (S["ext"] == 0)):
        cj = fit["comps"][j]
        if cj is None or amps[j] <= 0:
            continue
        own = np.zeros_like(data)
        own[cj["ys"], cj["xs"]] = amps[j] * cj["stamp"]
        prof = _radialProfile(data - model + own, good, S["xy"][j, 0], S["xy"][j, 1], X0, Y0, edges)
        if core[j] > 0:
            Sat.append(prof)
        else:
            U.append(prof / amps[j])
    if len(U) < 2:
        if verbose:
            print(f"  wings from stars: only {len(U)} bright unsaturated star(s) -- skipped")
        return None
    U = np.array(U)
    u = np.nanmedian(U, axis=0)
    nu = np.sum(np.isfinite(U), axis=0)
    eu = 1.4826 * np.nanmedian(np.abs(U - u), axis=0) / np.sqrt(np.maximum(nu, 1))
    reliable = np.isfinite(u) & (u > 3 * eu) & (nu >= 2)
    comb = np.where(reliable, u, np.nan)
    nSatUsed = 0
    if Sat:
        profS = []
        for sp in Sat:
            m = reliable & np.isfinite(sp) & (rc >= 1.5 * fwhm)
            if m.sum() < 3:
                continue
            scale = np.sum(sp[m] * u[m]) / np.sum(u[m] ** 2)
            if scale > 0:
                profS.append(sp / scale)
        if profS:
            nSatUsed = len(profS)
            ps = np.nanmedian(np.array(profS), axis=0)
            beyond = ~reliable & np.isfinite(ps) & (ps > 0) & (rc > 1.5 * fwhm)
            comb = np.where(beyond, ps, comb)
    m = np.isfinite(comb) & (comb > 0) & (rc >= 1.5 * fwhm)
    if m.sum() < 4:
        if verbose:
            print("  wings from stars: profile not measurable -- skipped")
        return None
    moffat = lambda r, A, a, b: A * (1.0 + (r / a) ** 2) ** (-b)
    try:
        (A, a, b), _ = curve_fit(moffat, rc[m], comb[m], p0=[comb[m][0] * 2, fwhm, 2.5],
                                 sigma=comb[m], bounds=([0, 0.3, 1.05], [np.inf, 80.0, 12.0]),
                                 maxfev=10000)
    except Exception as e:
        if verbose:
            print(f"  wings from stars: Moffat fit failed ({e}) -- skipped")
        return None
    if a < 0.5 * fwhm or a > 79.0 or b < 1.5 or b > 11.9:
        if verbose:
            print(f"  wings from stars: Moffat fit degenerate (a={a:.2f}px, beta={b:.2f}; at a limit "
                  f"or unphysical) -- wings NOT changed")
        return None
    v = np.arange(-H, H + 1)
    Rg = np.hypot(*np.meshgrid(v, v))
    r0, r1 = P["wingBlendFwhm"][0] * fwhm, P["wingBlendFwhm"][1] * fwhm
    w = np.clip((r1 - Rg) / (r1 - r0), 0.0, 1.0)
    # the Moffat replaces only the RADIAL profile; the kernel's angular pattern (spikes, lobes)
    # relative to its ring average is kept
    pat = _angularPattern(kernel, H) if P["wingKeepAngular"] else 1.0
    new = w * kernel + (1.0 - w) * moffat(Rg, A, a, b) * pat
    new /= new.sum()
    tail = float(new[Rg > r1].sum())
    if verbose:
        print(f"  wings from stars: {len(U)} bright + {nSatUsed} saturated star(s); profile "
              f"measured to {rc[m].max():.0f}px; Moffat a={a:.2f}px beta={b:.2f}; "
              f"{100 * tail:.2f}% of flux beyond {r1:.0f}px (was "
              f"{100 * float(kernel[Rg > r1].sum() / kernel.sum()):.2f}%)")
    return L.kernelToLsstPsf(new)


_SPATIAL = {}      # id(psf) -> (psf, Kx, Ky): gradient terms of a spatially varying PSF


def spatialKernelPsf(K0, Kx, Ky, xc, yc, scale):
    """Build a linearly varying LSST PSF.

    ``K(x, y) = K0 + (x - xc)/scale * Kx + (y - yc)/scale * Ky``, as a LinearCombinationKernel
    with linear spatial functions (the same machinery as the PCA PSF).

    Parameters
    ----------
    K0 : `numpy.ndarray`
        Kernel at (xc, yc).
    Kx, Ky : `numpy.ndarray`
        Kernel change per ``scale`` px in x and y.
    xc, yc : `float`
        Reference position.
    scale : `float`
        Length scale [px].

    Returns
    -------
    psf : `lsst.meas.algorithms.KernelPsf`
        The spatially varying PSF.
    """
    import lsst.afw.math as afwMath
    import lsst.afw.image as afwImage
    kernels = [afwMath.FixedKernel(afwImage.makeImageFromArray(np.ascontiguousarray(k, dtype=np.float64)))
               for k in (K0, Kx, Ky)]
    funcs = []
    for prm in ([1.0, 0.0, 0.0], [-xc / scale, 1.0 / scale, 0.0], [-yc / scale, 0.0, 1.0 / scale]):
        f = afwMath.PolynomialFunction2D(1)
        f.setParameters(prm)
        funcs.append(f)
    try:
        lck = afwMath.LinearCombinationKernel(kernels, funcs)
    except TypeError:
        kl, fl = afwMath.KernelList(), []
        for k in kernels:
            kl.append(k)
        lck = afwMath.LinearCombinationKernel(kl, funcs)
    psf = L.KernelPsf(lck, L.geom.Point2D(xc, yc))
    _SPATIAL[id(psf)] = (psf, Kx, Ky)
    return psf


def _psfGradient(data, model, var, good, xy0, pos, amps, kernel, xc, yc, scale,
                 maxRadius=20, softSigma=1.0):
    """Fit the stars' normalised residual stamps per pixel as a + bx*dx + by*dy; return (bx, by, n)."""
    from scipy.ndimage import map_coordinates
    h = kernel.shape[0] // 2
    u = np.arange(-h, h + 1)
    V, U = np.meshgrid(u, u, indexing="ij")
    ny, nx = data.shape
    resid = data - model
    gf = good.astype(float)
    R, W, D = [], [], []
    for (x, y), a in zip(pos, amps):
        if a <= 0:
            continue
        yy, xx = (y - xy0[1]) + V, (x - xy0[0]) + U
        co = [yy.ravel(), xx.ravel()]
        inside = (yy >= 0) & (yy <= ny - 1) & (xx >= 0) & (xx <= nx - 1)
        r = map_coordinates(resid, co, order=3, mode="nearest").reshape(V.shape) / a
        gm = map_coordinates(gf, co, order=1, mode="nearest").reshape(V.shape) > 0.99
        v = map_coordinates(var, co, order=1, mode="nearest").reshape(V.shape)
        R.append(r)
        W.append(np.where(inside & gm & (v > 0), a * a / np.maximum(v, 1e-30), 0.0))
        D.append([1.0, (x - xc) / scale, (y - yc) / scale])
    R, W, D = np.array(R), np.array(W), np.array(D)
    if len(R) < 3:
        return None, None, len(R)
    M = np.einsum("jp,ja,jb->pab", W.reshape(len(R), -1), D, D)      # (npix, 3, 3)
    rhs = np.einsum("jp,jp,ja->pa", W.reshape(len(R), -1), R.reshape(len(R), -1), D)
    M += np.eye(3)[None] * 1e-12 * np.maximum(np.trace(M, axis1=1, axis2=2), 1e-30)[:, None, None]
    sol = np.linalg.solve(M, rhs[..., None])[..., 0]
    err = np.sqrt(np.clip(np.linalg.inv(M)[:, [1, 2], [1, 2]], 0, None))
    out = []
    rr = np.hypot(U, V)
    he = min(h, maxRadius)
    win = np.clip((he - rr) / max(0.4 * he, 1e-9), 0, 1)
    win = 0.5 - 0.5 * np.cos(np.pi * win)
    gy, gx = np.gradient(kernel)
    A = np.column_stack([gx.ravel(), gy.ravel()])
    for k in (1, 2):
        b = sol[:, k]
        e = err[:, k - 1]
        b = np.sign(b) * np.maximum(np.abs(b) - softSigma * e, 0.0)
        b = (b.reshape(kernel.shape)) * win
        coef, *_ = np.linalg.lstsq(A, b.ravel(), rcond=None)
        b = b - (A @ coef).reshape(b.shape)
        b -= (b.sum() / max(win.sum(), 1e-30)) * win          # zero total flux, no pedestal
        out.append(b)
    return out[0], out[1], len(R)


def fitBrightnessTerm(exposure, psf, res, badBitmask, P, fitkw, verbose=True):
    """Measure or update the brightness-dependent PSF term (brighter-fatter).

    From isolated, unsaturated stars with peak S/N >= ``bfMinSnr``: per 1-px ring, a weighted
    fit ``residual/flux = A(r) + B(r) * (log10 flux - L0)`` gives the slope B(r), smoothed,
    tapered and made flux-neutral.  Built from half of the stars and judged on the other half;
    kept only if the held-out chi2 improves.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The fitted exposure.
    psf : `lsst.afw.detection.Psf`
        Current PSF.
    res : `dict`
        Result of `runInnerAdaptive`.
    badBitmask : `int`
        Mask bits of pixels to ignore.
    P : `dict`
        Pipeline options (``bf_*``).
    fitkw : `dict`
        Keyword arguments of the joint fit.
    verbose : `bool`, optional
        Print the result.

    Returns
    -------
    moved : `float`
        Fraction of the flux moved per dex of brightness (0 if nothing changed).
    """
    from scipy.ndimage import gaussian_filter1d
    bb = exposure.getBBox()
    c = bb.getCenter()
    X0, Y0 = bb.getMinX(), bb.getMinY()
    kernel = psf.computeKernelImage(c).array.astype(float)
    fwhm = L._fwhm(psf, c)
    noise = float(np.sqrt(np.nanmedian(exposure.variance.array)))
    S = res["S"]
    fit = _fit(exposure, psf, S, badBitmask, res["snaps"][-1]["fit"]["modelFull"], fitkw)
    Pq = dict(P, psfStackMinSnr=P["bfMinSnr"], psfStackN=400)
    idx = selectPsfStars(exposure, dict(res, snaps=[dict(fit=fit)]), fwhm, kernel.max(),
                         noise, Pq, verbose=False)
    amps = fit["amps"]
    if len(idx) < 8 or np.ptp(np.log10(amps[idx])) < 0.5:
        if verbose:
            print(f"  brightness term: {len(idx)} isolated star(s) with S/N >= {P['bfMinSnr']:g} "
                  f"(need >= 8 spanning >= 0.5 dex) -- skipped")
        return 0.0
    idx = idx[np.argsort(amps[idx])]
    lf = np.log10(amps[idx])
    if _BF["L0"] is None:          # the PSF core is tuned on the S/N >= psfCoreMinSnr stars
        snr = amps[idx] * kernel.max() / noise
        coreSet = lf[snr >= P["psfCoreMinSnr"]]
        _BF["L0"] = float(np.median(coreSet if len(coreSet) >= 3 else lf))
    rmax = P["bfRadiusFwhm"] * fwhm
    nr = int(np.ceil(rmax))
    rc = np.arange(nr, dtype=float)                 # ring i = pixels with round(r) == i
    H = kernel.shape[0] // 2
    u = np.arange(-H, H + 1)
    rbk = np.floor(np.hypot(*np.meshgrid(u, u)) + 0.5).astype(int)
    area = np.array([np.sum(rbk == i) for i in range(nr)], float)
    Kring = np.array([kernel[rbk == i].mean() for i in range(nr)]) / kernel.sum()
    data = exposure.image.array
    resid = data - fit["modelFull"]
    var = fit["variance"]
    Yv = np.full((len(idx), nr), np.nan)
    Ys = np.full((len(idx), nr), np.inf)
    for n_, j in enumerate(idx):
        x, y = S["xy"][j]
        xa, xb = max(int(x - rmax) - 1 - X0, 0), min(int(x + rmax) + 2 - X0, data.shape[1])
        ya, yb = max(int(y - rmax) - 1 - Y0, 0), min(int(y + rmax) + 2 - Y0, data.shape[0])
        yy, xx = np.mgrid[ya + Y0:yb + Y0, xa + X0:xb + X0]
        rb = np.floor(np.hypot(xx - x, yy - y) + 0.5).astype(int)
        g = fit["good"][ya:yb, xa:xb]
        rr, vv = resid[ya:yb, xa:xb], var[ya:yb, xa:xb]
        for i in range(nr):
            m = g & (rb == i)
            if m.any():
                Yv[n_, i] = rr[m].mean() / amps[j]
                Ys[n_, i] = np.sqrt(vv[m].sum()) / m.sum() / amps[j]
    t = np.clip((rmax - rc) / (0.4 * rmax), 0.0, 1.0)
    taper = 0.5 * (1 - np.cos(np.pi * t))

    def slope(sel):
        B = np.zeros(nr)
        X = np.column_stack([np.ones(len(sel)), lf[sel] - _BF["L0"]])
        for i in range(nr):
            yv, ys = Yv[sel, i], Ys[sel, i]
            ok = np.isfinite(yv) & np.isfinite(ys)
            if ok.sum() < 4:
                continue
            w = 1.0 / (ys[ok] ** 2 + (0.02 * Kring[i]) ** 2)
            XtW = X[ok].T * w
            try:
                B[i] = np.linalg.solve(XtW @ X[ok], XtW @ yv[ok])[1]
            except np.linalg.LinAlgError:
                pass
        B = gaussian_filter1d(B, 0.7, mode="nearest") * taper
        Kt = Kring * taper
        B -= Kt * np.sum(B * area) / max(np.sum(Kt * area), 1e-30)       # flux-neutral
        return B

    oldR, oldP = _BF["r"], _BF["prof"]
    base = np.interp(rc, oldR, oldP, right=0.0) if oldP is not None else np.zeros(nr)

    def use(r, prof):
        _BF.update(r=r, prof=prof)
        _setBfFluxes(S["xy"], amps)
        _STAMP_CACHE.clear()

    iA, iB = np.arange(0, len(idx), 2), np.arange(1, len(idx), 2)
    mA = _starMask(data.shape, X0, Y0, S["xy"][idx[iA]], rmax)
    mB = _starMask(data.shape, X0, Y0, S["xy"][idx[iB]], rmax)
    gain, before, after = -1.0, np.nan, np.nan
    try:
        use(rc, base + slope(iA))
        fA = _fit(exposure, psf, S, badBitmask, fit["modelFull"], fitkw)
        use(rc, base + slope(iB))
        fB = _fit(exposure, psf, S, badBitmask, fit["modelFull"], fitkw)
        before = _chi2On(exposure, fit, mB) + _chi2On(exposure, fit, mA)
        after = _chi2On(exposure, fA, mB) + _chi2On(exposure, fB, mA)
        gain = (before - after) / max(before, 1e-12)
    except ValueError as e:
        print(f"  brightness term: {e}")
    if gain < P["psfCvMinGain"]:
        if oldP is None:
            _BF.update(r=None, prof=None)
            _STAMP_CACHE.clear()
        else:
            use(oldR, oldP)
        if verbose:
            print(f"  brightness term: {len(idx)} stars over {np.ptp(lf):.1f} dex, held-out chi2 "
                  f"{100 * gain:+.1f}% -> not changed")
        return 0.0
    dB = slope(np.arange(len(idx)))
    use(rc, base + dB)
    moved = float(0.5 * np.sum(np.abs(dB) * area))
    if verbose:
        core = 100 * _BF["prof"][0] / Kring[0]
        print(f"  brightness term: {len(idx)} stars over {np.ptp(lf):.1f} dex (L0 = 10^{_BF['L0']:.2f}), "
              f"held-out chi2/px {before / 2:.2f} -> {after / 2:.2f} ({100 * gain:+.1f}%) -> KEPT; "
              f"PSF peak changes {core:+.1f}% per dex of flux")
    return moved


BG_STATS_MASK = ("BAD", "SAT", "EDGE", "NO_DATA", "DETECTED", "CR", "INTRP")


def refitBackgroundLowfit(exposure, mode="plane", statsMask=BG_STATS_MASK, clip=3.0, nIter=5,
                          verbose=True):
    """Fit a constant or tilted-plane background to the unmasked pixels and subtract it in place.

    The robust alternative to `fitLib.refitBackground` for small cutouts of an image that is
    already background-subtracted: a spline / Chebyshev surface on 32 px bins is barely
    constrained where most pixels are masked and can swing by hundreds of counts in a corner.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        Exposure to background-subtract in place (sources flagged DETECTED).
    mode : `str`, optional
        'plane' (a + b x + c y), 'constant' or 'none'.
    statsMask : `tuple` [`str`], optional
        Mask planes whose pixels are ignored.
    clip : `float`, optional
        Sigma clipping threshold.
    nIter : `int`, optional
        Clipping iterations.
    verbose : `bool`, optional
        Print the fitted background.

    Returns
    -------
    exposure : `lsst.afw.image.Exposure`
        The background-subtracted exposure (same object).
    background : `lsst.afw.image.ImageF`
        The subtracted background image.

    Raises
    ------
    ValueError
        Raised if ``mode`` is not 'plane', 'constant' or 'none'.
    """
    if mode not in ("plane", "constant", "none"):
        raise ValueError(f"bgMode must be 'plane', 'constant', 'spline' or 'none', not {mode!r}")
    img = exposure.image.array
    ny, nx = img.shape
    bits = 0
    for name in statsMask:
        try:
            bits |= exposure.mask.getPlaneBitMask(name)
        except Exception:
            pass
    ok = ((exposure.mask.array & bits) == 0) & np.isfinite(img)
    yy, xx = np.mgrid[:ny, :nx]
    xs, ys = (xx - nx / 2) / max(nx, 1), (yy - ny / 2) / max(ny, 1)
    coef = np.zeros(3)
    if mode != "none" and ok.sum() >= 10:
        use = ok.copy()
        for _ in range(nIter):
            z = img[use]
            if mode == "plane":
                A = np.column_stack([np.ones(z.size), xs[use], ys[use]])
                coef = np.linalg.lstsq(A, z, rcond=None)[0]
            else:
                coef = np.array([np.median(z), 0.0, 0.0])
            r = img - (coef[0] + coef[1] * xs + coef[2] * ys)
            s = 1.4826 * np.median(np.abs(r[use] - np.median(r[use])))
            new = ok & (np.abs(r) < clip * max(s, 1e-12))
            if new.sum() < 10 or np.array_equal(new, use):
                break
            use = new
    bg = (coef[0] + coef[1] * xs + coef[2] * ys).astype(np.float32)
    img -= bg
    if verbose:
        print(f"  background refit ({mode}): level {coef[0]:.4g}, slope x {coef[1]:.3g}, "
              f"y {coef[2]:.3g} per cutout width, from {int(ok.sum())} px "
              f"({100 * ok.mean():.0f}% unmasked)")
    try:
        bgImg = L.afwImage.ImageF(bg)
        bgImg.setXY0(exposure.getBBox().getMin())
        if not isinstance(getattr(bgImg, "array", None), np.ndarray):
            raise TypeError("no afw image")
    except Exception:                                   # without the stack (tests)
        bgImg = types.SimpleNamespace(array=bg)
    return exposure, bgImg


def _kernelChange(psfOld, psfNew, point):
    """Return the relative L2 change between two PSFs' kernels at a point."""
    a = psfOld.computeKernelImage(point).array
    b = psfNew.computeKernelImage(point).array
    h = min(a.shape[0], b.shape[0]) // 2
    ca_, cb_ = a.shape[0] // 2, b.shape[0] // 2
    a = a[ca_ - h:ca_ + h + 1, ca_ - h:ca_ + h + 1]
    b = b[cb_ - h:cb_ + h + 1, cb_ - h:cb_ + h + 1]
    return float(np.linalg.norm(b - a) / max(np.linalg.norm(a), 1e-30))


def printTiming(timer=None):
    """Print the time spent per pipeline step.

    Parameters
    ----------
    timer : `lsst.meas.crowd.fitLib.StepTimer`, optional
        Timer (default: fitLib's ``TIMER``).
    """
    timer = timer or L.TIMER
    tot, cnt = defaultdict(float), defaultdict(int)
    for r in timer.records:
        if r["kind"] == "compute":
            tot[r["label"]] += r["seconds"]
            cnt[r["label"]] += 1
    wall = time.perf_counter() - timer.tStart
    print(f"\n{'step':40s} {'calls':>6s} {'total [s]':>10s}")
    for k, v in sorted(tot.items(), key=lambda kv: -kv[1])[:30]:
        print(f"{k:40s} {cnt[k]:6d} {v:10.2f}")
    top = sum(v for k, v in tot.items() if not k.startswith("[nested]"))
    print(f"{'(not in any step above)':40s} {'':6s} {max(wall - top, 0.0):10.2f}")
    print("[nested] steps run inside the others and are not added to the total")
    print(f"wall clock: {wall:.1f}s")


def runAdaptivePipeline(exposureCrop, psf, badBitmask, gaiaXy=None, gaiaRows=None,
                        starCat=None, bgImage=None, viz=False, gaiaGmag=None, **cfg):
    """Run the adaptive pipeline on a whole cutout, starting from Gaia positions.

    The replacement for `fitLib.runCutoutPipeline`: outer passes of `runInnerAdaptive`, with
    background refit and PSF refinement in between, until the source list and the PSF stop
    changing.

    Parameters
    ----------
    exposureCrop : `lsst.afw.image.Exposure`
        Cutout before background subtraction.
    psf : `lsst.afw.detection.Psf`
        Initial PSF.
    badBitmask : `int`
        Mask bits of pixels to ignore.
    gaiaXy : `numpy.ndarray`, optional
        Gaia starting positions (detector px), shape (N, 2); None or empty = no Gaia.
    gaiaRows : `numpy.ndarray`, optional
        Gaia catalogue row of each starting position.
    starCat : `lsst.afw.table.SourceCatalog`, optional
        Detector-level PSF stars.
    bgImage : `lsst.afw.image.Image`, optional
        Detector-level background, subtracted in the first pass.
    viz : `bool`, optional
        Draw the per-pass overview.
    gaiaGmag : `numpy.ndarray`, optional
        Gaia G magnitude of each starting position.
    **cfg
        Configuration: `fitLib.runCutoutPipeline` keys and ``PIPELINE_DEFAULTS`` keys.

    Returns
    -------
    outerHistory : `list` [`dict`]
        One dict per outer pass (as `fitLib.runCutoutPipeline`'s, plus ``psfChange``,
        ``modelErr``, ``bf`` and ``result['adaptive']``).
    """
    P = _params(cfg)
    _FAST["on"] = bool(P["fastStamps"])
    _FAST["cache"].clear()
    setJointSolver(P["jointSolver"], tol=P["jointSolverTol"])
    _bfReset()
    print(f"meas_crowd {__version__}: brightness term {'ON' if P['bfTerm'] else 'off'}, "
          f"PSF core median {'ON' if P['psfCoreMedian'] else 'off'}, "
          f"PSF regularise {'ON' if P['psfRegularize'] else 'off'}, "
          f"joint solver {P['jointSolver']}")
    enableSpeedups()
    L.TIMER.reset()
    cutout = exposureCrop.clone()
    cutout.setPsf(psf)
    cb = cutout.getBBox()
    c = cb.getCenter()
    interp = P["satPixels"] == "interpolated"
    if interp:
        badBitmask = interpolatedSatBitmask(cutout.mask, badBitmask, "interpolated")
        nSat = int(((cutout.mask.array & cutout.mask.getPlaneBitMask("SAT")) != 0).sum())
        lvl, how = saturationLevel(cutout, P)
        print(f"saturated pixels: interpolated values used like data (satPixels='interpolated', as the "
              f"LSST pipeline); {nSat} SAT px; no grown mask, trail wings or near-saturated cut"
              + ("" if "interpolated" in how or lvl is None else
                 " -- WARNING: the SAT pixels do not look interpolated (raw saturated values?)"))
    if P["trailWingPx"] and not interp:
        tb = 0
        for nm in ("SAT", "INTRP"):
            try:
                tb |= cutout.mask.getPlaneBitMask(nm)
            except Exception:
                pass
        if tb:
            wing, tinfo = trailWingMask(cutout.image.array, cutout.mask.array, tb,
                                        maxGrow=int(P["trailWingPx"]))
            if wing.any():
                cutout.mask.addMaskPlane("TRAIL_WING")
                bit = cutout.mask.getPlaneBitMask("TRAIL_WING")
                cutout.mask.array[wing] |= bit
                badBitmask = badBitmask | bit
                print(f"bleed trails: {len(tinfo)} widened / extended where the data beside and "
                      f"beyond them is still elevated ({int(wing.sum())} px masked): "
                      + ", ".join(f"x {a}-{b} y {c}-{d} sides +{g0}/+{g1} px, ends +{e0}/+{e1} px"
                                  for a, b, c, d, g0, g1, e0, e1 in tinfo[:6]))
    if P["satGrowPx"] and not interp:
        from scipy.ndimage import binary_dilation
        sat = (cutout.mask.array & cutout.mask.getPlaneBitMask("SAT")) != 0
        if sat.any():
            grown = binary_dilation(sat, iterations=int(P["satGrowPx"])) & ~sat
            cutout.mask.addMaskPlane("SAT_GROWN")
            bit = cutout.mask.getPlaneBitMask("SAT_GROWN")
            cutout.mask.array[grown] |= bit
            badBitmask = badBitmask | bit
            print(f"excluding {int(grown.sum())} px within {P['satGrowPx']}px of saturated pixels")
    if P["nearSatFrac"] and not interp:
        lvl, how = saturationLevel(cutout, P)
        if lvl is None:
            print(f"near-saturated cores: {how}")
        else:
            from scipy.ndimage import binary_dilation, label
            dat = cutout.image.array
            sat = (cutout.mask.array & cutout.mask.getPlaneBitMask("SAT")) != 0
            ns = np.isfinite(dat) & (dat > P["nearSatFrac"] * lvl) & ~sat
            if ns.any():
                if P["nearSatGrowPx"]:
                    ns = binary_dilation(ns, iterations=int(P["nearSatGrowPx"]))
                ns &= (cutout.mask.array & badBitmask) == 0
                cutout.mask.addMaskPlane("NEARSAT")
                bit = cutout.mask.getPlaneBitMask("NEARSAT")
                cutout.mask.array[ns] |= bit
                badBitmask = badBitmask | bit
                nObj = label(ns)[1]
            else:
                nObj = 0
            print(f"near-saturated cores: saturation level {lvl:.4g} ({how}); excluding "
                  f"{int(ns.sum())} px above {P['nearSatFrac']:g} x that level in {nObj} "
                  f"star core(s) -- fitted from their wings")
    P["_satZones"], P["_satZoneMask"] = satZones(cutout, L._fwhm(psf, c), P)
    P["_haloRejects"] = np.zeros((0, 2))
    if P["psfWingSize"]:
        psf = extendPsfWingsKeep(psf, c, P["psfWingSize"], blend=P["psfExtBlend"],
                                 keepAngular=P["wingKeepAngular"])
    psf = regularizePsf(psf, c, P, label=" (initial)")
    raw = cutout.clone()
    expW = cutout.clone()
    if P["subtractInitialBg"] and bgImage is not None:
        try:
            expW.image.array[:] -= bgImage[cb].array
            print("pass 1 uses the detector-level background (subtracted)")
        except Exception as e:
            print(f"(could not subtract initial background: {e})")
    expW.setPsf(psf)

    S = _state(gaiaXy if gaiaXy is not None else None, fromGaia=True, gaia=gaiaRows,
               gmag=gaiaGmag)
    if len(S["xy"]) and P["fitGaiaOffset"]:
        noise = float(np.sqrt(np.nanmedian(expW.variance.array)))
        dx, dy, n = estimateGaiaOffset(expW, S, L._fwhm(psf, c), badBitmask, noise)
        if n:
            S["xy"] += (dx, dy)
            S["ref"] += (dx, dy)
    print(f"{len(S['xy'])} Gaia starting position(s) for cutout {cb}")

    psfW, bgW, psfChange = psf, None, np.nan
    bgSub = None                                    # background subtracted from the pass's image
    if P["subtractInitialBg"] and bgImage is not None:
        try:
            bgSub = np.asarray(bgImage[cb].array, float)
        except Exception:
            bgSub = None
    hist = []
    for k in range(P["maxOuter"]):
        clearStampCache()
        shapeNow = P["useShapeCut"] and (k > 0 or P["shapeInFirstPass"])
        thr0 = (P["gaiaThresholdStart"] if len(S["xy"]) else P["thresholdStart"]) if k == 0 \
            else P["thresholdMin"]
        print(f"\n{'=' * 70}\n===== Outer pass {k + 1} (cap {P['maxOuter']}), PSF FWHM "
              f"{L._fwhm(psfW, c):.3f}px, shape cut {'ON' if shapeNow else 'off'} =====")
        t0 = time.perf_counter()
        with L.TIMER.step("INNER LOOP (total)", outer=k, kind="wall"):
            P["_bgSub"] = bgSub                     # for the sky mesh's neighbour border
            light = bool(P["lightFirstPass"] and P["refitPsf"] and k + 1 < P["maxOuter"])
            Pk = dict(P, brightCorr=False, skyRounds=1) if light else P
            if light:
                print("  light pass (a PSF refit follows): no bright-star corrections, one sky "
                      "round per update")
            res = runInnerAdaptive(expW, psfW, badBitmask, S, Pk, outerIdx=k,
                                   thresholdStart=thr0, shapeNow=shapeNow)
            if light and "_haloRejects" in Pk:
                P["_haloRejects"] = Pk["_haloRejects"]
        S = res["S"]
        if light and P["lightDropNearBrightFwhm"] and len(S["xy"]):
            # the light pass fitted bright stars without their correction terms, so their leftover
            # light was found as faint sources around them: drop those before the next pass,
            # which has the corrections and finds the real neighbours again
            kpk = psfW.computeKernelImage(c).array
            peak = float(kpk.max() / kpk.sum())
            nse = float(np.sqrt(np.nanmedian(expW.variance.array)))
            amps = np.asarray(res["amps"], float)
            snrS = amps * peak / nse
            fake = _nearBrightFakes(S, amps, snrS, snrS > P["brightCorrSigma"],
                                    P["lightDropNearBrightFwhm"] * L._fwhm(psfW, c),
                                    P["lightDropMaxRatio"])
            res["lightFakes"] = np.flatnonzero(fake)      # their light goes back for the PSF fit
            if fake.any():
                S = _take(S, ~fake)
                print(f"  light pass: {int(fake.sum())} faint non-Gaia source(s) within "
                      f"{P['lightDropNearBrightFwhm']:g} FWHM of a bright star dropped (the next "
                      f"pass finds the real ones again)")
        res["adaptive"]["seconds"] = time.perf_counter() - t0
        hist.append(dict(psf=psfW, exposure=expW, result=res, version=__version__,
                         bf=None if _BF["prof"] is None else
                         dict(r=_BF["r"].copy(), prof=_BF["prof"].copy(), L0=_BF["L0"]),
                         residStd=res["residStdHistory"][-1], nPeaks=len(res["peaks"]),
                         bgImage=bgW, psfChange=psfChange, badBitmask=badBitmask,
                         rejects=np.asarray(P["_haloRejects"], float).reshape(-1, 2).copy(),
                         poissonK=P["poissonK"]))
        if P["autoPoisson"] and res["snaps"]:
            try:
                import contextlib
                import io
                import types
                fake = types.SimpleNamespace(outerHistory=[hist[-1]], badBitmask=badBitmask,
                                             config=cfg)
                with contextlib.redirect_stdout(io.StringIO()), \
                        L.TIMER.step("noise check (autoPoisson)", outer=k):
                    dg = diagnoseResidual(fake, plot=False)
                share = dg.get("noiseShare", 0.0)
                hfR = dg["highfreq"]["ratio"]
                kNew = float(dg["highfreq"]["k"])
                sz = dg["bright-star disks"]["sigmaZ"]
                ratio = share
                if share >= 0.5 and len(hfR) and hfR[-1] > 1.15 and np.isfinite(kNew) \
                        and kNew > 0:
                    P["poissonK"] = max(P["poissonK"], kNew)
                    hist[-1]["poissonK"] = P["poissonK"]          # used by sigma='effective'
                    print(f"  noise check: bright-star excess is pixel-scale noise ({100 * share:.0f}%) "
                          f"-> variance += {P['poissonK']:.4g} x model from now on")
                else:
                    print(f"  noise check: bright-star disks sigmaZ {sz:.2f}; missing photon noise "
                          f"explains {100 * share:.0f}% of the excess -> variance unchanged")
            except Exception as e:
                print(f"  noise check failed ({type(e).__name__}: {e})")
        if P["modelErrMeasure"] and res["snaps"]:
            try:
                with L.TIMER.step("PSF model-error measurement", outer=k):
                    eps, _ = measureModelError(expW, res, P)
                hist[-1]["modelErr"] = eps
                if P["fitSysFromData"] and eps > 0:
                    P["sysFrac"] = max(eps, 0.002)
                    print(f"  -> fit weights use sysFrac = {P['sysFrac']:.3g} from now on")
            except Exception as e:
                print(f"  model-error measurement failed ({type(e).__name__}: {e})")
        ad = res["adaptive"]
        nNow = len(res["peaks"])
        growth = (abs(nNow - hist[-2]["nPeaks"]) / max(hist[-2]["nPeaks"], 1)
                  if len(hist) > 1 else np.inf)
        psfSettled = (not P["refitPsf"]) or (np.isfinite(psfChange) and psfChange < P["psfTol"])
        print(f"\nouter pass {k + 1}: {nNow} sources ({int(res['isGaia'].sum())} Gaia), "
              f"{ad['nInner']} inner iteration(s), stop: {ad['stop']}, residual "
              f"{'has EXCESS' if ad['missing'] else 'clean'}, source change "
              f"{100 * growth:.1f}%, PSF change into this pass {100 * psfChange:.2f}%, "
              f"{ad['seconds']:.0f}s")
        if viz and res["snaps"]:
            try:
                L.plotIterationOverview(expW, res["snaps"][-1],
                                        dict(residStd=res["residStdHistory"],
                                             nPeaks=res["nPeaksHistory"],
                                             nZero=res["nZeroAmpHistory"]),
                                        k, L._dataNorm(expW.image.array))
            except Exception as e:
                print(f"(overview plot failed: {e})")
        if k + 1 >= P["maxOuter"]:
            if ad["missing"]:
                print(f"WARNING: maxOuter={P['maxOuter']} reached with excess remaining")
            break
        if k + 1 >= P["minOuter"] and growth < P["outerGrowthTol"] and psfSettled:
            print("outer loop converged: " + ("residual clean, " if not ad["missing"] else
                  "excess remains but nothing changes any more, ") + "sources and PSF stable")
            break
        if not res["snaps"]:
            print("no sources -- stopping")
            break
        if P["psfRefitMaxChi2"] and P["refitPsf"]:
            # refit the PSF only if this pass's PSF does not fit the bright stars
            import types
            q = psfFitQuality(types.SimpleNamespace(outerHistory=[hist[-1]], badBitmask=badBitmask))
            hist[-1]["psfChi2"] = q["chi2"]
            thr = float(P["psfRefitMaxChi2"])
            if not np.isfinite(q["chi2"]) or q["chi2"] <= thr:
                print(f"PSF check: bright-star chi2 {q['chi2']:.2f} from {q['nStars']} stars "
                      f"(<= {thr:g} or too few stars) -> no PSF refit, done")
                break
            print(f"PSF check: bright-star chi2 {q['chi2']:.2f} from {q['nStars']} stars > {thr:g} "
                  f"-> PSF refit and another pass")

        # ---- refit background + PSF from this pass's model ---------------------
        expN = raw.clone()
        with L.TIMER.step("mask + refit background", outer=k):
            srcMask = L.maskSourcesFromModel(expN, res["modelFull"])
            if P["bgSatMaskFwhm"]:
                from scipy.ndimage import distance_transform_edt
                satm = (expN.mask.array & expN.mask.getPlaneBitMask("SAT")) != 0
                if satm.any():
                    halo = distance_transform_edt(~satm) <= P["bgSatMaskFwhm"] * L._fwhm(psfW, c)
                    expN.mask.array[halo] |= expN.mask.getPlaneBitMask("DETECTED")
                    print(f"  background refit also ignores saturated-star halos "
                          f"({100 * halo.mean():.1f}% of the cutout)")
            try:
                if P["bgMode"] == "spline":
                    expN, bgW = L.refitBackground(expN, useApprox=P["bgUseApprox"],
                                                  binSize=P["bgBinSize"])
                else:
                    expN, bgW = refitBackgroundLowfit(expN, P["bgMode"])
                bgSub = np.asarray(bgW.array, float) if bgW is not None else None
            except Exception as e:
                print(f"  background refit failed ({type(e).__name__}: {e}) -- keeping image")
                bgSub = None
        psfNew = psfW
        expN.setPsf(psfW)
        if P["refitPsf"]:
            with L.TIMER.step("PSF refit (PIFF)", outer=k):
                try:
                    psfNew = refitPsfPiff(expW, psfW, res, P, c)
                    hist[-1]["psfRefitRaw"] = psfNew      # PIFF's own model, before the wings
                except Exception as e:
                    print(f"  PIFF PSF refit failed ({type(e).__name__}: {e}) -- keeping the "
                          f"pass's PSF")
                    psfNew = psfW
        if P["psfWingSize"]:
            wp = None
            if P["wingsFromStars"]:
                try:
                    wp = wingProfilePsf(expW, res, psfNew, P)
                except Exception as e:
                    print(f"  wings from stars failed ({type(e).__name__}: {e})")
            if wp is not None:
                psfNew = wp
            elif psfNew is not psfW:
                psfNew = extendPsfWingsKeep(psfNew, c, P["psfWingSize"], blend=P["psfExtBlend"],
                                            keepAngular=P["wingKeepAngular"])
        if P["psfCoreMedian"]:
            with L.TIMER.step("PSF core (median stack)", outer=k):
                try:
                    psfNew = refinePsfMedian(
                        expW, psfNew, res, badBitmask, P,
                        dict(supportFrac=P["supportFrac"], sysFrac=P["sysFrac"],
                             poissonK=P["poissonK"]),
                        fit0=res["snaps"][-1]["fit"] if psfNew is psfW else None)
                except Exception as e:
                    print(f"  PSF core (median stack) failed ({type(e).__name__}: {e})")
        if psfNew is not psfW:
            psfNew = regularizePsf(psfNew, c, P)
        psfChange = _kernelChange(psfW, psfNew, c) if psfNew is not psfW else 0.0
        if P["bfTerm"]:
            with L.TIMER.step("brightness-dependent PSF", outer=k):
                try:
                    for _ in range(2):
                        moved = fitBrightnessTerm(
                            expW, psfNew, res, badBitmask, P,
                            dict(supportFrac=P["supportFrac"], sysFrac=P["sysFrac"],
                                 poissonK=P["poissonK"]))
                        psfChange = max(psfChange, moved)     # a change -> not settled yet
                        if moved < P["psfTol"]:
                            break
                except Exception as e:
                    print(f"  brightness term failed ({type(e).__name__}: {e})")
        expN.setPsf(psfNew)
        expW, psfW = expN, psfNew
    if P["psfRefitMaxChi2"] and P["refitPsf"] and len(hist) > 1 \
            and np.isfinite(hist[-2].get("psfChi2", np.nan)):
        # a conditional refit is kept only if its stars fit better than the pass before it
        import types
        q = psfFitQuality(types.SimpleNamespace(outerHistory=[hist[-1]], badBitmask=badBitmask))
        hist[-1]["psfChi2"] = q["chi2"]
        if not (q["chi2"] < hist[-2]["psfChi2"]):
            print(f"PSF check: after the refit the bright-star chi2 is {q['chi2']:.2f}, not better "
                  f"than {hist[-2]['psfChi2']:.2f} -> the pass before the refit is kept")
            hist[-2]["refitRejected"] = True
            hist.pop()
    printTiming()
    return hist


def dropOffDetectorGaia(exposure, xy, rows):
    """Drop Gaia starting positions that lie beyond the detector edge.

    A star outside the cutout whose nearest cutout pixel is flagged EDGE or NO_DATA lies off the
    detector: no pixel constrains its flux, so the joint fit can give it an absurd value whose
    wings then spoil the edge of the image.  Stars outside a cutout edge that is not a detector
    edge are kept (their wings fall on real pixels and their neighbours need them).

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        The cutout.
    xy : `numpy.ndarray`
        Gaia positions (detector px), shape (N, 2).
    rows : `numpy.ndarray`
        Their rows in the Gaia table.

    Returns
    -------
    xy, rows : `numpy.ndarray`
        The positions and rows that are kept.
    """
    xy = np.asarray(xy, float).reshape(-1, 2)
    if not len(xy):
        return xy, rows
    bb = exposure.getBBox()
    mk = exposure.mask
    bits = 0
    for name in ("EDGE", "NO_DATA"):
        try:
            bits |= mk.getPlaneBitMask(name)
        except Exception:
            pass
    if not bits:
        return xy, rows
    ix = np.round(xy[:, 0]).astype(int) - bb.getMinX()
    iy = np.round(xy[:, 1]).astype(int) - bb.getMinY()
    ny, nx = mk.array.shape
    outside = (ix < 0) | (ix >= nx) | (iy < 0) | (iy >= ny)
    nearest = mk.array[np.clip(iy, 0, ny - 1), np.clip(ix, 0, nx - 1)]
    keep = ~(outside & ((nearest & bits) != 0))
    if (~keep).any():
        print(f"  dropped {int((~keep).sum())} Gaia star(s) beyond the detector edge")
    return xy[keep], np.asarray(rows)[keep]


def runCutoutGaia(rawCrop, psf, badBitmask, gaiaTbl=None, config=None, interiorBbox=None,
                  starCat=None, bgImage=None, viz=False, name="cutout", gmagMax=None,
                  **overrides):
    """Run the adaptive pipeline on one cropped exposure, starting from Gaia positions.

    Parameters
    ----------
    rawCrop : `lsst.afw.image.Exposure`
        Cutout before background subtraction.
    psf : `lsst.afw.detection.Psf`
        Initial PSF.
    badBitmask : `int`
        Mask bits of pixels to ignore.
    gaiaTbl : `astropy.table.Table`, optional
        Gaia catalogue (see `lsst.meas.crowd.gaiaCatalog.loadGaiaCatalog`); None = no Gaia.
    config : `dict`, optional
        Pipeline configuration.
    interiorBbox : `lsst.geom.Box2I`, optional
        The requested box without padding (default: the whole cutout).
    starCat : `lsst.afw.table.SourceCatalog`, optional
        Detector-level PSF stars.
    bgImage : `lsst.afw.image.Image`, optional
        Detector-level background.
    viz : `bool`, optional
        Draw the per-pass overview.
    name : `str`, optional
        Cutout name.
    gmagMax : `float`, optional
        Only start from Gaia stars brighter than this G magnitude.
    **overrides
        Configuration overrides.

    Returns
    -------
    run : `lsst.meas.crowd.session.CutoutRun`
        The result; its catalogue also has ``fromGaia``, ``gaiaSourceId``, ``gaiaG``,
        ``gaiaDx`` and ``gaiaDy``.
    """
    from . import session as cn
    cfg = cn.makeConfig(config, **overrides)
    P = _params(cfg)
    cb = rawCrop.getBBox()
    interiorBbox = interiorBbox or cb
    gaiaXy, rows = selectGaiaSources(gaiaTbl, cb, L._fwhm(psf, cb.getCenter()),
                                     P["gaiaPadFwhm"], gmagMax, P["gaiaMinSepPx"])
    if P["gaiaDropOffDetector"]:
        gaiaXy, rows = dropOffDetectorGaia(rawCrop, gaiaXy, rows)
    t0 = time.perf_counter()
    gm = (np.asarray(gaiaTbl["phot_g_mean_mag"], float)[rows]
          if gaiaTbl is not None and len(rows) and "phot_g_mean_mag" in gaiaTbl.colnames else None)
    hist = runAdaptivePipeline(rawCrop, psf, badBitmask, gaiaXy=gaiaXy, gaiaRows=rows,
                               starCat=starCat, bgImage=bgImage, viz=viz, gaiaGmag=gm, **cfg)
    res = hist[-1]["result"]
    S = res["S"]
    cat = cn.buildCatalog(hist, interiorBbox)
    cat["fromGaia"] = S["fromGaia"]
    gi = S["gaia"]
    has = gi >= 0
    sid = np.full(len(gi), -1, np.int64)
    gG = np.full(len(gi), np.nan)
    if gaiaTbl is not None and has.any():
        sid[has] = np.asarray(gaiaTbl["source_id"], np.int64)[gi[has]]
        if "phot_g_mean_mag" in gaiaTbl.colnames:
            gG[has] = np.asarray(gaiaTbl["phot_g_mean_mag"], float)[gi[has]]
    cat["gaiaSourceId"], cat["gaiaG"] = sid, gG
    d = S["xy"] - S["ref"]
    cat["gaiaDx"], cat["gaiaDy"] = d[:, 0], d[:, 1]
    cat["extended"] = S["ext"] > 0
    cat["extSigmaPx"] = S["ext"]
    summary = dict(name=name, status="ok", nSources=len(res["peaks"]),
                   nGaiaInput=int(len(gaiaXy)), nFromGaia=int(S["fromGaia"].sum()),
                   nInInterior=int(np.sum(cat["inInterior"])),
                   bboxFitted=[cb.getMinX(), cb.getMaxX(), cb.getMinY(), cb.getMaxY()],
                   interiorBbox=[interiorBbox.getMinX(), interiorBbox.getMaxX(),
                                 interiorBbox.getMinY(), interiorBbox.getMaxY()],
                   residStdPerOuter=[h["residStd"] for h in hist],
                   nPeaksPerOuter=[h["nPeaks"] for h in hist],
                   psfFwhmPxPerOuter=[L._fwhm(h["psf"], h["exposure"].getBBox().getCenter())
                                      for h in hist],
                   psfChangePerOuter=[h["psfChange"] for h in hist],
                   adaptivePerOuter=[{k: v for k, v in h["result"]["adaptive"].items()
                                      if k != "final"} for h in hist],
                   residualClean=not res["adaptive"]["missing"],
                   wallSeconds=time.perf_counter() - t0, pipelineKwargs=cfg)
    run = cn.CutoutRun(name, hist, cat, summary, rawCrop, interiorBbox,
                       hist[0].get("badBitmask", badBitmask), cfg, gaia=gaiaTbl)
    try:                                 # the photometry catalogue, with the Gaia comparison
        from .photometry import measurePhotometry
        run.photometry = measurePhotometry(run)
    except Exception as e:
        print(f"photometry failed ({type(e).__name__}: {e}); run.photometry is None")
    return run


_PAR = {}


def _parWorker(name):
    """Fit one cutout in a forked worker process (inherits the session, nothing is pickled)."""
    import pickle
    from . import session as cn
    session, config, outDir, gmagMax, overrides = _PAR["args"]
    job = session.jobs[name]
    run = runCutoutGaia(job["raw"], session.psf, session.badBitmask, session.gaia, config,
                        interiorBbox=job["interior"], starCat=session.starCat,
                        bgImage=session.bgImage, viz=False, name=name, gmagMax=gmagMax,
                        **overrides)
    path = None
    if outDir:
        path = os.path.join(outDir, f"visit{session.visit}_det{session.detector}", name)
        cn.saveRun(run, path)
    try:
        pickle.dumps(run)
        return name, run, run.summary, path
    except Exception as e:                     # LSST objects that do not pickle
        print(f"[{name}] result not transferable to the notebook ({e}); saved to {path}")
        return name, None, run.summary, path


def checkBrightNeighbours(run, brightSnr=300.0, withinFwhm=4.0, fluxRatio=5.0,
                          nControls=7, plot=True, maxShow=16, verbose=True, similarMin=3):
    """Test whether sources on the edges of bright stars are real.

    For every source within ``withinFwhm`` FWHM of a star at least ``fluxRatio`` times brighter
    (with peak S/N >= ``brightSnr``), its PSF-weighted flux is compared with the residual's flux
    at control positions at the same distance from the bright star, rotated in 45-degree steps.
    A mismatch pattern of the bright star (rings, spikes, lobes) puts similar flux at several
    angles; a real star is significantly brighter than its controls.  Verdicts: 'Gaia' (real by
    construction), 'real' (significance >= 5 and at most one similar angle), 'probable'
    (significance >= 3, or two similar angles), 'doubtful' (significance < 3, or similar flux at
    >= ``similarMin`` angles).

    Parameters
    ----------
    run : `lsst.meas.crowd.session.CutoutRun`
        A finished run.
    brightSnr : `float`, optional
        Minimum peak S/N of a bright star.
    withinFwhm : `float`, optional
        Neighbour radius [FWHM].
    fluxRatio : `float`, optional
        Minimum brightness ratio of the bright star to its neighbour.
    nControls : `int`, optional
        Number of control angles.
    plot : `bool`, optional
        Show thumbnails of the non-Gaia neighbours.
    maxShow : `int`, optional
        Maximum number of thumbnails.
    verbose : `bool`, optional
        Print the table.
    similarMin : `int`, optional
        Number of similar control angles that makes a source doubtful.

    Returns
    -------
    table : `astropy.table.Table`
        One row per neighbour: position, flux, significance, number of similar angles, verdict.
    """
    final = run.outerHistory[-1]
    exp, res = final["exposure"], final["result"]
    S, fit = res["S"], res["snaps"][-1]["fit"]
    bb = exp.getBBox()
    X0, Y0 = bb.getMinX(), bb.getMinY()
    data = exp.image.array
    model = fit["modelFull"]          # PSF-only joint model: bright-star corrections would hide
    var, good = exp.variance.array, fit["good"]   # the repeating halo pattern at the controls
    psf = exp.getPsf()
    c = bb.getCenter()
    fwhm = L._fwhm(psf, c)
    psfPeak = psf.computeKernelImage(c).array.max()
    noise = float(np.sqrt(np.nanmedian(var)))
    amps = fit["amps"]
    snr = amps * psfPeak / noise
    xy = S["xy"]
    bright = np.flatnonzero(snr >= brightSnr)
    rows = []
    if not len(bright):
        print("no bright stars")
        return Table()
    btree = cKDTree(xy[bright])
    alltree = cKDTree(xy)
    resid = data - model
    R2 = (1.5 * fwhm) ** 2

    def psfFlux(img, x, y):
        """PSF-weighted amplitude (and its error) of img at (x, y) over good pixels."""
        st, sb = L.psfStamp(psf, x, y, bb, taper=L.WING_TAPER)
        if st is None:
            return np.nan, np.nan
        ys, xs = L.bboxToSlices(sb, bb)
        yy, xx = np.mgrid[sb.getMinY():sb.getMaxY() + 1, sb.getMinX():sb.getMaxX() + 1]
        m = good[ys, xs] & (((xx - x) ** 2 + (yy - y) ** 2) < R2) & (var[ys, xs] > 0)
        if m.sum() < 8:
            return np.nan, np.nan
        w = 1.0 / var[ys, xs][m]
        p = st[m]
        den = np.sum(p * p * w)
        return float(np.sum(p * img[ys, xs][m] * w) / den), float(1.0 / np.sqrt(den))

    for j in range(len(xy)):
        if snr[j] >= brightSnr:
            continue
        for k in btree.query_ball_point(xy[j], withinFwhm * fwhm):
            b = bright[k]
            if amps[b] < fluxRatio * max(amps[j], 1e-9):
                continue
            cj = fit["comps"][j]
            own = np.zeros_like(data)
            if cj is not None:
                own[cj["ys"], cj["xs"]] = amps[j] * cj["stamp"]
            aJ, eJ = psfFlux(resid + own, *xy[j])
            dx, dy = xy[j] - xy[b]
            d = float(np.hypot(dx, dy))
            th0 = np.arctan2(dy, dx)
            ctrl = []
            for q in range(1, nControls + 1):
                th = th0 + q * 2 * np.pi / (nControls + 1)
                cx, cy = xy[b, 0] + d * np.cos(th), xy[b, 1] + d * np.sin(th)
                if not (X0 <= cx <= bb.getMaxX() and Y0 <= cy <= bb.getMaxY()):
                    continue
                # a control on top of another (non-negligible) source measures THAT source's
                # mismatch, not the bright star's halo pattern -> skip it
                near = [k2 for k2 in alltree.query_ball_point((cx, cy), 1.5 * fwhm)
                        if k2 not in (j, b) and amps[k2] > 0.3 * max(amps[j], 1e-9)]
                if near:
                    continue
                aC, _ = psfFlux(resid, cx, cy)
                if np.isfinite(aC):
                    ctrl.append(aC)
            ctrl = np.array(ctrl)
            nSim = 0
            if len(ctrl) >= 3 and np.isfinite(aJ):
                med = float(np.median(ctrl))
                spread = float(1.4826 * np.median(np.abs(ctrl - med)))
                sig = (aJ - med) / max(eJ, spread, 1e-9)
                nSim = int((ctrl >= 0.5 * aJ).sum()) if aJ > 0 else len(ctrl)
            else:
                med, spread, sig = np.nan, np.nan, np.nan
            if S["fromGaia"][j]:
                verdict = "Gaia"
            elif not np.isfinite(sig):
                verdict = "n/a"
            elif nSim >= similarMin:   # the same "flux" repeats at other angles: halo pattern
                verdict = "doubtful"
            elif sig >= 5 and nSim < 2:
                verdict = "real"
            elif sig >= 3:              # (two similar angles can be chance in a crowded field)
                verdict = "probable"
            else:
                verdict = "doubtful"
            rows.append((j, xy[j, 0], xy[j, 1], int(b), d / fwhm, amps[j] / amps[b], snr[j],
                         aJ, med, spread, sig, len(ctrl), nSim, verdict))
            break
    t = Table(rows=rows, names=("id", "x", "y", "brightId", "distFwhm", "fluxRatio",
                                "peakSnr", "flux", "controlMedian", "controlScatter",
                                "significance", "nControls", "nSimilar", "verdict")) if rows else Table()
    if not len(t):
        print("no sources next to bright stars")
        return t
    if verbose:
        cnt = {v: int((t["verdict"] == v).sum()) for v in ("Gaia", "real", "probable", "doubtful", "n/a")}
        print(f"{len(t)} source(s) within {withinFwhm:g} FWHM of a >= {fluxRatio:g}x brighter star "
              f"(peak S/N >= {brightSnr:g}): " + ", ".join(f"{v} {n}" for v, n in cnt.items() if n))
        print(f"{'id':>5s} {'x':>8s} {'y':>8s} {'d[FWHM]':>7s} {'f/f_b':>7s} {'S/N':>6s} "
              f"{'signif':>6s} {'similar':>7s}  verdict   (similar = control angles with >= half "
              f"its flux)")
        for r in sorted(t, key=lambda r: (r["verdict"] != "doubtful", np.nan_to_num(r["significance"]))):
            print(f"{r['id']:5d} {r['x']:8.1f} {r['y']:8.1f} {r['distFwhm']:7.2f} {r['fluxRatio']:7.3f} "
                  f"{r['peakSnr']:6.1f} {r['significance']:6.1f} {r['nSimilar']:4d}/{r['nControls']:<2d}"
                  f"  {r['verdict']}")
    if plot:
        import matplotlib.pyplot as plt
        from astropy.visualization import simple_norm
        show = [r for r in sorted(t, key=lambda r: np.nan_to_num(r["significance"]))
                if r["verdict"] != "Gaia"][:maxShow]
        if show:
            h = int(round(3 * fwhm))
            fig, axes = plt.subplots(len(show), 3, figsize=(10, 3.2 * len(show)), squeeze=False)
            for axRow, r in zip(axes, show):
                j, b = int(r["id"]), int(r["brightId"])
                cj = fit["comps"][j]
                own = np.zeros_like(data)
                if cj is not None:
                    own[cj["ys"], cj["xs"]] = amps[j] * cj["stamp"]
                ix, iy = int(round(r["x"])) - X0, int(round(r["y"])) - Y0
                xa, xb_ = max(ix - h, 0), min(ix + h + 1, data.shape[1])
                ya, yb_ = max(iy - h, 0), min(iy + h + 1, data.shape[0])
                ext = (X0 + xa - .5, X0 + xb_ - .5, Y0 + ya - .5, Y0 + yb_ - .5)
                dwin = data[ya:yb_, xa:xb_]
                rw = (resid + own)[ya:yb_, xa:xb_]
                lim = max(np.nanpercentile(np.abs(rw), 99), 1e-9)
                for ax, img, kw, ttl in (
                        (axRow[0], dwin, dict(cmap=L.CMAP, norm=simple_norm(dwin, stretch="asinh",
                                                                            percent=99.5)), "data"),
                        (axRow[1], rw, dict(cmap="RdBu_r", vmin=-lim, vmax=lim),
                         "residual WITHOUT this source"),
                        (axRow[2], resid[ya:yb_, xa:xb_], dict(cmap="RdBu_r", vmin=-lim, vmax=lim),
                         "residual WITH it")):
                    ax.imshow(img, extent=ext, origin="lower", **kw)
                    ax.plot(r["x"], r["y"], "+", color="k", ms=10, mew=1.5)
                    ax.set_title(ttl, fontsize=9)
                    ax.set_xticks([]); ax.set_yticks([])
                    ax.annotate("", xy=(xy[b, 0], xy[b, 1]), xytext=(r["x"], r["y"]),
                                arrowprops=dict(arrowstyle="->", color="0.4", lw=0.8),
                                annotation_clip=True)
                axRow[0].set_ylabel(f"#{j}  {r['verdict']}\nsignif {r['significance']:.1f}",
                                    fontsize=9)
            fig.suptitle("Sources next to bright stars (least significant first; arrow points to "
                         "the bright star)", fontsize=11)
            plt.tight_layout()
            plt.show()
    return t


def diagnoseResidual(run, brightSnr=300.0, diskFwhm=3.0, plot=True):
    """Decide whether what is left around bright stars is noise or model error.

    For empty sky, bright-star disks (within ``diskFwhm`` FWHM of stars with peak S/N >=
    ``brightSnr``) and other source pixels: ``sigmaZ`` (robust std of residual/sigma; 1 =
    matches the variance plane) and ``coherence`` (robust std of the 3x3-averaged residual/sigma,
    x3, over sigmaZ, squared; white noise gives 1).  Also the pixel-to-pixel scatter against
    model flux, which measures missing photon noise.

    Parameters
    ----------
    run : `lsst.meas.crowd.session.CutoutRun`
        A finished run.
    brightSnr : `float`, optional
        Minimum peak S/N of a bright star.
    diskFwhm : `float`, optional
        Radius of the bright-star disks [FWHM].
    plot : `bool`, optional
        Show residual/sigma, its 3x3 average and its matched-filter S/N.

    Returns
    -------
    result : `dict`
        Per region ``sigmaZ``, ``coherence`` and pixel count; ``highfreq`` (pixel-to-pixel
        scatter vs model flux, with ``k``) and ``noiseShare`` (fraction of the bright-disk excess
        explained by missing photon noise).
    """
    from scipy.ndimage import uniform_filter
    final = run.outerHistory[-1]
    exp, res = final["exposure"], final["result"]
    S = res["S"]
    fit = res["snaps"][-1]["fit"]
    bb = exp.getBBox()
    X0, Y0 = bb.getMinX(), bb.getMinY()
    data, model, var = exp.image.array, res["modelFull"], exp.variance.array
    bad = ((exp.mask.array & run.badBitmask) != 0) | ~np.isfinite(data - model) | ~(var > 0)
    fwhm = L._fwhm(exp.getPsf(), bb.getCenter())
    resid = data - model
    excl = unmodeledNearMask(resid, var, bad, fwhm)
    try:
        P = _params(run.config)
        excl |= satZones(exp, fwhm, P)[1] if P["satZoneFwhm"] else False
    except Exception:
        pass
    good = ~bad & ~excl
    z = np.where(good, resid / np.sqrt(np.where(var > 0, var, 1.0)), 0.0)
    noise = float(np.sqrt(np.nanmedian(var[good])))
    psfPeak = exp.getPsf().computeKernelImage(bb.getCenter()).array.max()
    snr = fit["amps"] * psfPeak / noise
    disks = _starMask(data.shape, X0, Y0, S["xy"][snr >= brightSnr], diskFwhm * fwhm) & good
    sky = good & (model < 0.3 * noise)
    other = good & ~sky & ~disks
    wgt = uniform_filter(good.astype(float), 3)
    zb = np.where(wgt > 0.999, uniform_filter(z, 3) / np.maximum(wgt, 1e-9), np.nan)

    def rs(x):
        x = x[np.isfinite(x)]
        if x.size < 20:
            return np.nan
        q = np.percentile(x, [25, 75])
        return (q[1] - q[0]) / 1.349

    out = {}
    print(f"{'region':22s} {'pixels':>8s} {'sigmaZ':>8s} {'coherence':>10s}")
    def cs(x):                       # clipped plain std: structure lives in the tails too
        x = x[np.isfinite(x)]
        x = x[np.abs(x) < 20]
        return float(np.std(x)) if x.size >= 20 else np.nan

    for name, m in (("empty sky", sky), ("bright-star disks", disks), ("other source pixels", other)):
        sz = rs(z[m])
        sp, sb = cs(z[m]), cs(zb[m])
        coh = (3 * sb / sp) ** 2 if np.isfinite(sp) and np.isfinite(sb) and sp > 0 else np.nan
        out[name] = dict(n=int(m.sum()), sigmaZ=sz, coherence=coh)
        print(f"{name:22s} {int(m.sum()):8d} {sz:8.3f} {coh:10.2f}")
    cSky = out["empty sky"]["coherence"]
    cB, sB = out["bright-star disks"]["coherence"], out["bright-star disks"]["sigmaZ"]
    print("\npixel-to-pixel scatter vs model flux:")
    hf = L.highfreqNoiseCheckArrays(resid, var, model, good, verbose=True)
    out["highfreq"] = hf
    # Decision: how much of the disks' excess variance (sigmaZ^2 - 1) is explained by
    # pixel-to-pixel scatter above the variance plane at the brightest model fluxes?
    hfBright = float(hf["ratio"][-1]) if len(hf["ratio"]) else np.nan
    if np.isfinite(sB) and np.isfinite(hfBright) and sB > 1.02:
        share = max(0.0, hfBright - 1.0) / max(sB ** 2 - 1.0, 1e-9)
        out["noiseShare"] = share
        if share >= 0.5:
            verdict = ("bright-star disks: excess is PIXEL-SCALE NOISE (pixel-to-pixel scatter "
                       "explains it) -- photon noise missing from the variance plane; use "
                       "poissonK=k.")
        elif share >= 0.25:
            verdict = "bright-star disks: MIXED -- part missing photon noise, part model structure."
        else:
            verdict = ("bright-star disks: MODEL STRUCTURE -- the variance plane is right "
                       "(pixel-to-pixel scatter ~ variance), the excess is coherent residual "
                       "the model misses.  See showBrightStarStack(run).")
        print(f"\nbright disks: sigmaZ^2 = {sB ** 2:.2f}; pixel-to-pixel scatter^2/variance at the "
              f"brightest fluxes = {hfBright:.2f}  ->  noise explains {100 * share:.0f}% of the "
              f"excess  ->  {verdict}")
        out["verdict"] = verdict
    if plot:
        import matplotlib.pyplot as plt
        snrmap = ca._matchedSnr(np.where(good, resid, 0.0), np.where(var > 0, var, 1.0), good,
                                fwhm, sky)[0]
        ext = (X0 - .5, X0 + data.shape[1] - .5, Y0 - .5, Y0 + data.shape[0] - .5)
        cm = plt.get_cmap("RdBu_r").copy()
        cm.set_bad(EXCLUDED_COLOR)
        fig, ax = plt.subplots(1, 3, figsize=(21, 6.5), sharex=True, sharey=True)
        panels = ((np.ma.masked_where(~good, z), 4, "residual / σ (per pixel)"),
                  (np.ma.masked_where(~np.isfinite(zb), 3 * zb), 4,
                   "3x3-averaged residual / σ  (x3: noise keeps the same scale)"),
                  (np.ma.masked_where(~good, snrmap), 5,
                   "matched-filter S/N of the residual (only coherent structure survives)"))
        for a, (img, lim, ttl) in zip(ax, panels):
            im = a.imshow(img, extent=ext, origin="lower", cmap=cm, vmin=-lim, vmax=lim)
            plt.colorbar(im, ax=a, fraction=0.046, pad=0.04)
            a.contour(X0 + np.arange(data.shape[1]), Y0 + np.arange(data.shape[0]),
                      disks.astype(float), levels=[0.5], colors="k", linewidths=0.6)
            a.set_title(ttl, fontsize=10)
        fig.suptitle("Noise or structure? (black contours = bright-star disks; grey = excluded)",
                     fontsize=11)
        plt.tight_layout()
        plt.show()
    return out


BAD_PIXEL_COLOR = "#ff00ff"     # magenta: in neither viridis/mako nor RdBu_r


NEARSAT_COLOR = "#ff9900"       # orange: near-saturated cores excluded by option B


EXCLUDED_COLOR_GRAY = "#3399ff"  # blue: same areas when the residual is shown in greyscale


EXCLUDED_COLOR = "#8c8c8c"      # grey: unmodeled flux next to bad pixels (not in either map)


def modeledNear(modeled, bad, fwhm):
    """Return the pixels closer to a modelled (near-saturated) core than to any other masked pixel.

    Residual blobs there are not grown into the excluded area by `unmodeledNearMask`.

    Parameters
    ----------
    modeled : `numpy.ndarray` [`bool`]
        Masked pixels whose star is in the model.
    bad : `numpy.ndarray` [`bool`]
        All masked pixels.
    fwhm : `float`
        PSF FWHM [px] (unused; kept for a uniform signature).

    Returns
    -------
    near : `numpy.ndarray` [`bool`]
        Pixels nearer to a modelled core than to other masked pixels.
    """
    from scipy.ndimage import distance_transform_edt
    if not modeled.any():
        return np.zeros(bad.shape, bool)
    hard = bad & ~modeled
    dm = distance_transform_edt(~modeled)
    dh = distance_transform_edt(~hard) if hard.any() else np.full(bad.shape, np.inf)
    return dm < dh


def unmodeledNearMask(resid, var, bad, fwhm, padFwhm=1.5, growSnr=2.5, reachFwhm=4.0,
                      modeled=None):
    """Find the pixels whose residual cannot be judged because a source there is partly masked.

    Everything within ``padFwhm`` FWHM of a bad pixel, plus any positive residual blob
    (matched-filter S/N > ``growSnr``) touching that pad, out to ``reachFwhm`` FWHM from the
    mask.  Masked cores whose star is in the model (``modeled``, near-saturated cores fitted from
    their wings) get no pad: the residual next to them is real information.

    Parameters
    ----------
    resid : `numpy.ndarray`
        Residual image.
    var : `numpy.ndarray`
        Variance image.
    bad : `numpy.ndarray` [`bool`]
        Bad pixels.
    fwhm : `float`
        PSF FWHM [px].
    padFwhm : `float`, optional
        Pad around bad pixels [FWHM].
    growSnr : `float`, optional
        Matched-filter S/N of residual blobs grown into the excluded area.
    reachFwhm : `float`, optional
        Maximum distance of the excluded area from the mask [FWHM].
    modeled : `numpy.ndarray` [`bool`], optional
        Masked pixels whose star is in the model.

    Returns
    -------
    excluded : `numpy.ndarray` [`bool`]
        Pixels to exclude (not including the bad pixels themselves).
    """
    from scipy.ndimage import distance_transform_edt, label
    if not bad.any():
        return np.zeros(bad.shape, bool)
    modeled = (modeled & bad) if modeled is not None else np.zeros(bad.shape, bool)
    hard = bad & ~modeled
    dist = distance_transform_edt(~bad)
    pad = ~bad & (distance_transform_edt(~hard) <= padFwhm * fwhm) if hard.any() \
        else np.zeros(bad.shape, bool)

    usable = ~bad & np.isfinite(resid) & np.isfinite(var) & (var > 0)
    snr = ca._matchedSnr(np.where(usable, resid, 0.0), np.where(usable, var, 1.0), usable, fwhm,
                         usable & ~pad)[0]
    lab, _ = label((snr > growSnr) & usable & ~modeledNear(modeled, bad, fwhm)
                   & (dist <= reachFwhm * fwhm))
    touch = np.unique(lab[pad & (lab > 0)])
    return pad | (np.isin(lab, touch[touch > 0]) & (lab > 0))


def runSessionGaia(session, config=None, names=None, outDir=None, viz=False, plotFinal=True,
                   gmagMax=None, nJobs=1, plotKwargs=None, **overrides):
    """Run the adaptive pipeline on every (or the named) cutout of a session.

    Calls `lsst.meas.crowd.gaiaCatalog.attachGaia` first if the session has no Gaia catalogue.

    Parameters
    ----------
    session : `lsst.meas.crowd.session.Session`
        The session.
    config : `dict`, optional
        Pipeline configuration.
    names : `list` [`str`], optional
        Cutouts to run (default: all).
    outDir : `str`, optional
        Save each run under ``<outDir>/visit<V>_det<D>/<name>/``; needed with ``nJobs > 1``,
        since results that cannot be sent back are only on disk.
    viz : `bool`, optional
        Draw the per-pass overview.
    plotFinal : `bool`, optional
        Plot the final comparison of each cutout.
    gmagMax : `float`, optional
        Only start from Gaia stars brighter than this G magnitude.
    nJobs : `int`, optional
        Fit cutouts in this many parallel worker processes (Linux fork; one core each).
    plotKwargs : `dict`, optional
        Keyword arguments of `lsst.meas.crowd.plotting.plotFinalComparison`.
    **overrides
        Configuration overrides (e.g. ``maxOuter=3``).

    Returns
    -------
    runs : `dict` [`str`, `lsst.meas.crowd.session.CutoutRun`]
        The results by cutout name.
    """
    from . import session as cn
    import matplotlib.pyplot as plt
    from .plotting import plotFinalComparison
    if getattr(session, "gaia", None) is None:
        try:
            attachGaia(session)
        except Exception as e:
            print(f"Gaia unavailable ({e}) -- running WITHOUT Gaia starting positions (adaptive loops still on)")
            session.gaia = None
    runs = {}
    todo = names or list(session.jobs)
    if nJobs and nJobs > 1 and len(todo) > 1:
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor, as_completed
        if not outDir:
            print("NOTE: set outDir with nJobs>1 so results are on disk even if they cannot "
                  "be sent back to the notebook")
        _PAR["args"] = (session, config, outDir, gmagMax, overrides)
        t0 = time.perf_counter()
        with ProcessPoolExecutor(min(nJobs, len(todo)), mp_context=mp.get_context("fork")) as ex:
            futs = {ex.submit(_parWorker, nm): nm for nm in todo}
            for f in as_completed(futs):
                nm = futs[f]
                try:
                    nm, run, summ, path = f.result()
                except Exception:
                    print(f"{nm} FAILED:")
                    traceback.print_exc()
                    continue
                print(f"{nm}: {summ['nSources']} sources ({summ['nFromGaia']} Gaia), residual "
                      f"{'clean' if summ['residualClean'] else 'still shows excess'}, "
                      f"{summ['wallSeconds']:.0f}s")
                if run is not None:
                    runs[nm] = run
                    if plotFinal:
                        plotFinalComparison(run, **(plotKwargs or {}))
                        plt.show()
                elif plotFinal and path:
                    cn.plotFinalComparisonFromFits(path)
        print(f"all {len(todo)} cutouts: {time.perf_counter() - t0:.0f}s wall")
        return runs
    for k, name in enumerate(todo, 1):
        job = session.jobs[name]
        print(f"{'#' * 78}\n[{k}/{len(todo)}] {name}  interior={job['interior']}")
        try:
            run = runCutoutGaia(job["raw"], session.psf, session.badBitmask, session.gaia,
                                config, interiorBbox=job["interior"], starCat=session.starCat,
                                bgImage=session.bgImage, viz=viz, name=name, gmagMax=gmagMax,
                                **overrides)
            runs[name] = run
            s = run.summary
            print(f"{name}: {s['nSources']} sources ({s['nFromGaia']} Gaia, "
                  f"{s['nInInterior']} in interior), residual "
                  f"{'clean' if s['residualClean'] else 'still shows excess'}, "
                  f"{s['wallSeconds']:.0f}s")
            if outDir:
                cn.saveRun(run, os.path.join(outDir, f"visit{session.visit}_det{session.detector}",
                                             name))
            if plotFinal:
                plotFinalComparison(run, **(plotKwargs or {}))
                plt.show()
        except Exception:
            traceback.print_exc()
    return runs


def report(run):
    """Print what the adaptive loops did, pass by pass.

    Parameters
    ----------
    run : `lsst.meas.crowd.session.CutoutRun`
        A finished run.
    """
    hist = getattr(run, "outerHistory", run)
    for i, h in enumerate(hist, 1):
        ad = h["result"]["adaptive"]
        res = h["result"]
        print(f"outer {i}: {h['nPeaks']} sources ({int(res['isGaia'].sum())} Gaia), "
              f"{ad['nInner']} inner it., PSF change into pass "
              f"{100 * h['psfChange']:.2f}%, {ad.get('seconds', np.nan):.0f}s, stop: {ad['stop']}")
        for r in ad["log"]:
            print(f"    it {r['it'] + 1:2d}  thr {r['threshold']:4.2f}σ  N={r['n']:5d}  "
                  f"+{r['added']:<4d} peaks +{r['pos']}/-{r['neg']} (excess {r['excess']:+d})  "
                  f"{r['action']}")
        if ad["final"] is not None:
            ca._printDiag(f"  [outer {i}]", ad["final"])
    last = hist[-1]["result"]["adaptive"]
    if last["missing"] and last["final"] is not None:
        print("top remaining positive residual peaks (x, y, S/N, px to nearest fitted):")
        for x, y, s, d in [c for c in last["final"]["candidates"] if c[2] >= last["target"]][:10]:
            print(f"    ({x:7.1f}, {y:7.1f})  S/N {s:5.1f}  {d:5.1f}")


# the names used before the "Gaia starting positions" naming, so existing notebooks keep working
SEEDED_DEFAULTS = PIPELINE_DEFAULTS
runSeededPipeline = runAdaptivePipeline
runInnerSeeded = runInnerAdaptive


# old snake_case names still work (with a FutureWarning)
from ._compat import moduleGetattr  # noqa: E402
__getattr__ = moduleGetattr(globals())

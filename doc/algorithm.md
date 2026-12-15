# meas_crowd: how the pipeline works, step by step

What every step of the pipeline does, why it is there, and the exact rules behind its decisions,
with the configuration option and default for every threshold.  For running the pipeline see
[pipeline_guide.md](pipeline_guide.md); for function signatures,
[function_reference.md](function_reference.md).

![Pipeline flow at a glance](images/pipeline_flow.svg)

- [Conventions used below](#conventions-used-below)
- [1. Setup](#1-setup)
- [2. Gaia catalogue](#2-gaia-catalogue)
- [3. Preparation](#3-preparation)
- [4. Outer pass](#4-outer-pass)
    - [4a. Inner loop: find and fit sources](#4a-inner-loop-find-and-fit-sources)
    - [4b. Clean-up at the end of the pass](#4b-clean-up-at-the-end-of-the-pass)
    - [4c. Noise and PSF-error check](#4c-noise-and-psf-error-check)
- [5. Convergence test](#5-convergence-test)
- [6. Refit for the next pass](#6-refit-for-the-next-pass)
- [7. Outputs: photometry and the Gaia comparison](#7-outputs-photometry-and-the-gaia-comparison)
- [8. Whole detector](#8-whole-detector)
- [Summary of the decision rules](#summary-of-the-decision-rules)

## Conventions used below

- **S/N** usually means **peak S/N**: the source's flux × the PSF's peak value ÷ the typical pixel
  noise, i.e. how many σ its brightest pixel stands above the noise.  Where the integrated S/N of
  the fitted flux is meant (flux ÷ its error over the whole PSF), it says **flux S/N**.
- **Gaia sources** are sources whose fit started from a Gaia position and kept that link;
  **other sources** were found in the residual.
- **χ²** is Σ (residual / σ)²; **local χ²** sums a few FWHM around a source.
- **Effective variance**, used to weight every fit:
  `variance + (sysFrac × model)² + poissonK × model`, with `sysFrac = 0.03` (a 3 % allowance
  for PSF imperfection) and `poissonK` from the noise check (4c, 0 until then).
- Options are the keys of `crowd.PIPELINE_DEFAULTS` / `CROWDED_FIELD_CONFIG`; the defaults are
  those of `CROWDED_FIELD_CONFIG` (the recommended configuration; for dense stellar fields,
  `CROWDED_STELLAR_FIELD_CONFIG`, which refits the PSF from less isolated stars and fits point
  sources only).

## 1. Setup

`prepareSession(visit, detector, cutouts, pad, psfSource)`

**Why.**  Everything the fits need from the visit: pixels, which pixels to trust, and a starting
PSF.

1. **Load the `visit_image`** (Butler) and cut out each requested box grown by `pad` px (20 in
   the examples).  The padding is fitted too, so stars just outside the box are modelled
   together with their neighbours inside it; only the requested box (`inInterior`) is reported.
2. **Bad pixels:** SAT, CR, BAD, INTRP and EDGE mask planes are excluded from every fit.
3. **Detector-level PSF** (`psfSource`):
    - `"visit"` (recommended): the PSF stored with the visit image.  The visit image is already
      background-subtracted, so no further background is removed here.
    - `"refit"`: a new PSF from this detector: subtract an Akima-spline background (kept as
      `session.bgImage`), detect at 3σ, deblend and measure, select stars by size
      (`ObjectSizeStarSelectorTask`), fit a PCA PSF (spatial order 1, 512 px cells, up to 10 stars
      per cell, blends rejected).  The candidate and used stars are kept (`session.starCat`,
      `session.psfUsedXy`).

**See it:** `crowd.showPsfStars(...)` (guide recipe 2).

## 2. Gaia catalogue

`attachGaia(session)`, `selectGaiaSources(...)`

**Why.**  In a crowded field most stars are blended; starting from Gaia's positions (accurate to
milliarcseconds) gives the fit the right number of stars in the right places from the first
iteration, which detection alone cannot do in a blend.

1. **Load Gaia DR3** over the whole detector (+64 px): from the Butler reference catalogue
   (`gaia_dr3_20230707`, proper motions applied by the loader) or, if that fails, from the ESA
   archive (proper motions applied linearly).  Positions are moved to the visit's epoch and
   placed on the detector with the visit WCS.  The table is cached in `gaia_cache/`.
2. **Starting positions of a cutout:** the Gaia stars inside the fitted box grown by
   `gaiaPadFwhm` = 1.5 FWHM (stars just outside still add light inside), brightest first;
   entries closer than `gaiaMinSepPx` = 0.5 px to a brighter one are dropped as duplicates;
   optionally only stars brighter than `gmagMax`.  Stars beyond the **detector** edge (the
   nearest cutout pixel is flagged EDGE or NO_DATA) are dropped (`gaiaDropOffDetector`): no pixel
   constrains their flux, so the fit would give them absurd values whose wings spoil the edge.

## 3. Preparation

Start of `runAdaptivePipeline`, once per cutout.

| Step | What and why | Option (default) |
| --- | --- | --- |
| Saturated pixels | `"mask"`: SAT and INTRP pixels are left out and a saturated star is fitted from its wings (honest error, but it jumps at the saturation limit, and the star has no aperture flux).  `"interpolated"`: as the LSST pipeline, the ISR's interpolated values are used like data in the fit and the aperture, and the three steps below are skipped: magnitudes and errors run on smoothly through the saturation limit, but saturated fluxes are biased faint until the stitch's Gaia correction (§8) takes the bias out against the radius of the SAT area | `satPixels` ("mask") |
| Grow the saturated mask | Pixels next to saturated ones are non-linear or carry spilled charge; they are excluded too | `satGrowPx` (2 px) |
| Near-saturated cores | Optional: exclude pixels above a fraction of the saturation level and fit those stars from their wings | `nearSatFrac` (0 = off) |
| Saturated-star zones | A band around each saturated blob (following its shape, so bleed trails stay narrow) where halo and spike speckle would otherwise become fake sources: other sources need S/N ≥ 10 there, and the residual check ignores the zones | `satZoneFwhm` (2), `satZoneScale` (1), `satZoneSnr` (10), `satZoneMinPx` (4) |
| Extend the PSF wings | The visit PSF is a 41 px kernel; bright stars' wings reach further.  The kernel is extended to 81 px with a Moffat profile fitted to it and blended in between 12 and 16 px.  A degenerate fit (core width a at its 60 px bound, or more than 20 % of the flux beyond the blend) means the kernel hardly falls off, e.g. a floor in the PSF model: the floor (median of the kernel's outermost ring) is subtracted and the fit repeated, else the PSF is kept unextended.  On LSSTCam r det 144 such a tail once gave a tile a 60 px FWHM, 1.3 mag too bright fluxes and inflated errors | `psfWingSize` (81), `psfExtBlend` (12, 16) |
| Regularise the PSF | Outside 1.5 FWHM the kernel is rebuilt as a smooth, monotonically falling radial profile × a smoothed angular pattern: no holes or hot pixels, while ellipticity, lobes and spikes survive | `psfRegularize` (on), `psfRegCoreFwhm` (1.5), `psfRegSigma` (1 px) |
| Initial background | `psfSource="refit"` only: subtract `session.bgImage` | `subtractInitialBg` (on) |
| Gaia offset | A common shift between Gaia (through the WCS) and the image: the median offset of windowed centroids of ≥ 5 bright (S/N ≥ 20), unsaturated, isolated Gaia stars is applied to all Gaia positions | `fitGaiaOffset` (on) |

## 4. Outer pass

One full fit of the cutout with the PSF and background held fixed.  Repeated (steps 4–6) until
the source list and the PSF stop changing.

### 4a. Inner loop: find and fit sources

`runInnerAdaptive`

**Why.**  Faint stars only become detectable once the bright ones around them are modelled and
subtracted; so the pipeline detects, fits and subtracts in rounds, going deeper each round,
until what is left looks like noise.

**Warm start.**  The current sources (the Gaia starting positions in pass 1, the previous pass's
sources afterwards) are fitted twice: once with the pixel variance, once with the effective
variance computed from the first model.

Then each iteration:

1. **Detect** peaks in the residual (data − model) above the current threshold (standard LSST
   source detection).  The threshold starts at `gaiaThresholdStart` = 5σ when the fit started
   from Gaia (8σ without Gaia) and at the floor of 3σ in later passes.
2. **Filter the candidates.**  Dropped: peaks within `rejectFwhm` = 0.5 FWHM of a bright star
   (S/N > 100; its core residual), on masked pixels, within 0.5 FWHM of the cutout edge, within
   the merge distance (1 PSF σ) of an existing source, in a saturated core that already has its
   source, and at positions rejected as fakes earlier in this pass.  Close candidates are merged;
   each is centred with a windowed centroid.
3. **Joint fit.**  All sources' fluxes are fitted together in one non-negative least-squares
   solve (weighted by the effective variance), so overlapping stars share the light correctly
   and no flux can go negative.  Each source is the PSF stamp at its position (rendered by the
   fast C++ kernels); faint sources get smaller stamps.  Extended sources use the PSF broadened
   by their size.
4. **Bright-star correction terms** (in every model, not just at the end): every star with
   S/N ≥ `brightCorrSigma` = 400, and every saturated star, gets extra terms fitted to its
   residual within 4 FWHM: flux, position shift, size and ellipticity (PSF derivatives), radial
   rings with angular modes up to m = 4 (wing and halo structure), and narrow core terms (a
   central spike and thin rings at 0–4 px, possibly off-centre with modes up to m = 2) because
   bright stars' cores are sharper than the PSF.  These terms are part of the star's light.
   With `brightCorrFlux` = `"total"` (the default) all the light of the correction image is added
   to `psfFlux` (the rings and core terms carry light too, and the aperture flux always includes
   it); `"psf"` adds only the PSF-shaped flux term (the original behaviour, which leaves
   apMag − psfMag offset for corrected stars).  `"shared"` is `"total"`, but where corrected stars
   overlap, `shareCorrections` pools their correction light and gives each pixel's sum to the
   stars in proportion to their PSF models there (it made no measurable difference on LSSTCam).
   A star whose own core is saturated (SAT pixels within max(2 px, 1 FWHM), `bcNSatCore`) always
   uses `"psf"`: its terms are constrained only around the masked core, so their total light is an
   extrapolation.  (Counting SAT pixels anywhere within the terms' 4 FWHM instead also caught
   faint stars next to a saturated one, and left their shape-term light out of `psfFlux`: on
   LSSTCam that made 2–8 % of the corrected stars miss apMag − psfMag by more than 0.1 mag.)
   Saturated stars without a Gaia position get their position from the
   unsaturated wings.
5. **Refine centroids.**  Gauss–Newton position steps from the PSF derivatives.  First
   iteration: all sources, up to 3 rounds with step caps 1.5, 0.8, 0.4 px; later: only the new
   sources and their neighbours (within 2 FWHM), one step capped at 0.5 px.  Faint sources
   (flux < 50), extended ones and ones with a brighter neighbour within 1 FWHM stay put.  **Gaia
   sources may move at most `gaiaMaxDriftPx` = 1.5 px from their Gaia position.**
6. **Prune and merge.**  Each source's flux S/N is computed; sources below `minSnr` = 3 are
   dropped, with stricter limits near bright stars (S/N ≥ 15 within 2 FWHM of a star with
   S/N > 100: their light is easily confused with the bright star's wing) and in saturated-star
   zones (S/N ≥ 10).  Two sources closer than `pruneSepSigma` = 1 PSF σ are merged into the
   brighter (flux-weighted position).  Sources outside the box (+ 1.5 FWHM for Gaia sources)
   are dropped, and each saturated core keeps one source (the brightest Gaia star there, else
   the one nearest the core centre; never chosen by flux, which is degenerate when the centre
   is masked).  **Gaia sources are never pruned** (`protectGaia`); another source merging with
   one is absorbed into it.
7. **Eliminate weak sources.**  Backward elimination on the "honest" flux S/N (computed with the
   empirically measured noise): the weakest other sources below `minSnr` are removed a few at a
   time (all at once if below half of it), refitting in between, so each removal is judged with
   its neighbours' light re-shared.
8. **Shape cut** (from pass 2 on, other sources only): see
   [galaxies, mechanism a](#4b-clean-up-at-the-end-of-the-pass) below.  Sources that are too
   narrow, fit badly, or sit on a much brighter neighbour's light are removed; sources that are
   only too broad become small galaxies.
9. **Residual check.**  A PSF-matched-filter S/N map of the residual is made (calibrated on the
   data, so its noise is truly 1).  Only a "clean region" counts: away from the edge, from bright
   stars (a radius that grows with their brightness), from saturated zones, masked pixels and
   existing sources.  Real missing sources only make **positive** peaks; noise makes positive
   and negative ones equally.  So the **excess** = (number of positive peaks) − (number of
   negative peaks) above the target S/N (`minSnr` = 3) estimates how many sources are still
   missing.  Sources are "missing" if the excess is ≥ 2√(N₊ + N₋) (`zSig` = 2) and ≥ 3
   (`minExcess`).
10. **Decide what to do next:**

| Situation | Action |
| --- | --- |
| Still finding many sources (added ≥ 3 or ≥ 2 % of N) and not at the floor | Keep the threshold (more may appear at this level once these are subtracted) |
| Not at the floor | Lower the threshold by 1σ (`innerKwargs` step), down to the 3σ floor |
| At the floor and still adding | Continue (up to `patience` = 2 iterations without progress) |
| At the floor, sources missing | Go deeper: the lowest threshold where the false fraction (N₋ + 1)/N₊ ≤ `fdr` = 0.25, but not below 3σ; if none, stop ("false-positive limit") |
| Residual clean, or no progress | **Stop** |

At most `maxInner` iterations (15 in the examples).  The log prints each decision (`crowd.report(run)` lists them per pass).

**See it:** `crowd.showRounds(run, level="inner", outer=k)`.

### 4b. Clean-up at the end of the pass

Run once the inner loop has stopped, in this order.

**Halo check** (`dropHaloMimics`).  *Why:* a bright star's PSF mismatch (rings, spikes, lobes)
leaves structured residual that detection turns into faint fake sources around it.  For every
other source within 4 FWHM of a star ≥ 5× brighter with S/N ≥ 300, its PSF-weighted flux is
compared with the residual at 7 control positions at the same distance from the bright star,
rotated in 45° steps.  A real star is brighter than its controls; a pattern repeats.  Verdict
"doubtful" (significance < 3, or similar flux at ≥ 3 control angles, `haloSimilarMin`) →
removed, **and blocked from re-detection for the rest of the run**.

**Ring check** (`dropRingMimics`).  For faint other sources (< 5 % of the bright star's flux)
within 4 FWHM of a star with S/N ≥ 150: the source must stand out at S/N ≥ 5 from the residual's
wing level at its distance from the star (azimuthal median plus angular modes up to m = 4) **and**
from the same spot rotated by 90°, 180° and 270° (four-fold diffraction structure).  Otherwise it
is a fake absorbing the star's wing excess: removed and blocked.

**Position polish** (`finalPolish`).  *Why:* positions refined early go stale when neighbours
are added or removed later, leaving dipoles.  All positions are re-optimised together
(Gauss–Newton, steps ≤ 0.3 px, up to 4 rounds, Gaia drift limit kept) and kept only while the
total χ² drops.

**Unresolved pairs: the split test** (`splitTest`).  *Why:* two stars closer than about 1 FWHM
are often detected as one; the single source sits between them and leaves a dipole that the fit
cannot remove.

1. Hosts: point sources with S/N **20–100** (fainter ones cannot show a significant companion;
   brighter ones are handled by the correction terms).
2. The matched-filter S/N map of the residual must peak at **≥ 5σ** at **0.5–1.5 FWHM** from the
   host (closer cannot be told from the host's own position error; farther is found by normal
   detection), with no source already within 0.7 FWHM of the peak.
3. A trial source is put there and everything is refitted jointly (host and companion share the
   flux and both move).
4. Kept if **χ² within 2 FWHM drops by ≥ 25** (`splitDchi2`, roughly a 5σ improvement for the
   3 extra numbers x, y, flux) **and** its own flux S/N ≥ 3; then positions are polished again.

**Galaxies: two separate mechanisms.**

*a) Too broad: the shape cut* (inside the inner loop, from pass 2, other sources only;
`keepExtended`).  Each source is fitted with the PSF scaled in width; it fails if

- **width:** the best scale is outside **0.7–1.5** and the width change improves χ² by **> 12**;
- **fit:** reduced χ² > 3;
- **contrast:** its peak is less than its neighbours' model light at its position;

(sources with S/N ≥ 20 are trusted and skip these tests).  A source that fails **only** because
it is too **broad** is a small galaxy: kept and refitted as the PSF convolved with a round
Gaussian of size σ_ext = σ_PSF √(scale² − 1) (`extended = True`).  Other failures are artefacts:
removed (the worst 25 % at a time, refitting in between).

*b) Badly fitted, possibly elongated: the elliptical test* (`ellipTest`).  *Why:* an elongated
galaxy is often fitted as 2–3 points in a line, or one point with a dipole / quadrupole residual.

1. Candidates: point sources with S/N **15–100** and a poor local fit, mean (residual/σ)² ≥
   **1.3** within 2 FWHM (σ includes the 3 % `sysFrac`).
2. Group: the candidate plus the other point sources within **1.5 FWHM**; **at most one Gaia
   star** (two Gaia stars are never merged).
3. Using only the group's own light within 3 FWHM, four models are fitted: **"one"** (one
   extended source replaces the whole group) and, if there is a Gaia star, **"star+gal"** (it
   stays a point, one extended source replaces the others), each with a Gaussian and an
   exponential elliptical profile (size, axis ratio, angle) convolved with the PSF.
4. A model must beat the point sources by **Δχ² ≥ 10 + 5 × (extra fitted numbers)** (a point
   has 3: x, y, flux; an ellipse 6): replacing 2–3 points with one ellipse needs 10, turning a
   lone point into an ellipse needs 25.  Also all fluxes > 0, size ≥ 0.3 σ_PSF, axis ratio ≥ 0.15.
5. The best model by penalised χ² is kept: the extended source takes the Gaia star's identity if
   there is one (whose drift limit is lifted: a galaxy's Gaia centroid is unreliable), the
   replaced points are removed, and everything is refitted.

**See it:** `crowd.comparePasses(run, a, b)` lists sources lost or gained between passes and why.

### 4c. Noise and PSF-error check

Once per pass, after the clean-up.

**Why.**  A residual can be non-zero for two reasons that need opposite fixes:

| | Photon noise | PSF model error |
| --- | --- | --- |
| grows with the model flux m as | √m (variance ∝ m) | m (variance ∝ m²) |
| spatial pattern | random from pixel to pixel | coherent: rings, dipoles, a sharper core |
| correct response | correct the variance (weights) | improve the model; do not count it as missing sources |

If the variance underestimates the noise near bright stars, the fit over-weights those pixels,
S/N values are too high, and the residual check reads noise as missing sources around bright
stars.  If the PSF is slightly wrong, a 1 % error on a bright star is far above its photon noise
and every bright star looks "bad" in residual/σ even though the fit is as good as the PSF allows.

**a) Missing photon noise** (`autoPoisson`).  In principle the variance plane includes the
stars' photon noise; processing can still make it too small near bright stars, so the pipeline
tests rather than assumes:

1. In bright-star disks (within 3 FWHM of stars with S/N ≥ 300), σ_z = robust spread of
   residual/σ (1 = the variance plane is right).
2. Pixel-to-pixel differences of the residual (÷ √2), binned by model flux, measure the
   random part only (differencing removes smooth, coherent structure); per bin
   ratio = scatter² / variance.
3. share = (ratio − 1) / (σ_z² − 1) at the brightest bin: how much of the disks' excess is
   pixel-scale noise.
4. If share ≥ 50 %, ratio > 1.15 and the fitted k > 0: from now on the variance gets `k × model`
   added (k = extra variance per unit model flux, from the two brightest bins), in the fit
   weights, S/N values, the residual check and the `sigma="effective"` plots.  Otherwise the
   variance is left alone and the excess is model structure (see `showBrightStarStack`).

**b) PSF model error ε** (`modelErrMeasure`).

1. Pixels within 2.5 FWHM of point sources with S/N ≥ 50, ≥ 3 FWHM from saturated pixels.
2. Model flux from 5× the noise to the maximum in 12 logarithmic bins (≥ 30 px each); per bin the
   robust variance of residual/σ.
3. Fit `Var(residual/σ) = 1 + ε² · model² / variance` (variance includes k × model, so photon
   noise is already accounted for and the model² term is the PSF error).
4. ε is kept if significant at 2σ, else 0 ("PSF model error: ε = 0.8 % of the model per pixel").
5. Used by the residual/σ plots (`sigma="model"`, the default): residual / sqrt(variance +
   (ε·model)² + k·model), so what stands out is real problems, not every bright star.  The fit
   keeps `sysFrac` = 3 % unless `fitSysFromData=True`.  ε is also a one-number quality
   measure of the PSF.

## 5. Convergence test

After each pass the pipeline stops when **all** of these hold:

- at least `minOuter` = 2 passes (pass 2 is the first with a refined PSF and the shape cut);
- the number of sources changed by < 1 % since the previous pass (`outerGrowthTol`);
- the PSF changed by < 1 % going into this pass (`psfTol`; relative L2 change of the kernel);

or when `maxOuter` passes are done (3 in the examples), or no sources are left.  The log says
which ("outer loop converged: residual clean, sources and PSF stable").

## 6. Refit for the next pass

**Background** (`bgMode="plane"`).  *Why:* the background under a crowded field is hard to
measure while the stars are unknown; once they are modelled, their light can be masked and the
true sky measured.  The raw cutout is masked where this pass's model exceeds 4× the noise (grown
by 1 px) and within 6 FWHM of saturated pixels (`bgSatMaskFwhm`; their halos), then a tilted
plane (a + b x + c y) is fitted to the remaining pixels with 3σ clipping and subtracted.  A plane
because the visit image is already background-subtracted: only a small residual sky is left, and
a flexible surface (`bgMode="spline"`) can swing by hundreds of counts in a mostly masked corner
of a small cutout.

**PSF update: PIFF** (`refitPsf="piff"`, the only refit).  *Why:* the visit PSF is an average
over the detector; the stars in the cutout tell what the PSF is here.  On LSSTCam detector 144 the
visit PSF is wrong in the corners (residual on the stars -0.15 sigma, ring residuals around bright
stars); the PIFF refit removes both and lets the fit find ~35 % more sources there.  It also beat
the residual-stack refit used before (bottom-right scatter 1.12 vs 1.30), which was removed.

1. **Clean stars:** up to 25 (`psfStackN`) point sources with S/N ≥ 50, no saturated pixel
   within 3 FWHM, no neighbour brighter than 10 % of them within 2.5 FWHM, not near a removed
   halo / ring fake, away from the edge.
2. **Neighbour-subtracted image:** every other source's model is subtracted (`psfStarImage`), so
   each clean star stands alone.
3. **PIFF** (`lsst.meas.extensions.piff`): each star becomes a PSF candidate at its fitted
   position, with a circular footprint and peak (the stack's candidate code needs them), and
   `PiffPsfDeterminerTask` fits the model (model `piffStampSize` = 25 px on 27 px star stamps:
   with stamps exactly as large as the model, PIFF's own size check rejected every star on one
   side of det 144 by a rounding error; constant over the
   cutout: `piffSpatialOrder` = 0; the fast preset uses 40 stars).  On det 144 this gave the same
   residuals as 80 stars and a linear variation, in half the time.  If PIFF fails, the stars'
   mask planes, weights and fluxes are printed (`_piffFailureReport`).
4. **Wings from the stars** (`wingsFromStars`) or the Moffat extension (`psfWingSize`), then the
   regularisation, and the change is measured for the convergence test.

With fewer than `piffMinStars` = 10 clean stars, or if PIFF fails, the pass's PSF is kept.

**Sky from the neighbouring detectors** (`skyExtendPx`, off by default; whole-detector runs).
At a detector edge the sky mesh has data on one side only and extrapolates.  With
`skyExtendPx` = 30, `fitTiles` finds the neighbouring detectors from the Butler's visit-detector
regions, reads from each only the strip that maps within 30 px of this detector's edge, maps
every pixel through both WCSs onto this detector's pixel grid and puts it on its flux scale
through the two photometric calibrations (`skyExtension`, `buildSkyExtension`; bad pixels and
star cores dropped, pixels landing on the same grid pixel averaged).  The edge tiles then fit
their sky mesh over the tile plus that border and keep the part over the tile; the border never
enters the star fit.  A border cell is only partly covered (the gap between detectors), so each
cell's level is moved from its pixels' centroid to the cell centre along the mesh's gradient.  The
run prints, per side, the median of the border against this detector's own pixels just inside:
each detector's background was subtracted on its own, and an offset there is carried into the
edge tiles' sky.  On synthetic edge tiles the border helps most where the tile's own edge pixels
are masked (a steep dip: edge error +6.3 -> -2.2 counts, rms 2.4 -> 1.3), helps a little on smooth
skies, and can overshoot on a steep dip whose edge pixels are all usable (+0.9 -> -1.7).

**Bleed-trail wings** (`trailWingPx`).  Saturated stars' bleed trails are masked (SAT, and INTRP
where the processing interpolated over them), but charge also spreads into the columns beside the
mask; fitted as stars or halo, it leaves dark-and-light streaks along the trail.  Every long, thin
masked region is treated as a trail: beside it, the median of the data along the trail at 1, 2, ...
px from its edge is compared with a reference band further out, and the trail is widened by the
offsets that are significantly brighter (up to 10 px per side; stars on the trail hardly move the
medians).  Beyond each end, row by row, the trail's columns are compared with sky on both sides
and the mask is extended while they stay significantly brighter (up to 60 px): the bleed
continues past the saturated pixels.  A bright star sitting right at a trail's end can extend it
by a few rows.  Round saturated cores are left to `satGrowPx`.

**Sources on masked pixels** (`minPsfCoverage`).  A source with less than half of its PSF stamp's
light on usable pixels (centred on a masked detector edge, a trail or a bad column) has a flux and
correction terms constrained by a few pixels and makes nonsense of the model around it; it is
dropped at every prune.  Sources within 2 FWHM of saturated pixels are exempt (their cores are
masked by design).

**Grid of local PSFs** (`detectorPsf`, whole-detector runs).  Refitting the PSF in every tile
costs a second pass per tile.  Instead, about 25 tiles spread over the detector out to its edges
and corners (`sampleTiles`, `detectorPsfTiles`: a grid from the first to the last tile centre)
are fitted the full way first, in parallel: a pass, their own PIFF PSF, another pass; they are
final.  A sampled PSF unlike the others (half-maximum FWHM more than 1.5 x the samples' median, or
its flux within 2 FWHM more than 15 points below theirs: `gridPsfOutliers`) is left out of the grid
and reported.  Their PIFF models (before the wing extension) are interpolated to every other tile's
centre (`gridPsfs`: inverse-distance-squared mean of the `detectorPsfNeighbours` = 4 nearest),
and each other tile starts from that PSF.  After its first pass it checks it
(`psfFitQuality`, `psfRefitMaxChi2`): the joint-fit residual (without the bright-star terms)
around its stars with S/N >= 50, each box's edge level subtracted and divided by the star's flux,
is stacked; the chi2 of the stack's core against its star-to-star error is about 1 when the PSF is
right (noise and neighbours average away; on synthetic fields 0.7-1.5 even with many unmodelled
faint stars) and 20 or more when it is 1 % too wide.  Above `detectorPsfMaxChi2` = 5 the tile
refits PIFF on its own stars and runs a second pass from the first pass's sources, as the per-tile
method does; the second pass is kept only if its stars fit better (else the first pass is).  A single PIFF fit over the whole detector with a quadratic variation was tried
first: on det 144 it took 83 s on one CPU and 51 of 121 tiles failed the check, so the PSF varies
there on scales a quadratic cannot follow.  Nothing depends on where a detector is crowded: a tile
pays for a second pass only where the local PSF does not do.

Off by default (they did not help on the test data): a median-stack core correction
(`psfCoreMedian`) and a brightness-dependent PSF (`bfTerm`).

## 7. Outputs: photometry and the Gaia comparison

`run.photometry` (made at the end of every cutout fit; saved as `photometry.fits` with
`outDir`).  Columns and units: [catalog_columns.md](catalog_columns.md).

- **PSF flux** = the joint fit's flux (the PSF is normalised to unit total, so the amplitude is
  the total flux), plus the bright-star correction terms' flux.
- **PSF flux error** from the joint fit's Fisher matrix, inverted per group of overlapping
  sources, so blended sources get larger, honest errors.  It uses the effective variance, so it
  includes the 3 % model allowance (`photErrSysFrac` ≥ 0: the pixel variance plus one floor per
  star instead; the fit's error is always kept as `psfFluxErrFit`).
- **Aperture flux:** on the image with every *other* source's model subtracted, in a circle of
  1.5 FWHM, divided by the PSF's curve of growth at that radius (aperture correction) to give a
  total flux; `apCoverage` is the unmasked fraction of the aperture.  With `apLocalBg` (on) the
  local background of the fit residual (median in an annulus of 3–5 FWHM: unresolved faint stars,
  sky errors) is subtracted first (`apBg`).  `ap − PSF` ≈ 0 for well-fitted point sources.
- **Magnitudes:** AB, with the exposure's PhotoCalib zero point (31.4 for nJy images).
- **Gaia comparison:** each source is linked to the Gaia star it started from, or matched to
  the nearest unclaimed Gaia star within 1 px; position offsets (px and mas, fitted − Gaia) and
  `psfMag − G`, with the median offset of bright point sources removed in `gaiaDmagRel`
  (G is much broader than an LSST band, so a constant offset and a colour term are expected).

## 8. Whole detector

`fitTiles` → `stitchTiles` → `plotDetector`

**Why.**  A joint fit of a whole 4k × 4k detector at once is too big; tiles that overlap by a
margin give the same result as long as every source is fitted together with its neighbours.

1. The detector is divided into 400 px tiles whose interiors cover it exactly once.
2. Each tile is fitted (steps 1–7) on its interior grown by 30 px, so sources near a tile edge
   are fitted with their neighbours from the next tile.  Each tile writes `tile_<name>.fits`
   (images over its fit box and its catalogue).  A Slurm array shares the tiles between tasks;
   finished tiles are skipped on a restart, and a failing tile does not stop the others.
3. `stitchTiles` copies each tile's interior into `detector_mosaic.fits` and merges the
   catalogues, keeping each source once: in the tile whose interior contains it (half-open
   boundaries, column `owned`).  It then warns about tiles that stand out (`tileWarnings`): a PSF
   FWHM more than 1.5 x the tiles' median, or point sources at S/N 30-300 whose `psfMagErr` is
   more than 1.5 x the detector's median at their magnitude.

## Summary of the decision rules

| Decision | Rule (default) | Option |
| --- | --- | --- |
| First detection threshold | 5σ starting from Gaia, 8σ without; 3σ floor | `gaiaThresholdStart`, `innerKwargs` |
| Keep a source | flux S/N ≥ 3; ≥ 15 near a bright star, ≥ 10 in a saturated zone; Gaia sources always kept | `minSnr`, `nearBrightSnr`, `satZoneSnr`, `protectGaia` |
| Merge two sources | closer than 1 PSF σ | `pruneSepSigma` |
| Gaia source position | at most 1.5 px from Gaia | `gaiaMaxDriftPx` |
| Sources missing in the residual | excess N₊ − N₋ ≥ 2√(N₊+N₋) and ≥ 3 | `zSig`, `minExcess` |
| Go deeper | false fraction (N₋+1)/N₊ ≤ 0.25 | `fdr` |
| Bright-star correction terms | S/N ≥ 400 or saturated | `brightCorrSigma` |
| Halo fake | significance < 3 or similar at ≥ 3 of 7 control angles | `haloSimilarMin` |
| Ring fake | not ≥ 5σ above the ring level and its 90°-rotated copies | `ringSnr` |
| Split a pair | host S/N 20–100, residual peak ≥ 5σ at 0.5–1.5 FWHM, Δχ² ≥ 25 | `splitMinSnr`, `splitPeakSnr`, `splitDchi2` |
| Small galaxy (shape cut) | only too broad: width scale > 1.5 with Δχ² > 12 | `shapeKwargs`, `keepExtended` |
| Elliptical galaxy | S/N 15–100, χ²/px ≥ 1.3, Δχ² ≥ 10 + 5 × extra parameters | `ellipMinSnr`, `ellipChi2Min`, `ellipDchi2` |
| Add photon noise | ≥ 50 % of the bright-disk excess is pixel-scale, ratio > 1.15 | `autoPoisson` |
| PSF error ε | significant at 2σ | `modelErrMeasure` |
| Accept a PSF update | held-out χ² improves by ≥ 0.5 % | `psfCvMinGain` |
| Converged | ≥ 2 passes, sources and PSF changed < 1 % | `minOuter`, `outerGrowthTol`, `psfTol` |

The thresholds are empirical, tuned on the test cutouts; all are configuration options.

# meas_crowd: output catalogue

What each column of the source catalogue means and its units.  The pipeline itself is described
in [pipeline_guide.md](pipeline_guide.md).

- [Which file is which](#which-file-is-which)
- [Conventions](#conventions)
- [Photometry catalogue](#photometry-catalogue)
    - [Measurement columns](#measurement-columns)
    - [Gaia comparison columns](#gaia-comparison-columns)
- [Whole-detector columns](#whole-detector-columns)
- [Header keywords (table metadata)](#header-keywords-table-metadata)
- [The run catalogue (`catalog.fits` from `saveRun`)](#the-run-catalogue-catalogfits-from-saverun)
- [Selecting a clean sample](#selecting-a-clean-sample)

## Which file is which

| Catalogue | Made by | Where | Columns |
| --- | --- | --- | --- |
| Photometry catalogue (the main output) | automatically at the end of every cutout fit (`runSessionGaia`, `runCutoutGaia`); again on demand with `crowd.measurePhotometry(run)` | `run.photometry` in memory; **saved** as `<outDir>/visit<V>_det<D>/<cutout>/photometry.fits` and `photometry.csv` when `runSessionGaia` has an `outDir` (or by `saveRun` / `writePhotometry`) | [measurement](#measurement-columns) + [Gaia comparison](#gaia-comparison-columns) |
| Tile catalogue | `fitTiles` | `CATALOG` extension of each `tile_<name>.fits` | the photometry catalogue + [whole-detector](#whole-detector-columns) |
| Detector catalogue | `stitchTiles` | `detector_catalog.fits` | the tile catalogues merged, each source once (`owned` rows only) |
| Run catalogue | `runSessionGaia(..., outDir=...)` / `saveRun` | `<outDir>/visit<V>_det<D>/<cutout>/catalog.fits` and `.csv` | [a smaller, older set](#the-run-catalogue-catalogfits-from-saverun) |

One row is one fitted source.  `id` is the source's index in the final fit: the same number as
`#j` on the source pages (`showLinkedSourcePages`) and in `comparePasses`.

## Conventions

- **Pixel positions** (`x`, `y`, `gaiaX`, `gaiaY`) are detector coordinates in the LSST
  convention: the same frame as the `visit_image` (not relative to the cutout), with integer
  values at pixel **centres** (the pixel `(1000, 2000)` spans 999.5–1000.5, 1999.5–2000.5).
- **Sky positions** (`ra`, `dec`, `gaiaRa`, `gaiaDec`) are ICRS degrees.  The fitted ones are
  converted from `x`, `y` with the visit's WCS; Gaia's are at the **visit epoch** (proper motions
  applied).
- **Fluxes** are in the **image's units**.  LSST `visit_image`s are calibrated to **nJy**, so
  `psfFlux` etc. are in nJy for normal runs.  `meta["zeroPoint"]` (header `ZP`) converts them:
  `mag = ZP − 2.5 log10(flux)`; ZP = 31.4 for nJy.
- **Magnitudes** are **AB**.  Gaia G is not: see [Gaia comparison columns](#gaia-comparison-columns).
- Missing values are `NaN` (floats), `-1` (integer ids / indices) or `""` (strings).
- Differences are always **fitted − Gaia**.

## Photometry catalogue

One table holds both the measurements and the comparison with Gaia.  The Gaia columns are
included whenever the run started from Gaia positions (the run keeps its Gaia table as `run.gaia`, and
`measurePhotometry` uses it by default); `measurePhotometry(run, gaia=False)` leaves them out.

### Measurement columns

Columns written by `measurePhotometry`, in order.  `ra`, `dec` are present only when the
exposure has a WCS (always for a `visit_image`).

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `id` | int | – | Source index in the final fit (0 … N−1) |
| `x`, `y` | float | px | Fitted centre, detector coordinates (see [Conventions](#conventions)) |
| `ra`, `dec` | float | deg | Sky position of the fitted centre (ICRS, from the visit WCS) |
| `gaia` | bool | – | The source **started from a Gaia position** (and kept that link through the fit) |
| `gaiaIndex` | int | – | Row of that Gaia star in `session.gaia` (−1 = did not start from Gaia) |
| `gaiaG` | float | mag | Gaia G of the matched star (sources started from Gaia, and position matches) |
| `extended` | bool | – | Fitted as an extended source (PSF broadened by a Gaussian, or the elliptical galaxy model) |
| `inInterior` | bool | – | Centre lies inside the requested box (False = in the `pad` margin; fitted only so edge stars have their neighbours) |
| `psfFlux` | float | image units (nJy) | Total flux from the joint PSF fit (the PSF is normalised to unit sum, so the amplitude is the total flux).  For bright stars it includes the flux of their per-star correction terms |
| `psfFluxErr` | float | image units (nJy) | 1σ error of `psfFlux` from the joint fit's Fisher matrix, inverted per group of overlapping sources, so blended sources get larger, honest errors (fit weights: pixel variance + (0.03 × model)²).  With `photErrSysFrac` ≥ 0: the Fisher error with the pixel variance alone, plus `photErrSysFrac` × flux in quadrature |
| `psfFluxErrFit` | float | image units (nJy) | The fit-weighted Fisher error (the default `psfFluxErr`), kept whatever `photErrSysFrac` is |
| `psfSnr` | float | – | `psfFlux / psfFluxErr` |
| `psfMag` | float | mag (AB) | `ZP − 2.5 log10(psfFlux)`; NaN for flux ≤ 0 |
| `psfMagErr` | float | mag | `1.0857 × psfFluxErr / psfFlux`; the error to use, as in the LSST pipeline (from the variance plane only; saturated stars are flagged, not given a larger error) |
| `apFlux` | float | image units (nJy) | Aperture flux on the image with all **other** sources' models subtracted, in a circle of radius `APRAD` (1.5 FWHM), corrected to total with the PSF's curve of growth (`APCORR`).  With `apLocalBg` (default) the local background of the fit residual (`apBg` × the usable aperture area) is subtracted first |
| `apFluxErr` | float | image units (nJy) | 1σ error of `apFlux` from the variance plane (aperture-corrected) |
| `apCoverage` | float | 0–1 | Fraction of the aperture area on good (unmasked, finite) pixels; < 1 near masks and edges, where `apFlux` is less reliable |
| `apCorr` | float | – | Aperture correction used for this source (`apFlux` = aperture sum / `apCorr`): the PSF's (`APCORR`) for most sources; for a star with bright-star correction terms, the PSF's times `starApertureCorrection` (its own profile, PSF + correction, out to the correction radius), since its light outside the aperture differs from the PSF's |
| `apResidFrac` | float | – | The fit residual inside the aperture as a fraction of the source's model there: (data − model) / model, neighbours subtracted.  `apMinusPsf` of a well-fitted source follows it closely (≈ −1.0857 × `apResidFrac`); NaN without model light in the aperture |
| `apBg` | float | image units per pixel | Local background subtracted from the aperture (`apLocalBg`): median of the fit residual (data − every model) in an annulus of `apBgFwhm` = 3–5 FWHM: light of unresolved faint stars and sky errors.  0 when off or with fewer than 20 usable pixels |
| `brightCorr` | bool | – | The source has bright-star correction terms (`brightCorrSigma`) |
| `bcFluxFrac` | float | – | Bright-star terms: the correction image's flux as a fraction of `psfFlux` (counted in `psfFlux` with `brightCorrFlux` = "total"); NaN without terms |
| `bcShapeFrac` | float | – | The part of `bcFluxFrac` not in the PSF-shaped term (rings, core and shift terms) |
| `bcApFrac` | float | – | Fraction of the correction image's flux inside the aperture (the rest is what `apCorr` restores) |
| `bcChi2Before`, `bcChi2After` | float | – | Mean squared normalised residual in the terms' fit region before and after the terms |
| `bcNSat` | int | – | Saturated pixels within the terms' radius (a saturated neighbour counts) |
| `bcNSatCore` | int | – | Saturated pixels within max(2 px, 1 FWHM) of the star. Only stars with `bcNSatCore` > 0 are treated as saturated: their `psfFlux` keeps just the PSF-shaped flux term |
| `apMag`, `apMagErr` | float | mag (AB), mag | Magnitude of `apFlux` and its error |
| `apMinusPsf` | float | mag | `apMag − psfMag`; ≈ 0 for well-fitted point sources, < 0 for extended sources or a PSF that is too narrow |

### Gaia comparison columns

Part of the photometry catalogue, after the measurement columns (made by `compareWithGaia`,
which `measurePhotometry` calls; `crowd.compareWithGaia(phot, gaia)` adds them to a table
made without them).
A source is matched to the Gaia star whose position it started from; any other source is matched
to the nearest Gaia star within `gaiaMatchPx` (default 1 px) that no other source has claimed.

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `gaiaMatch` | bool | – | The source has a Gaia counterpart |
| `gaiaMatchType` | str | – | `"linked"` (started from this Gaia star's position), `"position"` (nearest Gaia star within the radius) or `""` |
| `gaiaSourceId` | int | – | Gaia DR3 `source_id` (−1 = no match) |
| `gaiaRa`, `gaiaDec` | float | deg | Gaia position at the visit epoch (ICRS) |
| `gaiaX`, `gaiaY` | float | px | Gaia position on the detector, through the visit WCS |
| `gaiaDx`, `gaiaDy` | float | px | `x − gaiaX`, `y − gaiaY` |
| `gaiaDra` | float | mas | `(ra − gaiaRa) × cos(gaiaDec)`: offset along RA, on the sky |
| `gaiaDdec` | float | mas | `dec − gaiaDec` |
| `gaiaSep` | float | mas | Total separation, `sqrt(gaiaDra² + gaiaDdec²)` |
| `gaiaG` | float | mag | Gaia G of the counterpart (see the note on systems below) |
| `gaiaBpRp` | float | mag | Gaia BP − RP colour (NaN if the Gaia catalogue has no BP / RP, e.g. an older cache) |
| `gaiaDmag` | float | mag | `psfMag − gaiaG` |
| `gaiaDmagRel` | float | mag | `gaiaDmag − GAIAOFF`: the difference with the median offset removed (≈ 0 for most stars; what remains is noise, the colour term and real errors) |
| `gaiaFlux` | float | image units (nJy) | Flux predicted from Gaia: `10^(−0.4 (gaiaG + GAIAOFF − ZP))` |
| `gaiaFluxRatio` | float | – | `psfFlux / gaiaFlux` (≈ 1; > 1 = brighter than Gaia predicts) |

Notes:

- **Why an offset.**  Gaia G is a very broad band (≈ 330–1050 nm); an LSST band is much
  narrower, so `psfMag − G` differs from star to star with colour, and between filters by a
  constant.  `GAIAOFF` is the 3σ-clipped median of `gaiaDmag` over matched point sources with
  `psfSnr ≥ 50`.  The colour term is left in `gaiaDmagRel`; fit it against `gaiaBpRp` if
  needed (`plotGaiaComparison` shows it).
- **G magnitude system.**  Gaia from the ESA archive (TAP) gives Gaia's own (Vega) G; Gaia from
  the Butler reference catalogue gives `−2.5 log10(flux) + 31.4` of the catalogue's G flux in
  nJy.  The header keyword `GAIASYS` says which.  The offset absorbs the difference.
- **Position offsets.**  A common offset of all stars is a WCS offset (the pipeline removes one
  from the Gaia starting positions before fitting, but the catalogue compares with Gaia as placed by the visit WCS);
  a pattern across the image is a WCS distortion; the scatter is the centroid noise.
- **Gaia stars without a source.**  `GAIAUNM` counts Gaia stars inside the fitted area that no
  source matched (too faint, masked, merged into a neighbour, or missing from the fit).

## Whole-detector columns

Added by `fitTiles` (tile catalogues) and kept in `detector_catalog.fits`.

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `owned` | bool | – | The centre lies in this tile's interior (half-open: a source exactly on a boundary belongs to one tile).  `stitchTiles` keeps only owned rows, so every source appears once |
| `tile` | str | – | Tile name, `x<x0>_y<y0>_<w>x<h>` (interior origin and size, px) |

Each tile is fitted on its own, so `GAIAOFF` and `gaiaDmagRel` are per tile; for detector-wide
work recompute the offset from `gaiaDmag` over the whole catalogue.

### Saturated-star correction columns

Added by `stitchTiles` to `detector_catalog.fits` only (not to the tile catalogues); see
`saturation.py`.  A saturated star (`bcNSatCore > 0`) is fitted from the pixels outside its
masked core, and its magnitude is wrong by an amount that depends on the radius where those
pixels start, because the PSF model's profile is wrong there (on detector 116 r the stars come out
0.2-0.8 mag too faint when their usable pixels start at 6-12 px, and too bright beyond the 25 px
kernel's edge).  `stitchTiles` measures that error against Gaia on the detector's own saturated
stars (after the colour term fitted to the faint ones) as a curve of the radius, and subtracts it.

Every threshold of the curve comes from the data (`correctionCurve`):

- each bin is widened until its median is known to 20 % of the error being corrected (from the
  stars' own scatter), so a detector with many saturated stars gets 0.5 px bins and one with few
  gets wider ones;
- where the stars are noisy, a bin that reaches its widest (3 times the width an average bin needs
  at this detector's density of stars) without that precision is kept with its larger error;
- the curve ends at a gap (too few stars for a bin within that width) or a jump (a step larger than 4 standard errors and
  2.5 times any other step the curve takes in the same direction, like the drop at 12 px on
  detector 116 r);
- no bin spans a cell whose stars disagree with it, so no bin straddles a jump;
- the colour term is fitted from 1 mag below this detector's saturation level (the faintest
  magnitude at which half the stars are saturated) over 2.5 mag, or more until it holds 100 stars
  (`SATFIT0`, `SATFIT1`); faint stars are avoided because their Gaia colours are noisy;
- it is applied if at least two bins qualify (there is no fixed minimum number of stars).

Saturated stars outside the curve's range (including those whose centre is not masked,
`satRadius` < 1 px) get the value of the curve's nearest end, are flagged in `satCorrExtrap`, and
carry a larger `psfMagCorrErr`.  Beyond a curve that ends at a jump, the last value is known to be
wrong: those stars are flagged but left uncorrected.  `crowdDetector.py stitch --no-sat-extrapolate`
leaves every star outside the range uncorrected.  The curve is a function of `satRadius` by default;
`--sat-predictor` makes it a function of another measure (`satPredictor`; compare them with
`examples/sat_predictor_compare.py`).  The curve is written to `saturation_correction.csv` in the run directory
(columns `radiusPx`, `deltaMag`, `errMag`, `nStars`, `rLo`, `rHi`).  Stitching an existing run again
adds or refreshes these columns without refitting.

Errors follow the LSST pipeline (`base_PsfFlux_instFluxErr`): `psfMagErr` comes from the
variance plane alone and is the error to use with `psfMagCorr`, for saturated stars too.  As in the
pipeline (`base_PixelFlags_flag_saturatedCenter`), saturated stars are marked by flags, not by a
larger error: `bcNSatCore` > 0, `satCorrApplied`, `satCorrExtrap`, `satNotOwn`; cut or down-weight
them as needed.  `psfMagCorrErr` is kept as an optional extra for users who want the correction's
scatter against Gaia in the error.

| Column | Type | Unit | Description |
| --- | --- | --- | --- |
| `satRadius` | float | px | Saturated stars: median over 32 directions of the distance to the first usable pixel of the fit's bad-pixel mask (so a bleed trail or a saturated neighbour in a few directions does not count); NaN for unsaturated stars |
| `satPredictor` | float | px or mag | What the curve is a function of (`SATPRED`): `radius` = `satRadius`; `radiusP25` = 25th percentile over directions; `areaRadius` = sqrt(area / π) of the whole masked area the star sits in (trails included); `psfMag` = the star's fitted magnitude.  NaN for unsaturated stars |
| `satCorr` | float | mag | Correction subtracted (0 where not applied) |
| `satCorrApplied` | bool | – | The correction was applied: saturated, inside the curve's range, or outside it by extrapolation (`satCorrExtrap`) |
| `satNotOwn` | bool | – | Saturated core pixels, but the star is over 0.5 mag fainter (corrected) than the detector's saturation level, so it cannot have saturated them: it sits on a bright neighbour's saturated area or trail.  Not corrected and not used for the calibration (`psfMagCorr = psfMag`, `psfMagCorrErr = psfMagErr`) |
| `satCorrExtrap` | bool | – | Saturated star outside the curve's range: corrected with the curve's nearest end (or not at all beyond a jump), error from the curve's spread.  Cut these for the cleanest bright end |
| `psfMagCorr` | float | mag (AB) | `psfMag − satCorr`: use it instead of `psfMag` for bright stars.  `psfMag` itself is kept as fitted |
| `psfMagCorrErr` | float | mag | Optional, not the LSST convention: an error for `psfMagCorr` that includes how well the correction is known: `psfMagErr` for stars the correction did not touch; for corrected saturated stars, `psfMagErr` plus, in quadrature, the scatter of the calibration stars around the curve at their corrected magnitude (a straight line through groups of them, so the errors form one smooth curve, growing further for stars brighter than every calibration star), beyond the scatter unsaturated stars show against Gaia (`SATFLOOR`); for `satCorrExtrap` stars, that plus, in quadrature, the curve's spread, or the size of its last value beyond a jump.  `psfMagErr` alone counts only the wings' photons, not how well the masked core's light is recovered (0.1–0.2 mag on LSSTCam, against 3–10 mmag).  Per-bin values in `saturation_correction.csv` (`scatterMag`), overall in `SATSCAT` |

## Header keywords (table metadata)

In memory these are `phot.meta[...]`; in the tile and detector FITS files the long names are
shortened to 8-character keywords.

| In memory | FITS keyword | Unit | Meaning |
| --- | --- | --- | --- |
| `zeroPoint` | `ZP` | mag | Zero point: `mag = ZP − 2.5 log10(flux)` |
| `zeroPointSource` | `ZPSRC` | – | Where it came from: `PhotoCalib`, `given`, or nJy assumed |
| `apertureRadiusPx` | `APRAD` | px | Aperture radius of `apFlux` |
| `apertureCorrection` | `APCORR` | – | Fraction of a point source's flux inside the aperture (`apFlux` is divided by it) |
| `fwhmPx` | `FWHM` | px | PSF FWHM at the cutout centre |
| `GAIAOFF` | `GAIAOFF` | mag | Median `psfMag − G` removed in `gaiaDmagRel` (absent from FITS headers when no star qualified) |
| `GAIANOFF` | `GAIANOFF` | – | Number of stars that set `GAIAOFF` |
| `GAIAUNM` | `GAIAUNM` | – | Gaia stars in the fitted area without a matched source |
| `GAIASYS` | `GAIASYS` | – | System of `gaiaG` (Vega from the Gaia archive, or AB from the reference catalogue) |
| `SATCORR` | `SATCORR` | – | `detector_catalog.fits`: `applied`, or `not applied: <reason>` |
| `SATNCAL` | `SATNCAL` | – | Saturated Gaia stars the correction curve was measured on |
| `SATNAPP` | `SATNAPP` | – | Saturated stars corrected inside the curve's range |
| `SATRMIN`, `SATRMAX` | same | px or mag | `satPredictor` range of the curve (only when applied) |
| `SATPRED` | `SATPRED` | – | What the curve is a function of (`satPredictor`) |
| `SATNXTR` | `SATNXTR` | – | Saturated stars outside the curve's range (`satCorrExtrap`) |
| `SATNOWN` | `SATNOWN` | – | Stars flagged in `satNotOwn` |
| `SATXERR` | `SATXERR` | mag | Overall scatter and the curve's spread in quadrature (a typical error of extrapolated stars) |
| `SATFIT0`, `SATFIT1` | same | mag | `psfMag` range the colour term of the correction was fitted on (only when applied) |

The tile files' primary header also has `X0`, `Y0` (fit-box origin), `IX0`, `IY0`, `IX1`, `IY1`
(interior, inclusive), `TILE`, `VISIT`, `DETECTOR` and `SECONDS` (fit time).

## The run catalogue (`catalog.fits` from `saveRun`)

`saveRun` (called by `runSessionGaia(..., outDir=...)`) also writes `run.catalog`, a smaller
table made during the fit, next to `photometry.fits`.  Prefer the photometry catalogue: it has
errors, aperture photometry and the Gaia comparison.

| Column | Unit | Description |
| --- | --- | --- |
| `id`, `x`, `y`, `ra`, `dec`, `inInterior`, `extended` | as above | as above |
| `xCutout`, `yCutout` | px | Position relative to the fitted cutout's lower-left pixel |
| `psfFlux_nJy` | nJy (image units) | Same as `psfFlux` |
| `magAB` | mag | `31.4 − 2.5 log10(psfFlux_nJy)` (assumes nJy) |
| `snr` | – | S/N of the fitted amplitude (from the joint fit) |
| `chi2Core` | – | Mean (residual/σ)² within 1.5 FWHM of the source |
| `nnPix` | px | Distance to the nearest other source |
| `edgePix` | px | Distance to the cutout edge |
| `groupSize` | – | Number of sources fitted jointly with it (overlapping group) |
| `fromGaia` | – | Same as `gaia` |
| `gaiaSourceId`, `gaiaG` | –, mag | The Gaia star the source started from |
| `gaiaDx`, `gaiaDy` | px | Fitted position minus the Gaia **starting** position after the pipeline's global offset correction (so not the same as the comparison columns above, which use Gaia as placed by the WCS) |
| `extSigmaPx` | px | Size of the Gaussian broadening of an extended source (0 = point source) |

## Selecting a clean sample

```python
import numpy as np
good = (phot["inInterior"] & ~phot["extended"] & (phot["psfSnr"] > 20)
        & (phot["apCoverage"] > 0.95) & (np.abs(phot["apMinusPsf"]) < 0.1))
stars = phot[good]
gaia_stars = stars[stars["gaiaMatch"]]          # with a Gaia counterpart
```

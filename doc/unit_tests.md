# meas_crowd: unit tests

Every unit test in `tests/`: what it checks, what it feeds in, and what it must get back to
pass.  How to run them and read the results is in the
[pipeline guide](pipeline_guide.md#unit-tests-running-them-and-checking-the-results).

The suite has **188 tests in 16 files**.  Without the Rubin stack 186 run and the 2 in
`test_fastStampsStack.py` are skipped; `testCxxEqualsNumpy` is also skipped if the C++ extension
was not built, and the `test_sparseSolver.py` solver tests if it was built without the
sparse solver.  `test_docstrings.py` checks that this page lists every test and that the
[function reference](function_reference.md) is up to date.

- [How the tests work](#how-the-tests-work)
- [test_fastKernels.py](#test_fastkernelspy): fast PSF stamps (C++ and NumPy)
- [test_fastStampsStack.py](#test_faststampsstackpy): fast stamps against the stack
- [test_sparseSolver.py](#test_sparsesolverpy): the sparse joint-fit solver (Eigen LSCG)
- [test_speedups.py](#test_speedupspy): the sped-up steps give the original answers
- [test_psfRefit.py](#test_psfrefitpy): the PIFF PSF refit's inputs
- [test_cxx.py](#test_cxxpy): loading the C++ extension, stale builds
- [test_photometry.py](#test_photometrypy): magnitudes, apertures, errors, Gaia comparison
- [test_pipelineFunctions.py](#test_pipelinefunctionspy): the pipeline's building blocks
- [test_diagnostics.py](#test_diagnosticspy): residual diagnostics and run-level plots
- [test_sourcePlots.py](#test_sourceplotspy): per-source cutouts
- [test_stagePlots.py](#test_stageplotspy): stage plots and pass-to-pass comparison
- [test_detector.py](#test_detectorpy): whole-detector tiling, stitching and plots
- [test_saturation.py](#test_saturationpy): the Gaia-calibrated saturated-star correction
- [test_compat.py](#test_compatpy): old (snake_case) names still work
- [test_runPlots.py](#test_runplotspy): every plot of a run, the detector PSF and chosen tiles
- [test_docstrings.py](#test_docstringspy): documentation checks

## How the tests work

Each test builds a small **synthetic** image or table whose correct answer is known (stars of
known flux and position, a known PSF, known noise), runs one function on it and compares the
result with that answer.  No test needs data access.

Shared helpers:

| Helper | What it provides |
| --- | --- |
| `tests/lsstStubs.py` | Stand-ins for the Rubin stack so the tests run without it: working `lsst.geom` boxes and points, `FakeExposure` (image, variance, mask, PSF, optional PhotoCalib), `FakePsf` (a fixed kernel image), `gaussianKernel`, `gaussianComp` (a unit Gaussian stamp at a sub-pixel position, in the joint fit's component format) and `place` (add a stamp into an image).  `install()` does nothing when the real stack is set up |
| `tests/fakeRun.py` | `makeRun(...)`: a finished run with the same structure as `runSessionGaia`'s result: a grid of Gaussian stars (default 4 × 4 in a 120 × 130 px image at detector position (1000, 2000), fluxes 3×10³–3×10⁵, sky 100) with Poisson noise, fitted by least squares with the true PSF (a perfect model) unless `modelSigma` or `sigmaFn` make the model wrong on purpose.  `run.truthFlux` holds the true fluxes |

Plotting tests use the non-interactive `Agg` backend; they check that the figure or file is made
and that returned numbers are right, not how the picture looks.

## test_fastKernels.py

The fast PSF-stamp kernels in `fastKernels.py` (Lanczos-5 sub-pixel shifts, stamps, derivatives,
taper), in both the C++ and the NumPy implementation.

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `LanczosWeightsTestCase.testNormalised` | Lanczos-5 interpolation weights conserve flux | sub-pixel shifts −0.5, −0.31, 0, 0.2, 0.49 | 10 weights each, summing to 1 (to 10⁻¹²) |
| `LanczosWeightsTestCase.testZeroShiftIsIdentity` | A zero shift leaves the image unchanged | shift 0 | the weight on the centre pixel is 1, all others 0 |
| `ShiftTestCase.testShiftMatchesAnalyticGaussian` | `shiftImage` moves an image by a fraction of a pixel correctly | a Gaussian (σ = 2.6 px), shifts (0.3, −0.2), (−0.45, 0.1), (0, 0.5); NumPy and C++ | result matches the exactly shifted Gaussian to 0.3 % of the peak |
| `ShiftTestCase.testIntegerShift` | A whole-pixel shift is an exact copy | Gaussian, shift (1, 0) | columns shifted by one, to 10⁻¹² |
| `ShiftTestCase.testCxxEqualsNumpy` | The C++ and NumPy versions give the same numbers | an elliptical kernel, 50 random positions, with and without taper; stamps and derivatives | identical to 10⁻¹² of the peak (skipped if C++ is not built) |
| `RenderTestCase.testOriginConvention` | Stamps sit where `lsst.afw` puts them | positions x = 50.4, 50.6, 50.5 | stamp origin = floor(x + 0.5) − half, as afw's `computeImage` |
| `RenderTestCase.testFluxConserved` | A rendered stamp keeps unit flux | Gaussian kernel at (10.37, 12.81) | stamp sums to 1 (to 10⁻⁵) |
| `RenderTestCase.testDerivativesMatchAnalytic` | Position derivatives used by the centroid fit | Gaussian (σ = 2.2 px) at (30.2, 40.35), step 0.25 px | match the exact Gaussian's central differences to 1.5 % of the peak |
| `RenderTestCase.testTaperMatchesReference` | The wing taper equals `fitLib.psfStamp`'s (pedestal removed, raised-cosine edge) | elliptical kernel + pedestal, taper (0.75, 1.0) | equal to the formula to 10⁻¹⁵ (NumPy and C++) |
| `FastPsfTestCase.testStampClip` | Stamps are clipped to the image box | `FastPsf` stamp near the corner, and one far outside | box (0, 0, 15, 15), shape 16 × 16; outside → None |
| `FastPsfTestCase.testDerivativesClip` | Derivative stamps are clipped too | derivatives at (50.1, 50.2) with box starting at (45, 45) | box (45, 45, 60, 60), both derivative arrays the same shape |
| `FastPsfTestCase.testValidate` | The check against the reference PSF accepts a match and rejects a mismatch | a reference renderer with the same kernel, and one 10 % too bright | first validates True, second False |

## test_fastStampsStack.py

Runs only with the Rubin stack (skipped otherwise).

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `StackComparisonTestCase.testStampsMatchComputeImage` | Fast stamps reproduce afw's `psf.computeImage` | a `KernelPsf` (elliptical core + faint exponential wing), 20 random positions | same origin; pixels agree to 0.2 % of the peak |
| `StackComparisonTestCase.testDerivativesMatchFitLib` | Fast derivatives reproduce `fitLib.computePsfDerivatives` | the same PSF at 3 positions | agree to 0.5 % of the largest derivative |

## test_sparseSolver.py

The sparse joint-fit solver (`sparseSolver.solveSparse`: pipe_crowd's Eigen
`LeastSquaresConjugateGradient` inside an active-set loop for x >= 0) and its use by the pipeline
(`jointSolver` option).

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `SolveSparseTestCase.testMatchesNnls` | The bounded solve is the exact NNLS answer | 5 random sparse 400 x 60 problems, most values at the bound | same values (to 1e-7) and same number at zero as `scipy.optimize.nnls` |
| `SolveSparseTestCase.testUnconstrainedMatchesLstsq` | `nonNegative=False` is pipe_crowd's plain LSCG solve | random sparse 300 x 40 problem | one solve, some values negative, equal to `numpy.linalg.lstsq` to 1e-7 |
| `SolveSparseTestCase.testEmptyColumnAndWarmStart` | A column without pixels; a warm start | 200 x 20 problem with an empty column; start at 1.1 x the answer | the empty column is 0; warm and cold starts agree to 1e-7 |
| `SolveSparseTestCase.testCrowdedField` | A realistic joint fit | `makeCrowdedFieldProblem`: 250 sources in a 200 px image | chi2 no worse than `lsq_linear`'s; bright fluxes within 5 % of the truth |
| `SolveSparseTestCase.testBadInput` | Shape checks | wrong-length b and x0 | `ValueError` |
| `SolveSparseTestCase.testUnboundedColumns` | Columns exempt from x >= 0 (sky terms) | random 500 x 40 problem, last 3 columns unbounded | equal to scipy's exact `lsq_linear(method="bvls")` to 1e-8; the unbounded values negative, the rest >= 0 |
| `PipelineSolverTestCase.testOption` | The `jointSolver` option | defaults, `_params`, `setJointSolver("lapack")` | default "eigen", accepted by `_params`, unknown name raises |
| `PipelineSolverTestCase.testJointFitSameWithEverySolver` | `fitLib.jointPsfFitDiag` with each solver | 350 Gaussian stars of known flux in a 120 px image | one solve each, no fallback; "eigen" and "normal" fluxes and model equal "scipy"'s (to 1e-3 of the maximum), chi2 no worse |

## test_speedups.py

The sped-up steps give the same answers as the code they replace.

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `LstsqSolverTestCase.testMatchesLstsq` | `pipeline._lstsqSolver` (factorised once, fast Gram path when well conditioned) | random, nearly collinear, rank-deficient, zero-column, wide and badly scaled matrices, two right-hand sides each | equal to `numpy.linalg.lstsq(rcond=1e-8)` to 1e-6 relative |
| `BrightStarCorrectionsTestCase.testSameAsOriginal` | `brightStarCorrections` with the basis / factorisation built once per star | 8 bright stars (one saturated) among 120 faint ones, PSF slightly narrower than the truth | same correction image (to 1e-8 of its maximum) and the same table as the original implementation (kept in the test); with the per-pass basis cache, a call with other fluxes rebuilds nothing and gives the uncached result, and a moved star gets a new basis |
| `WindowedDerivativesTestCase.testSameAsFullStamp` | `FastPsf.derivatives` rendering only the clip window (C++ `renderDerivativesWindow`) | 200 random positions and windows, some clipped at the image edge | bit-identical to the full stamps cropped to the window |
| `SnrFromFitMatrixTestCase.testSameAsRebuilt` | `ampSnrFullFast` reusing the fit's stored weighted matrix | 150 stars in a 120 px image | equal to the S/N with the matrix rebuilt from the stamps |
| `CxxLoopsTestCase.testStampBatchSameAsOneByOne` | `pipeline._psfStampBatchCached` (one rule query for all sources, misses rendered and cropped in C++) | 260 sources with size-rule crops, a constant PSF on the fast path | every stamp and box equal to `_psfStampCached`'s, one by one |
| `CxxLoopsTestCase.testDesignMatrixAndModel` | `jointPsfFitDiag` with the C++ matrix / group / model loops (`buildDesignMatrix`, `accumulateModel`) | the same scene with bad pixels, solved from the same start | identical matrix, groups, group map, masks, fluxes and model to the Python loops; group chi2 to 1e-12 |
| `CxxLoopsTestCase.testCentroidStepSameAsPython` | `_refineSubset`'s per-source loop in C++ (`refineCentroids`) | the same scene, three sources marked extended | the same sources move, to the same positions (1e-9 px) as `_refineSubsetPython` |
| `SkyTermsTestCase.testRecoversPlaneAndFluxes` | `jointPsfFitDiag(skyTerms=3)`: a sky plane fitted with the fluxes | 120 stars on a sky of -9 counts tilted (+4 across x, -2 across y), true positions and PSF | plane within 0.3 of (-9, 4, -2), sky image within 0.4, fluxes unbiased (median ratio within 1 %, 90 % within 6 %); the Eigen and scipy solvers agree |
| `SkyTermsTestCase.testMeshSkyFollowsADip` | Joint fit with a smooth sky (`skyMeshPx=32`) | the plane + a -25 count dip, 120 stars | sky rms error < 2 counts, flux bias < 1.5% |
| `SkyTermsTestCase.testFitSubtractsSky` | `pipeline._fit` with sky terms | the same scene | the image becomes data - fitted sky, the residual's median is < 1 count |
| `MedianSkyTestCase.testRecoversPlaneDespitePositiveTail` | `_medianSkyPlane` (skyMedian) is robust to faint unmodelled stars | a tilted plane (-4, +3, -1.5) + noise + a positive exponential tail on 15 % of the pixels, a masked strip | the tilt within 0.8; the level's error below 0.7 x the plain mean's (which the tail pulls up by > 3); the masked strip's blocks skipped |
| `MedianSkyTestCase.testTooFewBlocks` | No usable pixels | an all-masked image | no blocks, zero plane |
| `MedianSkyTestCase.testFastPreset` | The fast preset's background and speed options | `FAST_STELLAR_FIELD_CONFIG` | `skyMedian` "mesh", `skyTerms` 0, `skyInitial` off, bright-star basis cache on |
| `MedianSkyMeshTestCase.testPlaneIsExactEdgesIncluded` | `_medianSkyMesh` leaves a plane exactly as it is | planes on 432 x 432, 432 x 373 and 100 x 64 images, smoothing 1 and 3 | equal to 1e-9 everywhere, edges and corners included |
| `MedianSkyMeshTestCase.testFollowsADipThatAPlaneCannot` | The mesh follows background structure | a -50 count Gaussian dip (sigma 70 px) on -10, noise, a faint-star tail, a masked core | rms error < 4 counts and < 0.4 x the plane's; the masked core filled within 8 counts |
| `MedianSkyMeshTestCase.testNoUsablePixels` | No usable pixels | an all-masked image | zero surface, no cells |
| `MedianSkyMeshTestCase.testBadOption` | `skyMedian` and `skyStat` are validated | "spline", "mode" | `ValueError` |
| `SkyLevelTestCase.testGaussianNoiseIsUnbiased` | `_skyLevel` on pure noise | 200 000 Gaussian pixels at 7 counts | median and q25 both within 0.3 |
| `SkyLevelTestCase.testFaintStarsBiasItLessThanTheMedian` | q25 vs median with faint stars | noise + a 30% exponential tail | q25 bias < 0.8 x the median's |
| `SkyLevelTestCase.testMeshWithQ25` | `_medianSkyMesh` with `sig` (q25) | a plane + noise | rms error < 1.5 counts |
| `JointSkyMeshTestCase.testTentsAreAPartitionOfUnityAndKeepAPlane` | The bilinear sky basis (`skyMeshPx`) | 100 x 73 image, 30 px nodes | weights sum to 1; a plane is exact |

## test_psfRefit.py

The PIFF PSF refit (`refitPsf="piff"`).  PIFF needs the Rubin stack, so a recording stand-in checks
what it is given.

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `PsfStarImageTestCase.testOnlyThePsfStarsRemain` | `psfStarImage`: every source's model subtracted except the PSF stars' | 40 Gaussian stars, 3 chosen as PSF stars | equal to data - model + the 3 stars' models; the input image unchanged |
| `RefitPsfPiffWiringTestCase.test` | `refitPsfPiff` hands the stack's tasks the right inputs | the same scene, 14 PSF stars; PIFF, the candidate maker and the catalogue replaced by recording stand-ins | candidates at the fitted positions on the neighbour-subtracted image, a 25 px model on 27 px stamps (21 on 23 for a smaller model), stars whose stamp does not fit dropped, spatial order 1, every candidate passed to PIFF; too few stars raises `RuntimeError` |
| `PiffFailureReportTestCase.test` | What PIFF saw when it fails | 10 stars, half the image masked BAD | star count, the BAD plane, PIFF's ignored planes and model size printed |
| `PiffFailureReportTestCase.testPiffWhyCollectsLogging` | `_piffWhy` shows PIFF's own reasons | a stand-in task that logs and fails | distinct log lines printed, PIFF logging level raised to the highest the config accepts |
| `PiffFailureReportTestCase.testNeverRaises` | The report never hides PIFF's error | no exposure | a one-line note instead of an exception |
| `PsfFitQualityTestCase.testRightPsf` | `psfFitQuality` with the right PSF | 160 stars, with and without 1200 unmodelled faint stars | chi2 < 2 |
| `PsfFitQualityTestCase.testWrongPsf` | ... with a wrong PSF | a model 4 % too wide; one 4 % too narrow in a crowded field | chi2 > 20 |
| `PsfFitQualityTestCase.testTooFewStars` | Too few bright stars | 6 stars | chi2 NaN (cannot judge) |
| `RefitPsfOptionTestCase.testValues` | PIFF is the only PSF refit | `refitPsf` default, True, False, "stack", "pca" | "piff", "piff", off, `ValueError`, `ValueError` |
| `RefitPsfOptionTestCase.testPresets` | Every preset refits the PSF with PIFF | the crowded, crowded-stellar and fast presets | `refitPsf` "piff" |
| `RefitPsfOptionTestCase.testRemovedRefits` | The residual-stack refits are gone | `pipeline` | no `refinePsfClean`, `refinePsfSpatial` |

## test_cxx.py

Loading the C++ extension (`_cxx.load`).

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `LoadTestCase.testCurrentBuild` | The built extension matches the code | the extension as built (skipped if not built) | its `API_VERSION` equals `_cxx.API_VERSION` and it has the sparse solver |
| `LoadTestCase.testStaleBuildIsReported` | An extension built from older sources is not used silently | a module without `API_VERSION` (an old build) | `StaleExtensionError` naming the loaded file, the `_crowdLib*.so` files and how to rebuild |
| `LoadTestCase.testMissingBuild` | No extension is not an error | the import fails | `load()` returns None (the NumPy / Python fallbacks are used) |

## test_photometry.py

Magnitudes, aperture photometry, flux errors, the photometry catalogue and the Gaia comparison
(`photometry.py`).

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `MagnitudeTestCase.testFluxToMag` | Flux → AB magnitude with the nJy zero point | 3631 Jy, 1 nJy, 0, −5 | 0.00, 31.4, NaN, NaN |
| `MagnitudeTestCase.testMagError` | Magnitude error | flux 100 ± 1 | 1.0857 × 0.01 mag |
| `MagnitudeTestCase.testZeroPoint` | A given zero point is used | flux 10, ZP 25 | 22.5 |
| `MagnitudeTestCase.testZeroPointFromRun` | Zero point from the exposure | exposure without PhotoCalib; with 1 count = 10 nJy | 31.4 ("nJy assumed"); 28.9 ("PhotoCalib") |
| `ApertureTestCase.testPixelFractionsArea` | Partial-pixel aperture weights | circles r = 2, 3.7, 6.25 px off pixel centre | weights sum to πr² (within 2 %) |
| `ApertureTestCase.testApertureFluxOfGaussian` | Aperture flux, error and coverage | Gaussian of flux 1000 (σ = 2 px), unit variance; r = 15 px and r = 1σ | 1000 ± 0.5 with error √(πr²) and coverage 1; 39.3 % of the flux inside 1σ |
| `ApertureTestCase.testCoverage` | Fraction of the aperture on good pixels | left half of the image masked, aperture on the boundary | coverage 0.5 |
| `ApertureTestCase.testOffImage` | An aperture off the image | centre at (100, 100) on a 10 × 10 image | flux NaN, coverage 0 |
| `ApertureTestCase.testApertureCorrection` | PSF curve of growth | Gaussian kernel σ = 2; r = 2 and r = 30 | 0.393; 1.0 |
| `FisherErrorTestCase.testIsolatedSource` | Flux error of one source | one Gaussian, variance 4 | 1 / √(Σ P² / var) |
| `FisherErrorTestCase.testBlendHasLargerErrors` | Blended sources get larger errors, separate ones do not | one source; a pair 2 px apart; a pair far apart | pair error > 1.5 × single; far pair = single |
| `FisherErrorTestCase.testMissingComponent` | A source without a stamp | components [None, Gaussian] | its error is infinite, the other finite |
| `FisherErrorTestCase.testErrorsMatchScatter` | The Fisher errors are the real scatter | two overlapping sources, 400 noise realisations fitted by least squares | standard deviation of the fitted fluxes = predicted error (within 12 %) |
| `AnnulusBackgroundTestCase.testLevel` | Local background from an annulus | level 5 + unit noise + a bright star inside the annulus | median within 4σ of 5; > 600 pixels; error ≈ 1.2533/√N |
| `AnnulusBackgroundTestCase.testTooFewPixels` | No estimate without pixels | every pixel masked | (0, 0, 0) |
| `MeasurePhotometryTestCase.testSyntheticRun` | The full photometry catalogue | `fakeRun` with 25 stars | 25 rows; (PSF flux − truth) / error has mean < 1 and std < 1.6; ap − PSF median < 0.01 mag for S/N > 50; `psfMag` = 31.4 − 2.5 log10(flux) |
| `MeasurePhotometryTestCase.testErrorFloorAndFitError` | `errSysFrac`: pixel-noise error plus a per-star floor | `fakeRun` with 16 stars | negative `errSysFrac` = the fit's error; `psfFluxErrFit` always the fit's; with a floor every error ≥ floor × flux; with floor 0 no error exceeds the fit's |
| `MeasurePhotometryTestCase.testLocalBackground` | `apLocalBg`: unmodelled light does not bias the aperture | `fakeRun`, then a 3σ pedestal added to the image (not to the model) | without: `apMinusPsf` moves by < −5 mmag; with: the shift is 5× smaller; `apBg` > 0 |
| `MeasurePhotometryTestCase.testPhotoCalib` | Magnitudes use the PhotoCalib | `fakeRun` with 1 count = 2 nJy | `psfMag` = 31.4 − 2.5 log10(2 × flux) |
| `GaiaComparisonTestCase.testMatchingAndDifferences` | Gaia matching and every difference column | 5 sources (3 started from Gaia, 1 within 0.45 px of a Gaia star, 1 unmatched), 6 Gaia stars; known offsets 0.1 px, 2 mas in RA, 1 mas in Dec, +0.3 mag | match flags and types (linked / position / none), source ids, `gaiaDx` = 0.1, `gaiaDra` = 2, `gaiaDdec` = 1, `gaiaSep` = √5 mas, offset 0.3, `gaiaDmagRel` = 0, flux ratio 1, BP − RP 0.7, 1 unmatched Gaia star; input table unchanged |
| `GaiaComparisonTestCase.testRadiusAndNoSky` | Match radius; table without sky coordinates | the same, radius 0.3 px, no `ra`/`dec` | the 0.45 px source is not matched; no mas columns |
| `GaiaComparisonTestCase.testFromSyntheticRun` | Gaia comparison through `measurePhotometry` | `fakeRun` + Gaia table with G = true magnitude − 0.2 | every source matched, offset 0.2 ± 0.01 mag, flux-ratio scatter < 2 % |
| `GaiaComparisonTestCase.testRunGaiaUsedByDefault` | The run's own Gaia table is used | `fakeRun` with `run.gaia` set | Gaia columns present by default, absent with `gaia=False` |
| `GaiaComparisonTestCase.testWritePhotometry` | The photometry catalogue is saved | `fakeRun` with Gaia, `writePhotometry` | `photometry.fits` and `.csv` written; all rows and Gaia columns read back; FITS header has `ZP` and `GAIAOFF`; `run.photometry` kept |
| `GaiaComparisonTestCase.testFitsMeta` | Header keywords made FITS-safe | metadata with long names, a NaN and a list | shortened to `ZP`, `APRAD`; NaN and list dropped |
| `GaiaComparisonTestCase.testPlot` | `plotGaiaComparison` | the 5-source table | PNG written; 4 sources plotted; ValueError without Gaia columns |

## test_pipelineFunctions.py

The pipeline's building blocks (`pipeline.py`), each on a synthetic image with a known answer.
The joint fit itself is replaced by a plain least-squares fit where the test needs one.

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `PsfKernelTestCase.testSmoothFillsHoles` | PSF kernel regularisation | a Moffat kernel with 4 wing pixels at 1 % and wing noise | non-negative, sums to 1, core unchanged, holes filled (> 50 % of truth), closer to the truth in the wings, ellipticity kept |
| `PsfKernelTestCase.testCoreCorrectionFixesWrongPsf` | PSF core correction from the median star residual | 49 bright stars with a lopsided core, fitted with a plain Gaussian PSF | corrected kernel 4× closer to the truth, non-negative |
| `PsfKernelTestCase.testCoreCorrectionLeavesCorrectPsf` | ... and leaves a correct PSF alone | the same stars with the correct PSF | kernel unchanged (to 10⁻¹²) |
| `ShareCorrectionsTestCase.testIndependentOfTheSplit` | `shareCorrections` (`brightCorrFlux="shared"`) | two corrected stars 5 px apart whose correction images split the light between them in three different ways, and an isolated corrected star | the shared fluxes are the same for every split, sum to the total correction light (the images to the total image), the brighter star gets more; the isolated star keeps its image |
| `ShareCorrectionsTestCase.testSaturatedStarsLeftOut` | Saturated stars keep their own image | the pair with one star saturated | nothing shared, the other star's image unchanged |
| `BrightStarTermsTestCase.testCoreRings` | Per-star correction terms for a sharper core | a bright star (flux 2.2×10⁶) with 3 % of its light in a core sharper than the PSF | χ² > 1.5 without the narrow core rings, < 1.1 with; central residual 10× smaller |
| `BrightStarTermsTestCase.testLopsidedCore` | Lopsided (off-centre) core terms | the same star with the sharp core 0.3 px off | χ² lower with core modes, and < 1 |
| `BrightStarTermsTestCase.testProjectedFlux` | `brightCorrFlux = "projected"`: the terms' flux as a PSF fit counts it | the sharp-core star, then with 5 counts/px of extra light under it | `fluxProj` = the PSF projection of the residual (to 0.2 %); the extra light moves `fluxTotal` > 10× more than `fluxProj` |
| `BrightStarTermsTestCase.testSaturatedNeighbourNotOwnSaturation` | A saturated neighbour does not make a star saturated | a 3×3 SAT patch 2.4 FWHM away, then on the core | `nSat` counts both; `nSatCore` (which picks the PSF-only flux) only the core one |
| `ModelErrorTestCase.testRecoversModelError` | Measuring the PSF model error ε | 121 stars whose truth differs from the model by 0.5 % per pixel | ε = 0.005 ± 0.0015 |
| `ModelErrorTestCase.testZeroForPerfectModel` | ... and zero when the model is right | the same with ε = 0 | ε = 0 |
| `SaturationLevelTestCase.testLevels` | Saturation level from the SAT pixels | SAT pixels at 98000; then interpolated SAT pixels and one bright pixel at 60000; then no SAT; then a given level | 98000; 60000 ("lower bound"); None; the given 1.2×10⁵ |
| `InterpolatedSatPixelsTestCase.testBitmask` | `satPixels = "interpolated"` drops SAT and INTRP from the bad bits | SAT, INTRP, BAD and CR bits | "mask": unchanged; "interpolated": only BAD and CR left |
| `InterpolatedSatPixelsTestCase.testMissingPlane` | A mask without an INTRP plane | SAT and EDGE bits | only EDGE left |
| `InterpolatedSatPixelsTestCase.testOption` | The option's default and validation | `_params` | default "mask"; "interpolated" accepted; anything else raises ValueError |
| `RingMimicTestCase.testSmoothRing` | Removing fake sources on a bright star's ring | a bright star with a smooth ring, 6 fake sources on the ring, 2 real faint stars nearby | exactly the 6 fakes removed |
| `RingMimicTestCase.testDiffractionLobes` | ... with 4-fold diffraction lobes | the same with lobes and 4 fakes on them | exactly the 4 fakes removed |
| `SplitAndPolishTestCase.testSplitFindsPairs` | Splitting unresolved pairs | 8 single stars and 5 pairs 2.6 px apart, each pair fitted as one source | 5 sources added, one next to each pair, none at a single star |
| `SplitAndPolishTestCase.testPolishFixesStalePositions` | Joint position polish | 49 stars, 40 % of them with positions off by 0.2 px | χ² drops, mean position error 3× smaller, χ²/pixel < 1.02 |
| `EllipticalSourceTestCase.testGalaxyReplacesPoints` | The elliptical galaxy model | an elliptical galaxy fitted as 2 points (one Gaia), plus a star | the 2 points become 1 galaxy (on the Gaia source), the star stays a point, χ² < 1.01 |
| `EllipticalSourceTestCase.testStarPlusGalaxy` | Star next to a galaxy | a Gaia star with a galaxy 5 px away | the star stays a point, its neighbour becomes the galaxy, χ² < 1.01 |
| `EllipticalSourceTestCase.testStarStaysPoint` | No false galaxies | two point sources | nothing changed |
| `FastStampSwitchTestCase.testAgreeingPsfUsesFastPath` | The fast stamps are used when they agree with the PSF | a PSF whose reference stamps match the fast ones | fast path on; stamp origin (88, 39); pixels equal to 10⁻¹⁴ |
| `FastStampSwitchTestCase.testVaryingPsfFallsBack` | ... and not when they disagree | reference stamps 5 % different | fast path off (falls back to `computeImage`) |
| `FastStampSwitchTestCase.testSwitchOff` | `fastStamps=False` | switch off | fast path off |
| `BackgroundLowFitTestCase.testPlaneRecovered` | Plane background refit | a tilted sky plane with noise, a masked star and an unmasked 80-count blob | plane recovered to 0.15 counts; subtracted in place |
| `BackgroundLowFitTestCase.testConstantAndNone` | Constant and no refit; bad mode | the same image | constant = 4.0 ± 0.3 and flat; "none" subtracts nothing; "spline" here raises ValueError |
| `BackgroundLowFitTestCase.testDefaultIsPlane` | The default | `PIPELINE_DEFAULTS` | `bgMode` is "plane" |

Off-detector Gaia stars (`OffDetectorGaiaTestCase`):

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `OffDetectorGaiaTestCase.testDropsOnlyBeyondDetectorEdge` | Gaia starting positions beyond the detector edge are dropped, those beyond an ordinary cutout edge kept | 60 × 50 cutout whose right edge is flagged EDGE; four positions | only the one beyond the EDGE-flagged edge is dropped |
| `OffDetectorGaiaTestCase.testNoEdgeMaskKeepsEverything` | Without an EDGE / NO_DATA flag nothing is dropped | unflagged cutout; empty input | every position (and an empty list) is returned unchanged |

Stellar-field configuration (`StellarConfigTestCase`):

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `StellarConfigTestCase.testPresetIsCrowdedPlusStellarSettings` | `CROWDED_STELLAR_FIELD_CONFIG` is `CROWDED_FIELD_CONFIG` plus the five validated settings, and `makeConfig` keeps them | the two presets | equal to `CROWDED_FIELD_CONFIG` + (psfStackIsoFwhm 1, psfStackMinSnr 30, psfStackN 80, ellipTest and keepExtended off); the library defaults unchanged |
| `StellarConfigTestCase.testCommandLineConfigNames` | `crowdDetector.py --config` names point at the presets | `CONFIGS` of `bin.src/crowdDetector.py` | "stellar" → `CROWDED_STELLAR_FIELD_CONFIG`, "crowded" → `CROWDED_FIELD_CONFIG`, "fast" → `FAST_STELLAR_FIELD_CONFIG` (whose options are all valid; one pass) |
| `LowCoverageTestCase.test` | `_lowCoverage` drops sources with most of their PSF masked | sources centred in a masked edge, 4 px inside it, clear, on a masked patch, and in the edge near a saturated star | the first and the fourth; off when the cut is 0 |
| `TrailWingMaskTestCase.testWidensWhereTheDataIsElevated` | `trailWingMask` finds bleed-trail light beside a masked trail | a 4 px wide masked trail with wings 3 px left and 2 px right, 300 stars, a round saturated core; also rotated 90 degrees | exactly those 3 + 2 columns, not the core |
| `TrailWingMaskTestCase.testExtendsBeyondTheEnds` | The bleed continuing past the masked trail | the trail of the test above, with 12 and 25 px of bleed past its ends | extended by exactly 12 and 25 px, over the trail and its wings |
| `TrailWingMaskTestCase.testNothingWithoutWings` | No wings | the same trail without them | nothing widened and nothing extended, except at most 12 rows past the end where a bright star sits on it |
| `NearBrightFakesTestCase.test` | After a light pass, faint non-Gaia sources around bright stars are flagged | a bright star with faint neighbours at 4 and 12 px, a far one, a Gaia neighbour, and an 8%-flux neighbour | only the faint non-Gaia one within the radius and below the flux ratio |

## test_diagnostics.py

Residual diagnostics and run-level plots (`plotting.py`, `pipeline.unmodeledNearMask`), on
`fakeRun` runs of 121 stars (400 × 400 px) unless noted.

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `StarResidualTableTestCase.testPerfectModel` | `starResidualTable` on a perfect model | perfect model | verdict "photon noise"; median χ² < 1.1 |
| `StarResidualTableTestCase.testBrighterFatter` | Detects a brightness-dependent PSF | true width grows 9 % per decade of flux | verdict "depends on brightness"; core-vs-flux correlation < −0.5 |
| `StarResidualTableTestCase.testPositionDependence` | Detects a position-dependent PSF | true width varies by ±6 % from left to right | verdict mentions "position" |
| `StarResidualTableTestCase.testPlot` | Its plots | perfect model, plot on | runs without error |
| `CoreExcessTestCase.testBroadPsf` | `coreExcessDiagnostic` finds a too-broad PSF | model 3 % broader than the truth | verdict "too broad"; median core excess > 2 % |
| `CoreExcessTestCase.testFluxDependent` | ... and a flux-dependent core | true width shrinks with flux | verdict "grows with flux" |
| `CoreExcessTestCase.testPerfect` | ... and nothing for a perfect model | perfect model | "no significant central excess" |
| `UnmodeledMaskTestCase.testNoPadAroundModeledCores` | The "cannot be modelled" mask | a near-saturated core (modelled from its wings), a missing neighbour, a bad column | > 100 px greyed at the core without the `modeled` hint, 0 with it; the bad column keeps its margin; nothing greyed with no bad pixels |
| `PlotSmokeTestCase.testFinalComparison` | `plotFinalComparison` options | default `fakeRun`; 4 option sets | runs; residual/σ spread = 1 ± 0.1 |
| `PlotSmokeTestCase.testCrossSectionsAndZooms` | `showCrossSections`, `showStarZooms` | one star; the 2 worst stars | one set of cuts returned; zooms run |
| `PlotSmokeTestCase.testBrightStarStack` | `showBrightStarStack` | bright stars (S/N ≥ 100), perfect model | > 5 stars stacked; stacked residual < 10⁻³ of the flux |

## test_sourcePlots.py

Per-source cutouts, cross-sections and their selection (`sourcePlots.py`).

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `CutoutDataTestCase.testPerfectModel` | `sourceCutoutData` windows and cuts | a Gaussian star (flux 5000) at (140.3, 235.7), data = model | window (130, 150, 226, 246), 21 × 21; all residuals and χ² 0; x-cut peaks within 0.5 px of the star |
| `CutoutDataTestCase.testNoiseOnlyChi2` | χ² of the cuts with noise only | the same star + Poisson noise | χ² per cut ≈ 1 (within 0.8) |
| `CutoutDataTestCase.testBadPixelsIgnored` | Bad pixels are left out of the cuts | the star's row masked and set to 10⁹ | x-cut residual stays 0 |
| `CutoutDataTestCase.testEdge` | A source at the image corner | star at (101, 201) | window clipped at the image edge (100, 200) |
| `SelectTestCase.testSelections` | `selectSources` | 5 sources with S/N and χ² | worst = [2, 3] (S/N 5 excluded), brightest = [4, 2], faintest = [3], random 3, by position = [2, 0]; unknown mode raises ValueError |
| `PlotSmokeTestCase.testPlotAndPdf` | `plotSourceCutouts` with a PDF | default `fakeRun`, 3 brightest, 2 per page | PDF written; 3 rows with finite magnitudes |

## test_stagePlots.py

The stage plots and the pass-to-pass comparison (`stagePlots.py`).  Most use a `fakeRun` turned
into two outer passes with three inner snapshots (the first missing half the stars) and a tilted
background in pass 2.

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `PsfStarsTestCase.testCatalogFlags` | PSF stars from a catalogue's flags | table with `slot_Centroid_x/y`, `calib_psf_candidate`, `calib_psf_used` | 3 candidates; the 2 used stars at the right positions |
| `PsfStarsTestCase.testSession` | PSF stars of a refit session | session with `starCat` and `psfUsedXy` | 2 candidates, 1 used; ValueError for a visit-PSF session or no input |
| `PsfStarsTestCase.testRunStarsAreBrightSources` | PSF stars of the in-cutout stack | two-pass run | some stars used, no more than the candidates, each one of the run's sources |
| `PsfStarsTestCase.testPlotKernel` | `showPsfStars` | two-pass run | PNG written; FWHM = 2.355 × 2 ± 0.15 px; kernel sums to 1 |
| `BackgroundAndRoundsTestCase.testBackgrounds` | `showBackgrounds` | initial background 2.0; pass-2 tilted plane; then no initial | 2 backgrounds, pass 2 equal to the input; None for pass 1 without an initial one |
| `BackgroundAndRoundsTestCase.testOuterRounds` | `showRounds(level="outer")` | two-pass run, perfect final model | 2 rows; last residual/σ spread 1 ± 0.1 |
| `BackgroundAndRoundsTestCase.testInnerRounds` | `showRounds(level="inner")` | 3 snapshots, zoomed view | source counts 8, 16, 16; residual/σ larger while stars are missing; `maxRows=2` gives 2 rows; bad `level` raises ValueError |
| `LinkedPagesTestCase.testColoursMatch` | Overview boxes match the page colours | sources by index and by position | pages [[0, 5]]; box colours = page colours |
| `LinkedPagesTestCase.testDefaultSelectionAndSlimSnapshot` | Default selection; old snapshots | 4 per page | the 4 brightest; ValueError for a snapshot without stamps |
| `LinkedPagesTestCase.testOutDirWritesEveryPageAndClosesFigures` | `outDir` writes one PNG per page and frees memory | all 16 sources, 4 per page | 4 pages, 8 files (overview + page each), no figures left open |
| `ComparePassesTestCase.testVerdicts` | `comparePasses` finds and explains changes | pass a: 15 stars + 1 fake source; pass b: drops 2 real stars (one marked as removed by the halo check), gains 1 | 3 lost, 1 gained; real star "LOST" with ~100 % of its flux left; halo-check star "blocked"; fake "spurious" with < 20 % left; gained star "missing from the residual" |
| `ComparePassesTestCase.testPlotAndErrors` | Its plot; a one-pass run | the same | PNG written; ValueError with one pass |

## test_detector.py

Whole-detector tiling, per-tile files, stitching, plots and the command line (`detector.py`,
`bin.src/crowdDetector.py`).  The per-tile fit (which needs the stack) is replaced by a perfect
synthetic one: a 600 × 500 px "detector" with 60 Gaussian stars; everything around it is the
real code.

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `TileSpecTestCase.testPartition` | Tile interiors cover the detector exactly once | 4 detector / tile sizes incl. LSSTCam 4072 × 4000 with 400 px tiles | every pixel in exactly one tile; 110 tiles for LSSTCam |
| `TileSpecTestCase.testRegion` | Only tiles overlapping a region; tile names | region in a 600 × 500 detector | one tile at (200, 0); name "x0200_y0000_200x167" |
| `FitStitchTestCase.testTasksResumeAndStitch` | Slurm-style task split, restart, stitch | 2 tasks of 9 tiles, then a rerun | tasks share the 9 tiles without overlap; rerun refits nothing; mosaic data and model equal the inputs; residual/σ spread ≈ 1; every star once with the right flux; files reload; the catalogue has the saturated-star columns with `SATCORR` "not applied" (nothing saturated), `psfMagCorr` = `psfMag`, no `saturation_correction.csv`; `satCorrection=False` gives "not applied: switched off" |
| `FitStitchTestCase.testRegionAndGaps` | A partial run | only the corner tile | 1 file; mosaic 200 × 167 px |
| `FitStitchTestCase.testFailingTileDoesNotStopTask` | One failing tile | one tile raises an error | the other 8 written; the gap marked in the TILE map |
| `FitStitchTestCase.testParallelWorkersSameAsSerial` | `fitTiles(nJobs=3)`: tiles fitted in forked worker processes | the synthetic 3 x 3-tile detector, one tile raising an error | 8 tile files and 9 logs; a rerun fits only the failed tile; the stitched model, tile map and catalogue equal a serial run's |
| `FitStitchTestCase.testConfigSettingsNotOverridden` | `fitTiles` leaves the configuration's own `maxOuter` alone (e.g. a single-pass configuration) | a configuration with `maxOuter=1`, then an explicit `maxOuter=2` | no `maxOuter` override in the first call (`maxInner` gets its default 15); the explicit 2 in the second |
| `SampleTilesTestCase.test` | `sampleTiles` spreads the detector-PSF tiles out to the edges | the 121 tiles of a 4096 x 4004 detector, 16 and 25 wanted | 16 distinct tiles in 4 columns and 4 rows spanning the detector; with 25 the four corner tiles; all tiles when there are fewer |
| `SkyExtensionTestCase.testBorderOnlyOutsideAndWithinReach` | `buildSkyExtension` rasterises a neighbour into the border | a neighbour 5 px beyond the edge with a star core, and pixels over the detector | only the 15 columns within reach, none over the detector, the star core dropped |
| `SkyExtensionTestCase.testDuplicatesAveraged` | Overlapping neighbour pixels | two strips on the same pixels at -10 and -30 | averaged to -20 |
| `SkyExtensionTestCase.testOffsetsReported` | `skyExtension`'s sky-level check | a neighbour whose sky is 6 counts lower | left offset -6, printed |
| `ExtendSkyInputsTestCase.test` | `_extendSkyInputs` grows an edge tile's sky inputs | an interior and an edge tile, a subtracted background plane | interior: none; edge: grown on the edge side only, the tile unchanged inside, the plane extended to the border |
| `MeshCentroidsTestCase.testPartlyCoveredCellsOnAPlane` | `_medianSkyMesh(centroids=True)` | a plane with the first column of cells half covered | exact to 0.05 with it, off by > 1 without |
| `GridPsfsTestCase.test` | `gridPsfs` interpolates the local PSFs | two local kernels of different size, tiles on one, midway and nearer the other | the common size; the sample's own kernel on it; the mean midway; unit sum, closer to the nearer one |
| `DegenerateWingsTestCase.testNormalKernelUnchanged` | `extendKernelWithMoffat` leaves a normal PSF alone | a Moffat kernel (a = 3 px, beta = 2.5) | no floor removed; under 5% of the flux in the tail; unit sum |
| `DegenerateWingsTestCase.testPedestalRemoved` | a PSF model with a floor (pedestal) no longer gets a huge tail | a Gaussian plus a constant floor, whose first Moffat fit hits a = 60 px | the floor is removed and the fit repeated: tail under 5%, half-maximum FWHM as without the floor, over 95% of the flux within 2 FWHM |
| `DegenerateWingsTestCase.testHopelessKernelRaises` | a kernel with no core at all is refused | a flat kernel | `RuntimeError` (callers keep their PSF) |
| `DegenerateWingsTestCase.testGridOutlier` | `gridPsfOutliers` finds a sampled PSF with too much flux in its wings | five Gaussians of similar width and one sharp core on a huge flat tail | only the last flagged; none among the five; none with fewer than three samples |
| `DegenerateWingsTestCase.testTileWarnings` | `tileWarnings` flags tiles that stand out | six tile catalogues, one with 4x the flux errors, one with a 60 px FWHM | exactly those two flagged; nothing with fewer than three tiles |
| `DetectorPsfTestCase.testSampledTilesFirstThenTheGrid` | `fitTiles(detectorPsf=True)` | a 3 x 3 tile synthetic detector, 4 sampled tiles whose 'PIFF' PSFs widen to the right | the sampled tiles first, with the visit PSF and an unconditional refit; every other tile once, from a unit-sum grid PSF between its neighbours' widths, with the check on; the summary lines |
| `DetectorPsfTestCase.testATileWhereTheGridPsfFailsRefits` | The per-tile check | one tile whose first pass has chi2 30 | that tile refits (reported), the others keep the grid PSF |
| `PsfFallbackCheckTestCase.testGoodTilesPass` | `psfFallbackCheck` passes tiles whose PSF is right | photometry like good g / r tiles and the visit-PSF refit (ap − PSF ≈ 0, FWHM ≈ the visit's) | not failed, no reason, score < 1 |
| `PsfFallbackCheckTestCase.testFailedPsfsAreCaught` | `psfFallbackCheck` catches tiles whose own PSF failed | the ap − PSF and FWHM of the failed tiles of visits 2025071900127 / 175, detector 116 | all failed, for ap − PSF and FWHM; the one with FWHM 1.19 × the visit's by ap − PSF (−0.51 mag) alone |
| `PsfFallbackCheckTestCase.testFwhmAlone` | The FWHM test on its own | ap − PSF 0, FWHM 9 px against 6 px, then no visit FWHM | failed for the FWHM; passed without a visit FWHM |
| `PsfFallbackCheckTestCase.testTooFewStarsSkipsApMinusPsf` | No ap − PSF median from fewer than 5 stars | 4 bright stars at −2 mag | not failed |
| `PsfFallbackCheckTestCase.testLimits` | `maxApPsf` sets the limit | ap − PSF −0.15 mag | failed at 0.1, passed at 0.3 |
| `PsfFallbackFitTestCase.testFailedTileRefittedWithVisitPsf` | `fitTiles` refits a tile whose own PSF failed with the visit PSF and keeps that fit | the synthetic 3 × 3-tile detector; one tile's first fit has ap − PSF −1.5 mag | 9 files; that tile fitted twice (the second with `refitPsf=False`), the others once; its header `PSFMODE = visit` with the reason in `PSFFAIL`; the others `PSFMODE = tile`; its saved catalogue has ap − PSF ≈ 0 |
| `PsfFallbackFitTestCase.testBetterFitKeptWhenBothFail` | The visit PSF is kept only if it is better | the visit-PSF fit fails just as badly | fitted twice; the first fit kept (`PSFMODE = tile`, reason in `PSFFAIL`) |
| `PsfFallbackFitTestCase.testVisitRefitErrorKeepsFirstFit` | An error in the visit-PSF refit does not lose the tile | that refit raises | 9 files; the first fit written; the log says so |
| `PsfFallbackFitTestCase.testOff` | `psfFallback=False` | the failing tile | every tile fitted once; no `PSFMODE` |
| `PsfFallbackFitTestCase.testNoCheckWithoutPsfRefit` | No check when the tile already uses the visit PSF | `refitPsf=False` | every tile fitted once; no `PSFMODE` |
| `PsfFallbackFitTestCase.testCheckErrorStillWritesTiles` | An error in the check itself does not lose tiles | the visit FWHM lookup raises | 9 files, no refit; the log says the check was skipped |
| `PsfFallbackFitTestCase.testSessionWithoutPsf` | The visit FWHM comes from the tile's cutout of the visit image | a session object without `psf` (as in the other tests) | 9 files; the check runs |
| `CpuLimitTestCase.testQuota` | `availableCpus` reads container CPU quotas, which do not hide the node's cores | fake cgroup v2 / v1 files (4-CPU quota on 128 visible cores, no quota, fractional quota, no files) | 4, 128, 2, 128, 128, 1; and never more than the visible CPUs |
| `CpuLimitTestCase.testLimitBlasThreads` | `limitBlasThreads` caps NumPy's BLAS / OpenMP threads | a cap of 2 | every thread pool has <= 2 threads and the environment variables say 2 (skipped without threadpoolctl) |
| `FitStitchTestCase.testPlot` | `plotDetector` | stitched mosaic; a zoom, greyscale, sources circled | PNG written; residual/σ spread ≈ 1; binning 1 for the zoom |
| `FitStitchTestCase.testTile` | `loadTile`, `plotTile` | the corner tile | interior at (0, 0), width = interior + 20 px pad; `owned` count right; PNG written; residual/σ ≈ 1 |
| `FitStitchTestCase.testResidualsBlankOnBadPixels` | Masked pixels in the residual images | a 2 x 2 image with one bad pixel and one zero variance | RESIDUAL NaN on the bad pixel; RESIDUAL_SIGMA NaN there and at zero variance; the rest data - model |
| `FitStitchTestCase.testResidualImages` | Tile files and the mosaic carry the residual images | the corner tile; its stitched mosaic | tiles have DATA, MODEL, RESIDUAL, RESIDUAL_SIGMA, VARIANCE, BAD; RESIDUAL = DATA − MODEL and RESIDUAL_SIGMA = RESIDUAL / √VARIANCE; the mosaic has RESIDUAL_SIGMA with scatter ≈ 1; `loadMosaic` / `loadTile` return `residSigma` |
| `FitStitchTestCase.testOldTilesGetResiduals` | Tiles written by older versions (no residual images) are upgraded without refitting | the corner tile with RESIDUAL / RESIDUAL_SIGMA removed | `addTileResiduals` rewrites it once (a second call changes nothing), the extensions are in order, and stitching still works |
| `FitStitchTestCase.testCli` | `crowdDetector.py stitch` and `plot` | fitted tiles | both return 0; `detector_view.png` written |

## test_saturation.py

The saturated-star correction of `stitchTiles` (`saturation.py`).  Synthetic catalogues:
faint unsaturated Gaia stars with a known colour term, and saturated stars on masked disks of
known radius (5-14 px) whose magnitudes carry a known radius-dependent error (+0.2 mag at 6 px
rising by 0.05 mag/px, then a jump to -0.2 mag at 12 px, like detector 116).

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `ExcludedRadiusTestCase.testDisk` | `excludedRadius` measures where the usable pixels start | masked disks of radius 3, 6, 10 px | the radius to 0.75 px |
| `ExcludedRadiusTestCase.testTrailAndNeighbourIgnored` | The median over directions ignores a bleed trail and a neighbour | a 6 px disk, then a masked column through it and a 4 px disk touching it | the same radius to 0.5 px |
| `ExcludedRadiusTestCase.testUnmaskedCentreAndOffset` | A star on usable pixels; the mask's origin | a star away from the disk; the disk with the mask at (1000, 2000) | 0; the same radius |
| `PredictorTestCase.testMaskedAreaRadius` | `maskedAreaRadius` measures the whole masked area | a 6 px disk; a point away from it; the disk with a bleed trail | 6 px to 0.3; 0; over 7 px with the trail, while `excludedRadius` stays at the disk's radius; the 25th percentile over directions is not above the 75th |
| `PredictorTestCase.testSatPredictor` | `satPredictor` returns each measure | 20 saturated stars on disks | radius and areaRadius = the disks' radii to 0.6 px; psfMag = psfMag; NaN for unsaturated stars; an unknown name raises |
| `PredictorTestCase.testComparePredictors` | `comparePredictors` cross-validates them | the synthetic catalogue (error depends on the radius only) | all predictors reported; radius: coverage > 0.6, median within 0.02, scatter < 0.05 mag; areaRadius as good; psfMag over twice as noisy |
| `PredictorTestCase.testPredictorOption` | The correction as a curve of another predictor | `predictor="areaRadius"` | applied, `SATPRED` set, corrected stars within 0.03 mag of Gaia |
| `CurveTestCase.testCurveStopsAtTheJump` | `correctionCurve` stops before the jump | 3000 stars of the synthetic error | the curve ends at or before 12 px, its last bin beyond 11 px; medians within 0.03 mag of the truth; >= 8 stars per bin; contiguous bins |
| `CurveTestCase.testBinWidthFollowsTheData` | The bin width adapts to the number and scatter of the stars | 3000 stars with 0.1 mag scatter, 60 with 0.1, 200 with 0.5; then an explicit `targetErr=0.02` | 0.5 px bins for the many; wider for the few and for the noisy; at least 3/4 of the bins within the automatic target (0.2 x median abs delta); with 0.02 asked, every bin but the last (which runs out of stars and is kept) within it |
| `CurveTestCase.testSmoothRiseIsNotAJump` | A steep smooth rise is not cut as a jump | 4000 stars, flat then rising 0.4 mag/px, 0.03 mag scatter | the curve covers 6-11 px |
| `CurveTestCase.testFewNoisyStarsAndAJump` | Few noisy stars (like det 116 g) with the jump | 40 samples of 160 stars, 0.15 mag scatter, 5.5-14 px | the curve reaches 10 px in all but at most 2; no bin ever spans the jump at 12 px |
| `CurveTestCase.testOddFirstBinDropped` | A first bin unlike the rest is dropped, not taken as the curve | 12 stars at 5.75 px 0.9 mag below 600 others | the curve starts beyond 6 px, at the others' level |
| `CurveTestCase.testLimits` | `maxRadius`, gaps, `minRadius`, too few stars | evenly filled bins; two bins then a gap; one bin then a gap; stars at radius 0; 2 stars | no bin beyond 7 px; the gap ends the two-bin curve; a lone bin before a gap is dropped; stars at radius 0 ignored; no curve from 2 stars |
| `CurveTestCase.testColourResiduals` | `gaiaColourResiduals` removes the colour term, fitted on a range set by the catalogue | the synthetic catalogue; then 10 stars | faint residuals median < 0.01, scatter < 0.03 mag; the fit range starts 1 mag fainter than the saturation level (at least half the stars saturated in the 0.25 mag below it, fewer than half fainter) and is at least 2.5 mag wide; 10 faint stars flagged saturated do not move it; a given `fitMag` is used as is; too few stars: no fit, all NaN |
| `ApplyTestCase.testRecoversTheError` | `applySaturationCorrection` corrects the error, and only it | 500 saturated, 400 faint stars | applied; `psfMag` unchanged; > 60% of the saturated stars corrected and no unsaturated one; their corrected Gaia residual within 0.03 mag of 0 (from > 0.2); stars beyond the jump flagged in `satCorrExtrap` but not corrected, with an error over 0.2 mag; `psfMagCorr` = `psfMag` where not corrected; `SATCORR`, `SATNAPP` + `SATNXTR`, `SATRMAX` <= 12.5 |
| `ApplyTestCase.testCorrectedError` | `psfMagCorrErr` | the same catalogue with 0.10 mag extra scatter on the saturated stars (Gaia noise 0.02) | uncorrected stars keep `psfMagErr`; corrected: own scatter 0.10 ± 0.02 after removing `psfMagErr`; floor 0.02; without extra scatter < 0.02 |
| `ApplyTestCase.testMedianScaleWithBlends` | colour term zero on the median | 40 % of the unsaturated stars blended (0.02-0.3 mag too bright) | unsaturated median residual within 0.004 (0.011 with a least-squares zero); corrected saturated stars within 0.02 of it |
| `ApplyTestCase.testExtrapolation` | Stars outside the curve's range | a curve forced to start at 7 px; then `extrapolate=False` | below it: flagged, corrected by the first bin's value, error at least `hypot(psfMagErr, spread of the curve)`; unsaturated never flagged; without extrapolation: not corrected, psfMagCorr = psfMag |
| `ApplyTestCase.testNeighboursSaturatedPixels` | Stars with saturated pixels that cannot be their own | 40 stars of 17.5-19.5 mag 2 px from saturated stars, `bcNSatCore` = 3 | all flagged in `satNotOwn`, no real saturated star flagged; psfMagCorr = psfMag and psfMagCorrErr = psfMagErr for them; the calibration still within 0.03 mag; with `ownSatMargin=None` they are corrected |
| `ApplyTestCase.testCorrectionFile` | `writeCorrectionFile` | an applied correction written to a temporary directory | reads back with `Table.read(..., format="ascii.csv", comment="#")`: the 7 columns, one row per bin, `deltaMag` = the curve |
| `ApplyTestCase.testSmoothScatter` | `smoothScatter` | 5 bins rising 0.01 mag/px with +-0.01 noise; 2 bins | the line to 6 mmag; constant beyond the ends; non-decreasing; 2 bins: the total |
| `ApplyTestCase.testCorrectedErrorIsSmooth` | `psfMagCorrErr` is one smooth function of `psfMagCorr` | 500 saturated stars with 0.1 mag extra scatter | monotonic in magnitude (no dashes); median own error 0.10 to 0.02 |
| `ApplyTestCase.testMagnitudeScatter` | `magnitudeScatter` | 4000 stars whose scatter grows 0.05 mag per mag brighter; 30 stars | the line to 0.015 mag; brighter than every group: larger still; fainter: held; at most 1 mag; too few: the total |
| `ApplyTestCase.testCorrectionScatter` | `correctionScatter` per bin | bins with 0.05 and 0.2 mag scatter and one with 3 stars | 0.05, 0.2; the thin bin gets the overall value; a floor larger than the scatter gives 0 |
| `ApplyTestCase.testNotAppliedWithoutEnoughStarsOrGaia` | Nothing corrected with too few stars or no Gaia | 6 saturated stars (fewer than two bins need); no Gaia columns | not applied, `SATCORR` "not applied ..."; the four columns still there with `psfMagCorr` = `psfMag`; reason "no Gaia columns" |

## test_compat.py

The package switched from snake_case to Rubin's camelCase names; the old names still work.

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `SnakeCaseCompatTestCase.testToCamel` | snake_case is turned into camelCase correctly | `runSessionGaia`, `_fitOne`, `PIPELINE_DEFAULTS`, `report` | leading underscores and UPPER_CASE constants are kept |
| `SnakeCaseCompatTestCase.testOldFunctionNames` | Old function names still find the renamed function | `crowd.runSessionGaia`, `pipeline.runCutoutGaia` | each is the camelCase function and a `FutureWarning` is raised; unknown names still raise `AttributeError` |
| `SnakeCaseCompatTestCase.testOldConfigKeys` | Old option names in configurations still work | `stackKwargs=dict(nUse=5)`, `seedThresholdStart`, `nCentroidRounds` | the values land in `stackKwargs["nUse"]`, `gaiaThresholdStart` and `nCentroidRounds` |

## test_runPlots.py

Writing every plot of a run, of the detector-level PSF, and of chosen tiles of a detector run.

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `SampleTilesTestCase.testCornersCentreAndEdges` | The sample tiles of a detector | the 110 tiles of a 4072 × 4000 px detector | 7 different tiles, the bottom-left and top-right corner tiles among them |
| `SampleTilesTestCase.testOneTileDetector` | A detector smaller than one tile | a 300 × 300 px detector | its single tile, once |
| `SaveRunPlotsTestCase.testWritesEveryStage` | `saveRunPlots` writes every stage and describes it | a synthetic run with two outer passes and three inner iterations | PSF models, backgrounds, outer and inner rounds and the final comparison exist; every PNG is in `index.txt`; files are numbered in order; `report.txt` exists; no figure left open |
| `SaveRunPlotsTestCase.testFailingPlotIsSkipped` | A failing plot does not stop the others | one plot function that raises, one that works | the working one is saved; the failure is listed in `index.txt` |
| `DetectorPlotsTestCase.testStampsAndDetectorPlots` | PSF-star stamps and the detector-level PSF plots | 16 synthetic stars; a catalogue with `calib_psf_*` flags; no catalogue | 5 stamps for `maxStamps=5`, none off the image; stars and stamps written with a catalogue, kernels only without |
| `FitTilesPlotsTestCase.testSampleTilesAndDetectorPlots` | `fitTiles(plots="sample")` | a synthetic 600 × 500 px detector, plot functions recorded | plots for exactly the sample tiles and one detector-level set; a second call redoes nothing |
| `FitTilesPlotsTestCase.testPlotsForAnAlreadyFittedTile` | Plots for a tile fitted without them | a finished run, then `plots=[one tile]` | only that tile is refitted and plotted |

## test_docstrings.py

| Test | What it checks | Input | Passes when |
| --- | --- | --- | --- |
| `DocstringTestCase.testNumpydoc` | Every public function, class and method has an LSST (numpydoc) docstring | all 11 modules | numpydoc's validator reports no problems (Rubin's usual exemptions; skipped if numpydoc is not installed) |
| `FunctionReferenceTestCase.testFunctionReferenceUpToDate` | The [function reference](function_reference.md) matches the docstrings | `doc/make_function_reference.py` run in memory | the generated page equals `doc/function_reference.md` (skipped if numpydoc is not installed) |
| `LicenceHeaderTestCase.testEverySourceFileHasTheLicenceHeader` | Every source file carries the LSST GPLv3 licence header | all `.py`, `.cc`, `.h`, `.sh` files (except the two `lsst` namespace stubs and the `version.py` that scons writes) | each starts with "This file is part of meas_crowd." and the GPL notice |
| `UnitTestDocTestCase.testUnitTestDocListsEveryTest` | This page is complete | the test methods of every `tests/test_*.py` | every `Class.method` appears on this page |

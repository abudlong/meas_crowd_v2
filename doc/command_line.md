# meas_crowd: whole-detector runs from the command line (USDF)

How to fit a whole detector from a terminal at USDF, without a notebook: a quick test on a few
tiles, the full run as a Slurm array, how to follow it, and what it writes.  The Python side of
the same run (`fitTiles`, `stitchTiles`, `plotDetector`) is in the
[pipeline guide](pipeline_guide.md).

## What a detector run does

1. **Fit.** The detector is cut into tiles of at most 400 px whose interiors cover it exactly:
   11 × 10 = **110 tiles** of 370–371 × 400 px for an LSSTCam science detector (4072 × 4000 px),
   named by their corner and size (`tile_x0740_y0800_371x400.fits`).  Each tile is fitted on its
   interior grown by 30 px (so stars near a tile edge are fitted together with their neighbours)
   and written to `tile_<name>.fits`.  The Slurm array splits the tiles between its tasks (25
   tasks → 4–5 tiles each).
2. **Stitch.** The tile interiors are assembled into one detector image (`detector_mosaic.fits`)
   and the tile catalogues merged into one (`detector_catalog.fits`), each source kept once.
3. **Plot.** `detector_view.png`: data | model | residual | residual/σ of the whole detector,
   `detector_zoom_centre.png` (a zoom with the sources circled) and
   `detector_gaia_comparison.png` (the merged catalogue against Gaia).

Every diagnostic plot of 7 sample tiles (corners, centre, two edge midpoints) and of the
detector-level PSF also goes to `$OUT/plots/` ([All the plots](#all-the-plots)).

The Slurm script runs the stitch and plot steps by itself once every fit task has ended.

## One-time setup

In a terminal on a USDF login node (use the same stack as for your notebooks):

```bash
source /sdf/group/rubin/sw/w_latest/loadLSST.bash
setup lsst_distrib
cd /sdf/data/rubin/user/$USER/code/build/meas_crowd     # your meas_crowd checkout
setup -k -r . && scons
```

Repeat the first three lines (and `setup -k -r .`) in every new terminal.  Run `scons` again
after updating the code.

## Where the results go

Every command takes `--out DIR`.  Without it the results go to `$MEAS_CROWD_OUT` if that is set,
else to `DEFAULT_OUT` at the top of `bin.src/crowdDetector.py`.  Each command prints the
directory it uses.  The Slurm script takes the directory from `OUT=`.

Set it once per terminal:

```bash
OUT=/sdf/home/a/abudlong/project/repo-main-logs/crowdedFields/october2026/crowded_fields/8-detector144-stellarConfig
```

`OUT=... command` on one line sets it for that command only; set it on its own line (as above)
to use `$OUT` in later commands.  A new folder per test (`..._test3`, ...) keeps runs apart.

## Pipeline settings

`crowdDetector.py fit --config NAME` (and `CONFIG=` for the Slurm script) picks the settings:

| `--config` | Settings | Use for |
| --- | --- | --- |
| `stellar` (default) | `CROWDED_STELLAR_FIELD_CONFIG`: `CROWDED_FIELD_CONFIG` with a PSF refit from less isolated stars and point sources only (no extended models) | dense stellar fields such as the bulge (detector 144 of visit 2025062100433) |
| `crowded` | `CROWDED_FIELD_CONFIG`, the settings of the runs before November 2026 | fields with galaxies, or to reproduce older runs |
| `my_config.json` | a configuration file (write one with `crowd.makeConfig(..., saveTo="my_config.json")`) | anything else |

`fit` writes the settings it used to `$OUT/config.json`.  Keep one setting per output folder:
tiles already on disk are skipped, whatever settings they were fitted with.

## All the plots

`crowdDetector.py fit --plots WHICH` (and `PLOTS=` for the Slurm script) writes every diagnostic
plot of the chosen tiles while they are fitted:

| `--plots` | Tiles |
| --- | --- |
| `sample` (default) | 7 tiles: the 4 corners, the centre, the middle of the bottom and left edges |
| `all` | all 110 tiles (adds a few minutes per tile; raise `--time` in the script) |
| `none` | no plots |
| `x0000_y0000_371x400,x1851_y2000_370x400` | these tiles (names as in `ls $OUT/tile_*`) |

`$OUT/plots/<tile name>/`, numbered in the order of the pipeline, with an `index.txt` that says
what each file shows:

| Files | What they show |
| --- | --- |
| `psfStars_passN_positions` | PSF candidates (orange) and stars used (green) by the PSF update after pass N, the resulting kernel and its radial profile |
| `psfStars_passN_stamps` | a stamp of each star that update used, and the kernel |
| `psfModels`, `psfFwhm` | the PSF kernel and its FWHM in each outer pass (the iterative PSF) |
| `backgrounds` | background entering each pass and its change from the previous pass |
| `rounds_outer`, `rounds_inner_passN` | data \| model \| residual \| residual/σ after each outer pass, and each inner iteration of pass N |
| `outerLoopSummary`, `comparePasses_NtoM` | residual std and number of sources per pass; sources gained and lost between passes, and why |
| `final_comparison`, `final_comparison_full`, `final_residual_gray` | final data \| model \| residual \| residual/σ of the tile interior and of the whole fit box; the residual in grayscale |
| `source_pages/` | per-source pages, brightest first: an overview with one box per source, then data \| model \| residual \| cross-sections per source (4 pages; `--all-source-pages` for every source) |
| `sourcePages_magnitudeSpread` | the same for 12 sources from the brightest to the faintest |
| `sourceCutouts_brightest`, `_worst`, `_faintest` | magnitude-labelled cutouts with cross-sections |
| `starZooms`, `crossSections`, `brightStarStack`, `coreExcess`, `starResidualTable` | bright-star residual diagnostics |
| `gaiaComparison` | the tile's photometry and positions against Gaia |
| `report.txt` | what each outer and inner pass did |

`$OUT/plots/detector/` (written by task 0): the detector-level PSF stars over the whole detector
(from the visit's `calib_psf_candidate` / `calib_psf_used` flags), their stamps, and the visit
PSF kernel at three places on the detector.

A plot that cannot be drawn for a tile (for example `comparePasses` when no source changed) is
listed in `index.txt` and skipped.  A chosen tile whose plots are missing is refitted on the
next submit even if its tile file exists, so `PLOTS=...` on a finished run adds the plots.

## Step 1: a quick test on a few tiles

```bash
python -u bin.src/crowdDetector.py fit 2025062100433 144 --out $OUT/test_region --region 800 1599 800 1599
python bin.src/crowdDetector.py stitch --out $OUT/test_region
python bin.src/crowdDetector.py plot --out $OUT/test_region      # writes detector_view.png
```

`--region XMIN XMAX YMIN YMAX` fits only the tiles that overlap that area (here 2 × 2 tiles).
`python -u` prints every message as it happens, so you see how far it gets.

## Step 2: the whole detector as a Slurm array

```bash
OUT=$OUT VISIT=2025062100433 DETECTOR=144 CONFIG=stellar PLOTS=sample PKG=$PWD bash examples/usdf_detector_array.sh
```

| Variable | Meaning | Default |
| --- | --- | --- |
| `VISIT`, `DETECTOR` | what to fit | 2025062100433, 144 |
| `NTASKS` | number of array tasks sharing the 110 tiles | 25 |
| `CONFIG` | pipeline settings (see [Pipeline settings](#pipeline-settings)) | `stellar` |
| `PLOTS` | tiles to write all plots for (see [All the plots](#all-the-plots)) | `sample` |
| `OUT` | output directory (created if needed) | `.../crowded_fields/8-detector144-stellarConfig` |
| `PKG` | your meas_crowd checkout | `$HOME/meas_crowd` |

Each fit task gets 1 CPU, 8 GB and 4 hours; the stitch job 16 GB and 30 minutes.  To change them,
or the partition / account (`milano`, `rubin:developers`; `sacctmgr show assoc user=$USER` lists
yours), edit the `sbatch` lines of `examples/usdf_detector_array.sh`.  Also check that its
`SETUP=` line sources the stack you use.

## Step 3: follow the run

```bash
squeue -u $USER                       # crowd_fit tasks; crowd_stitch waits (Dependency)
ls $OUT/tile_*.fits | wc -l           # finished tiles, out of 110
tail -f $OUT/logs/fit_0.log           # one task live (Ctrl-C stops watching, not the job)
sacct -u $USER -S today --format=JobID%20,JobName,State,Elapsed,MaxRSS | grep crowd
```

A task loads the visit image, the Gaia catalogue and the PSF before its first tile, so the first
tile files can take a while to appear.  To look at the tiles finished so far, stitch at any time
(missing tiles show in magenta):

```bash
python bin.src/crowdDetector.py stitch --out $OUT
python bin.src/crowdDetector.py plot --out $OUT --png $OUT/partial_view.png
```

## Step 4: restart or fill gaps

Run the same submit command again.  Tiles already on disk are skipped, so only missing ones
(after a `TIMEOUT`, `OUT_OF_MEMORY` or a failed task) are fitted, and a new stitch job follows.
`--overwrite` on `crowdDetector.py fit` refits everything.

## What you get

| File | Contents |
| --- | --- |
| `tile_<name>.fits` | one per tile, over its fit box: DATA, MODEL, RESIDUAL, RESIDUAL_SIGMA, VARIANCE, BAD and CATALOG (the tile's photometry; `owned` = inside this tile's interior) |
| `detector_mosaic.fits` | the whole detector: DATA, MODEL, RESIDUAL, RESIDUAL_SIGMA, VARIANCE, BAD, TILE (which tile each pixel came from, −1 = not fitted) |
| `detector_catalog.fits` | every source once, with the photometry and Gaia columns ([catalog_columns.md](catalog_columns.md)) |
| `detector_view.png` | data / model / residual / residual/σ of the whole detector |
| `detector_zoom_centre.png`, `detector_gaia_comparison.png` | a central zoom with the sources circled; the merged catalogue against Gaia |
| `plots/<tile name>/`, `plots/detector/` | every diagnostic plot of the plotted tiles, and the detector-level PSF ([All the plots](#all-the-plots)) |
| `config.json` | the pipeline settings of the fit |
| `logs/fit_<n>.log`, `logs/stitch.log` | one log per task and the stitch log |

DATA is the image the fit used (after the pipeline's background subtraction), RESIDUAL = DATA −
MODEL and RESIDUAL_SIGMA = RESIDUAL / √VARIANCE (NaN on bad pixels): about ±1 where the model
fits to the noise.  Tile files written before the residual images were added get them when you
next run `stitch` (nothing is refitted).

## Step 5: look at the results

```bash
# a zoom with the sources circled
python bin.src/crowdDetector.py plot --out $OUT --view 1000 1400 2000 2400 --sources --png $OUT/zoom.png
```

In Python (stack set up, or the notebook kernel):

```python
from astropy.table import Table
import lsst.meas.crowd as crowd

OUT = "/sdf/home/a/abudlong/project/repo-main-logs/crowdedFields/october2026/crowded_fields/8-detector144-stellarConfig"
cat = Table.read(f"{OUT}/detector_catalog.fits")
print(len(cat), "sources;", cat["gaiaMatch"].sum(), "matched to Gaia")
crowd.plotGaiaComparison(cat)

m = crowd.loadMosaic(OUT)                   # m["data"], m["model"], m["resid"], m["residSigma"]
crowd.plotDetector(m, view=(1000, 1400, 2000, 2400), binning=1, sources=True)
crowd.plotTile(f"{OUT}/tile_x0740_y0800_371x400.fits")      # any tile file (ls $OUT/tile_*)
```

`detector_mosaic.fits` opens in DS9.  `ds9 -multiframe $OUT/detector_mosaic.fits` loads every
extension (DATA, MODEL, RESIDUAL, RESIDUAL_SIGMA, ...) into its own frame; `ds9
"$OUT/detector_mosaic.fits[RESIDUAL]"` opens one.

## A whole visit (all detectors)

`examples/usdf_visit_array.sh` fits every detector of a visit as one Slurm array.  It asks the
Butler which detectors have a `visit_image` for the visit, writes them to `$OUT/detectors.txt`,
and gives each detector `PER_DET` one-CPU tasks that share its 110 tiles.  Results go to
`$OUT/det_NNN/`, one folder per detector, and a stitch + plot array (one task per detector)
follows once every fit task has ended.

```bash
OUT=/sdf/data/rubin/user/$USER/crowd/visit2025062100433 PKG=$PWD bash examples/usdf_visit_array.sh
```

| Variable | Meaning | Default |
| --- | --- | --- |
| `VISIT`, `REPO`, `COLL` | what to fit | 2025062100433, `dp2_prep`, `LSSTCam/runs/DRP/DP2` |
| `PER_DET` | array tasks (1 CPU each) per detector | 5 (189 detectors -> 945 tasks) |
| `MAXRUN` | most tasks running at once | 1000 |
| `CHUNK` | most tasks per job array; more tasks are split into several arrays | the cluster's `MaxArraySize` − 1 |
| `MEM` | memory per fit task | `16G` |
| `CONFIG`, `PLOTS` | as for one detector | `stellar`, `none` |
| `OUT` | output directory (required) | |
| `PKG` | your meas_crowd checkout | `$HOME/meas_crowd` |

To test on a few detectors first, write their numbers (one per line) to `$OUT/detectors.txt`
before submitting: an existing list is used instead of the Butler query.  At 8 GB per task the
memory of the whole array can limit how many tasks run at once (16 GB x 945 tasks is about
15 TB); check `MaxRSS` in `sacct` on a test detector and set `MEM=` just above the largest
(8 GB was too little for detector 94: `exit 137` and `oom_kill` in the log).  Resubmitting the
same command fits only the missing tiles.

**Run times.**  Every fit and stitch task records its start and end time and exit code in
`$OUT/timing/`, and a last job writes `$OUT/logs/visit_timing.log`:

* per detector: fit wall time (first fit task start to last fit task end), CPU time summed over
  its tasks, stitch time, their total, the number of tiles written and of failed tasks;
* for the whole visit: wall time from the first task start to the last task end, and from
  submission (including the queue wait), the CPU time of all tasks in core-hours, the fastest,
  median and slowest detector, and a list of incomplete or failed detectors.

`python examples/visit_timing.py $OUT --per-det 5` rewrites the log at any time, also while the
run is going.  `examples/inspect_visit_run.ipynb` (LSST kernel; set `OUT` and `MEAS_CROWD` in its
first cell) shows the status of every detector and why tiles failed, the run times and an
estimate for a full visit, a detector's images and per-tile fit quality, the catalogue against
Gaia, single tiles, and all detectors side by side.  `examples/compare_tile_runs.ipynb` compares two runs of the same
tiles (e.g. the visit run against a refit of a few tiles with other settings): sources, time and
residual/σ per tile, the sources only one run has, zooms on the saturated stars, and the source
density against distance from them (fake sources on rings, spikes and halos show as an excess).  A resubmission clears `$OUT/timing/`, so the log then times the resubmitted run
only (tiles already on disk are skipped and take no time).

## Any set of visits and detectors

`examples/usdf_runs.sh` fits any list of (visit, detector) pairs in one submission, sharing a core
budget between them.  Give the runs on the command line as `VISIT:DET`, `VISIT:DET,DET,...` or
`VISIT:all` (every detector with a `visit_image`, from the Butler), and/or in a file with one
`VISIT DETECTOR` per line (`-f runs.txt`; `#` starts a comment):

```bash
OUT=/sdf/data/rubin/user/$USER/crowd/det116 PKG=$PWD bash examples/usdf_runs.sh 2025071900127:116 2025071900175:116
OUT=... PKG=$PWD bash examples/usdf_runs.sh -f runs.txt 2025062100433:144
DRY_RUN=1 OUT=... PKG=$PWD bash examples/usdf_runs.sh ...      # print the plan, submit nothing
```

Each run gets `PER_RUN` one-CPU fit tasks, by default `min(110, CORES / number of runs)`.  Two
runs at `CORES=1000` get 110 tasks each (one tile per task, 220 cores); 189 runs get 5 each (945
cores).  At most `CORES` fit tasks run at once.  The run list goes to `$OUT/runs.txt`, the results
to `$OUT/visit<VISIT>_det<DDD>/` (same files as a single-detector run, with the logs in its
`logs/`), and a stitch + plot task per run follows the fits.  Submitting the same command again
fits only the missing tiles.

Follow the runs with `examples/check_runs.py` (Python 3 only, no stack needed), one line per run:

```bash
python3 examples/check_runs.py $OUT                  # once
watch -n 60 python3 examples/check_runs.py $OUT      # refresh every minute
```

```text
visit          det  tasks done/run/wait/fail  state        elapsed    tiles stitched last log line
2025071900127  116  37/73/0/0 of 110          fitting      1:12:05   37/110 no       ...
```

It takes the task states from Slurm (job ids in `$OUT/jobs/submitted.txt`) and otherwise from
the logs, and lists the logs of failed tasks.

When the runs are done, `examples/run_analysis.ipynb` (set `OUT` in its settings cell) shows how
well the fit did: inventory and depth, the whole detector and the full stitched image (data \|
model \| residual), fit quality per tile, the visit image's mask planes, cutouts with and without
the sources circled, single-star stamps, colour-magnitude diagrams (between bands, against Gaia,
and against another catalogue such as DAOPHOT or the LSST pipeline, with the colours compared star
by star), puff and spur diagrams, and repeat visits in the same band.  It reads only the output
files; an LSST kernel adds the band lookup, the pipeline's catalogue and the mask planes from the
Butler (otherwise set `BANDS`, `REF_FILES` and `MASK_FILES`).

| Variable | Meaning | Default |
| --- | --- | --- |
| `OUT` | output directory (required) | |
| `CORES` | most fit tasks (1 CPU each) running at once; sets `PER_RUN` | 1000 |
| `PER_RUN` | fit tasks per run, to override the share | `min(110, CORES / runs)` |
| `MEM`, `TIME` | memory and time limit per fit task | `16G`; 1 h per 3 tiles of a task, at least 2 h |
| `CONFIG`, `PLOTS` | as for one detector | `stellar`, `sample` |
| `REPO`, `COLL` | Butler repository and collection | `dp2_prep`, `LSSTCam/runs/DRP/DP2` |
| `PKG`, `STACK` | your meas_crowd checkout; the `loadLSST.bash` it was built with | `$HOME/meas_crowd`, `w_latest` |
| `PARTITION`, `ACCOUNT` | Slurm partition and account | `milano`, `rubin:developers` |
| `CHUNK` | most tasks per job array | the cluster's `MaxArraySize` − 1 |
| `DRY_RUN` | `1` prints the sbatch commands without submitting | 0 |

## Comparing settings across the detector

Before changing the settings of a whole-detector run, compare old and new settings on tiles
spread across the detector (corners, centre, an edge) with `examples/validate_settings.py`.
Each (settings, tile) pair is one Slurm array task, and a compare job follows:

```bash
OUT=/sdf/data/rubin/user/$USER/crowdedFields/october2026/validate PKG=$PWD bash examples/usdf_validate.sh
```

`$OUT/validation_summary.txt` (and `.csv`) lists, per tile and settings, the robust σ of
residual/σ, the number of sources and of extended sources, the median aperture − PSF magnitude
and the scatter and offset with respect to Gaia; `$OUT/figures/<tile>_<settings>.png` shows
each fit.  Edit `SETTINGS` and `POINTS` at the top of the script to test other settings or other
places; `python examples/validate_settings.py list` prints the tasks.

## Command reference

```text
crowdDetector.py fit    VISIT DETECTOR [--out DIR] [--tile 400] [--pad 30]
                        [--region XMIN XMAX YMIN YMAX] [--task-index K --n-tasks N]
                        [--repo dp2_prep] [--collection LSSTCam/runs/DRP/DP2]
                        [--visit-image-collections COLLECTIONS]  (default: --collection)
                        [--max-outer 3] [--max-inner 15] [--config stellar|crowded|FILE]
                        [--plots sample|all|none|TILE,TILE] [--all-source-pages] [--overwrite]
crowdDetector.py stitch [--out DIR]
crowdDetector.py plot   [--out DIR] [--view XMIN XMAX YMIN YMAX] [--png FILE]
                        [--no-tiles] [--sources]
```

- `--task-index` / `--n-tasks` default to the Slurm array variables, so inside an array each
  task picks its own share of the tiles.
- The command line always uses the visit's own PSF (`psfSource="visit"`); the pipeline
  settings come from `--config` (default `stellar`).

## Troubleshooting

| What you see | What it means / what to do |
| --- | --- |
| `mkdir: cannot create directory '.../lsst-scipipe-.../.cargo': Permission denied` at the top of every log | Printed by the stack's environment setup, not by meas_crowd; harmless. |
| A log shows nothing after that line | Python's output is buffered: the script sets `PYTHONUNBUFFERED=1` so lines appear as they are printed (add it to an older copy of the script's `SETUP=` line).  Check `squeue` / `sacct`: if the task is `RUNNING`, it is working. |
| `ls $OUT/tile_*.fits` finds nothing | Check `echo $OUT` first: set on the submit line only, `OUT` is empty in your shell afterwards.  Otherwise the first tiles may still be running. |
| Task state `TIMEOUT` or `OUT_OF_MEMORY` | Resubmit (finished tiles are kept); raise `--time` or `--mem` in the script if it happens again. |
| Task `FAILED`, or a Python traceback in a log | The last ~30 lines of that log say why. |
| A task runs for hours with 0 tiles | Possibly stuck on the Gaia catalogue: without a Butler refcat the code asks the ESA archive over the internet, which compute nodes may not reach.  Run the Step 1 test in a terminal to see where it stops. |

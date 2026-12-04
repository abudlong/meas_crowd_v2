# USDF cheat sheet: build, test, run, check

The commands used to test meas_crowd at USDF, in order.  Paths are the ones of the
det116 runs (visits 2025071900127 = g, 2025071900175 = r); change them for other runs.

## 0. Every new terminal

```bash
source /sdf/group/rubin/sw/w_latest/loadLSST.bash   # the stack you built with
setup lsst_distrib
cd /sdf/data/rubin/user/$USER/code/build/meas_crowd_v2
setup -k -r .

export PKG=$PWD                                       # usdf_runs.sh looks in $HOME/meas_crowd otherwise
export CF=/sdf/data/rubin/user/$USER/crowd
```

The message `mkdir: cannot create directory '.../.cargo': Permission denied` comes from the
shared conda environment and is harmless.

## 1. Update the code, build, unit tests

```bash
git pull                                   # or: git am some.patch  /  git apply some.patch
scons                                      # build (also runs the tests)
cd tests && PYTHONPATH=../python MPLBACKEND=Agg python -m pytest -q . ; cd ..   # tests only
```

Every new test must be described in `doc/unit_tests.md` (`test_docstrings.py` checks).
Do not change the code while jobs are queued: each array task loads the code when it starts.

## 2. One tile, interactively (minutes)

Fits one tile with every diagnostic plot into a scratch folder.  `--region X X Y Y` picks the tile
whose interior starts at (X, Y), with the same name as in the full run.  Without
`--no-psf-fallback`, a tile whose own PSF fails the check is refitted with the visit PSF
(look for "failed the check" in the output).

```bash
srun -p milano -A rubin:developers -c 1 --mem 16G -t 1:00:00 \
  python bin.src/crowdDetector.py fit 2025071900175 116 --out $CF/debug_x1489_y0364 \
  --region 1489 1489 364 364 --plots x1489_y0364_373x364 --n-tasks 1 --task-index 0 --n-jobs 1 \
  --config stellar
# plots: $CF/debug_x1489_y0364/plots/x1489_y0364_373x364/  (index.txt lists them)
```

Options: `--no-psf-fallback`, `--psf-fallback-ap-psf 0.1`, `--psf-fallback-fwhm-ratio 1.3`,
`--config stellar|crowded|fast|file.json`.

## 3. Whole detectors with Slurm

```bash
TEST=$CF/det116_fallback_test                                         # a NEW folder per test
DRY_RUN=1 OUT=$TEST bash examples/usdf_runs.sh 2025071900175:116      # the plan only
OUT=$TEST bash examples/usdf_runs.sh 2025071900175:116                # submit -- ONCE
```

Run forms: `VISIT:DET`, `VISIT:DET,DET`, `VISIT:all` (every detector), `-f runs.txt`.  Settings in
front of the command: `CONFIG=` (default `stellar`), `CORES=1000`, `MEM=16G`, `TIME=`, `PLOTS=sample`.
Running the same command again fits only the missing tiles and stitches again.

## 4. Follow the runs

```bash
squeue -u $USER                                                        # still queued / running?
python3 examples/check_runs.py $TEST                                   # one line per run
for d in $TEST/visit*_det*; do echo "$(basename $d): $(ls $d/tile_*.fits | wc -l)/121 tiles"; done
for d in $TEST/visit*_det*; do echo "== $(basename $d)"; \
  grep -av cargo $(ls -t $d/logs/fit_*.log | head -1) | tr -d '\000' | tail -n 1; done   # last log line
sacct -u $USER -S today -X -o JobID,JobName%15,State,Elapsed | grep -v COMPLETED          # failures
```

An LSSTCam detector has 121 tiles (11 x 11 of about 373 x 364 px).  Finished = no jobs in
`squeue`, 121 tiles per run, `detector_catalog.fits` newer than the last tile.

**Submitted twice by mistake?**  Cancel the second set of arrays and its stitch job:

```bash
squeue -u $USER -n crowd_stitch -o "%.10i %.15j %.10T %E"   # the stitch job whose dependency is the 2nd set
scancel FIT_ID_1 FIT_ID_2 FIT_ID_3 STITCH_ID
```

## 5. Check the results

```bash
python examples/check_tiles.py $TEST          # per run: medians, PSF kept, tiles that stand out
python examples/check_tiles.py $TEST --all    # every tile
grep -ah "failed the check\|-> keeping\|visit-PSF refit failed\|PSF check skipped" \
  $TEST/visit*_det*/logs/fit_*.log            # what the PSF fallback did
grep -H '"refitPsf"' $TEST/visit*_det*/config.json   # "piff": tiles fit their own PSF (fallback active)
```

What good looks like (det116): median FWHM about 6.6 px (g) / 5.9 px (r), median ap - PSF within
a few mmag of 0, robust sigma of residual/sigma about 1-1.5.  Expected for the r-band fallback
test: `PSF kept: tile 116, visit 5`, the visit ones being x1489_y0364, x1489_y1820,
x2234_y3640, x3351_y1092 and x3724_y1092.  The two cluster-core tiles at y0728 have a high sigma in
both bands (crowding, not the PSF).

## 6. The analysis notebook

`examples/run_analysis.ipynb` (LSST kernel).  Set `OUT` and `BANDS` in the settings cell, run all.
For the fallback test also `EXPECTED_FALLBACK` (prints PASS / CHECK) and `COMPARE_TILE_DIRS`
(draws each refitted tile next to an earlier version).  Figures and `summary.csv` go to `OUT/analysis`.

## 7. Refit tiles by hand (only if the automatic fallback did not fix them)

```bash
D=$CF/det116/visit2025071900175_det116
mkdir -p $D/rejected_tiles/manual
mv -v $D/tile_x1489_y0364_373x364.fits $D/rejected_tiles/manual/      # nothing is deleted
# the visit PSF for these tiles only (the run's other tiles keep theirs):
python -c "import json; c=json.load(open('$D/config.json')); c['refitPsf']=False; json.dump(c, open('$CF/config_visitpsf.json','w'), indent=1)"
CONFIG=$CF/config_visitpsf.json OUT=$CF/det116 bash examples/usdf_runs.sh 2025071900175:116
```

`fit` writes the configuration it used to the run's `config.json`, so after such a refit copy
the original back (`cp config_original.json config.json`) to keep the record right.

## 7b. Try settings on one tile (saturated stars against Gaia)

Pick a tile with many saturated stars (the `tile` column of `detector_catalog.fits`, stars with
`bcNSatCore > 0`), then refit it once per setting and compare its saturated stars with Gaia:

```bash
RUN=$CF/det116_fallback_test/visit2025071900175_det116 TILE=x1489_y0364 bash examples/sat_tile_tests.sh
python examples/sat_compare.py $CF/det116_fallback_test/sat_tests_x1489_y0364     # when the jobs end
```

Variants (each one change to the run's `config.json`): `base`, `nearsat07`, `nearsat05`, `grow4`,
`extfar`, `extnear` (and, when asked, `wingsfar`, `nowings`); `VARIANTS="base grow4"` picks some.

## 7c. The same settings on a whole detector (hundreds of saturated stars)

One full run per setting (each like a normal usdf_runs.sh run), linked with the finished run as `base`:

```bash
RUN=$CF/det116_fallback_test/visit2025071900175_det116 bash examples/sat_detector_tests.sh   # DRY_RUN=1 first
```

Default `VARIANTS="grow4 nearsat05 extfar"`.  When all are stitched, set `SAT_TEST_DIR` in the last
section of `delta_mag_check.ipynb` to the printed comparison folder
(`$CF/sat_compare_2025071900175_det116`) and run it.

## 8. Things that bit us

* Submit each command once; check `squeue` before submitting again.
* `PKG` must point at the built checkout (`export PKG=$PWD` in it).
* A log may look binary (`grep: ... binary file matches`) when two submissions wrote to it:
  use `grep -a` and `tr -d '\000'`.
* The fit has no randomness: refitting a tile with the same settings gives the same result.
* Use a new `OUT` folder for each test, so earlier results and logs stay as they were.

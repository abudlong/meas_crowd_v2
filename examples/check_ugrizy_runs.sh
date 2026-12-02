#!/bin/bash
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

# Status of the runs submitted by submit_ugrizy_runs.sh: one line per band.
#
#   bash check_ugrizy_runs.sh            # once
#   watch -n 60 bash check_ugrizy_runs.sh    # refresh every minute (Ctrl-C to stop)
#
# job state: PENDING (waiting in the queue), RUNNING, COMPLETED, FAILED, TIMEOUT, OUT_OF_MEMORY, ...
# tiles: tile files written so far, out of ~110 for an LSSTCam science detector
# stitched: detector_catalog.fits exists (the run is finished)
OUT_ROOT=${OUT_ROOT:-/sdf/data/rubin/user/$USER/crowdedFields/ugrizy_overlap}
RUNS="$OUT_ROOT/runs.txt"
[[ -f "$RUNS" ]] || { echo "no $RUNS: set OUT_ROOT to the folder submit_ugrizy_runs.sh used" >&2; exit 1; }

printf "%-4s %-10s %-14s %-11s %-6s %-8s %s\n" band job state elapsed tiles stitched "last log line"
grep -v '^#' "$RUNS" | while read -r band visit det out config; do
    log=$(ls -t "$out"/logs/run_*.log 2>/dev/null | head -1)
    job=-; state="not started"; elapsed=-
    if [[ -n "$log" ]]; then
        job=$(basename "$log" .log); job=${job#run_}
    else
        # no log yet: the job is still queued; find it by name
        job=$(squeue -u "$USER" -h -n "crowd_$band" -o %i 2>/dev/null | head -1)
        job=${job:--}
    fi
    if [[ "$job" != "-" ]] && command -v sacct >/dev/null; then
        read -r state elapsed < <(sacct -j "$job" -X -n -o State%14,Elapsed%11 2>/dev/null | head -1)
        state=${state:-unknown}; elapsed=${elapsed:--}
    fi
    tiles=$(ls "$out"/tile_*.fits 2>/dev/null | wc -l)
    stitched=no; [[ -f "$out/detector_catalog.fits" ]] && stitched=yes
    last="-"
    [[ -n "$log" ]] && last=$(grep -v -e '^\s*$' -e 'cargo' "$log" | tail -1 | cut -c1-70)
    printf "%-4s %-10s %-14s %-11s %-6s %-8s %s\n" "$band" "$job" "$state" "$elapsed" "$tiles" "$stitched" "$last"
done

# any Python errors in the logs?
errs=$(grep -l -e 'Traceback' -e 'Error:' "$OUT_ROOT"/*/logs/run_*.log 2>/dev/null)
if [[ -n "$errs" ]]; then
    echo; echo "logs with errors (see the last lines of each):"; echo "$errs" | sed 's/^/  /'
fi

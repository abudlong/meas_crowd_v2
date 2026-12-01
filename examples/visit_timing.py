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

"""Summarise the run times of a whole-visit run (examples/usdf_visit_array.sh).

    python examples/visit_timing.py OUT [--log OUT/logs/visit_timing.log]

Reads the OUT/timing/*.txt records that every fit and stitch task writes, one line each::

    fit    DETECTOR TASK START END EXITCODE      (START, END: Unix seconds)
    stitch DETECTOR START END EXITCODE
    submit START                                 (OUT/timing/submit.txt)

and writes, per detector, the fit wall time (first fit task start -> last fit task end), the
CPU time summed over its tasks, the stitch time and their sum, and for the whole visit the wall
time from submission and from the first task start to the last task end.  Run by the
summary job of the script; it can be rerun by hand at any time (also on a partial run).
"""
import argparse
import glob
import os
import sys
import time
from collections import defaultdict


def _fmt(sec):
    """Seconds -> 'H:MM:SS'."""
    if sec is None:
        return "-"
    sec = int(round(sec))
    return f"{sec // 3600}:{sec % 3600 // 60:02d}:{sec % 60:02d}"


def _when(t):
    return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(t)) if t is not None else "-"


def readRecords(out):
    """OUT/timing/*.txt -> (submit time or None, {det: [fit records]}, {det: stitch record})."""
    submit, fits, stitches = None, defaultdict(list), {}
    for path in sorted(glob.glob(os.path.join(out, "timing", "*.txt"))):
        with open(path) as fh:
            for line in fh:
                w = line.split()
                if not w:
                    continue
                if w[0] == "submit":
                    submit = int(w[1])
                elif w[0] == "fit" and len(w) == 6:
                    fits[int(w[1])].append(dict(task=int(w[2]), start=int(w[3]), end=int(w[4]),
                                                rc=int(w[5])))
                elif w[0] == "stitch" and len(w) == 5:
                    stitches[int(w[1])] = dict(start=int(w[2]), end=int(w[3]), rc=int(w[4]))
    return submit, fits, stitches


def summarise(out, perDet=None):
    submit, fits, stitches = readRecords(out)
    detFile = os.path.join(out, "detectors.txt")
    dets = ([int(x) for x in open(detFile).read().split()] if os.path.exists(detFile)
            else sorted(set(fits) | set(stitches)))
    lines = [f"meas_crowd whole-visit timing  ({out})",
             f"written {_when(time.time())}", ""]
    hdr = (f"{'det':>4} {'tasks':>7} {'failed':>6} {'tiles':>5} {'fit start':>19} "
           f"{'fit wall':>9} {'fit CPU':>9} {'stitch':>8} {'det total':>9}")
    lines += [hdr, "-" * len(hdr)]
    allStart, allEnd, cpuTotal, detTotals, problems = [], [], 0.0, [], []
    for det in dets:
        recs = fits.get(det, [])
        st = stitches.get(det)
        nFail = sum(r["rc"] != 0 for r in recs) + (st is not None and st["rc"] != 0)
        nTiles = len(glob.glob(os.path.join(out, f"det_{det:03d}", "tile_*.fits")))
        fitWall = fitCpu = start = None
        if recs:
            start = min(r["start"] for r in recs)
            fitWall = max(r["end"] for r in recs) - start
            fitCpu = sum(r["end"] - r["start"] for r in recs)
            cpuTotal += fitCpu
            allStart.append(start)
            allEnd.append(max(r["end"] for r in recs))
        stitchT = st["end"] - st["start"] if st else None
        if st:
            allStart.append(st["start"])
            allEnd.append(st["end"])
            cpuTotal += stitchT
        total = (fitWall or 0) + (stitchT or 0) if (recs or st) else None
        if total is not None and recs and st:
            detTotals.append((total, det))
        nTasks = f"{len(recs)}/{perDet}" if perDet else str(len(recs))
        lines.append(f"{det:>4} {nTasks:>7} {nFail:>6} {nTiles:>5} {_when(start):>19} "
                     f"{_fmt(fitWall):>9} {_fmt(fitCpu):>9} {_fmt(stitchT):>8} {_fmt(total):>9}")
        if (perDet and len(recs) < perDet) or not st or nFail:
            problems.append(det)

    lines += ["", "columns: fit wall = first fit task start -> last fit task end of the detector;",
              "fit CPU = run time summed over its tasks (1 CPU each); stitch = its stitch task;",
              "det total = fit wall + stitch.", ""]
    lines.append("WHOLE VISIT")
    lines.append(f"  detectors listed            {len(dets)}")
    lines.append(f"  detectors complete          {len(dets) - len(problems)}")
    lines.append(f"  submitted                   {_when(submit)}")
    lines.append(f"  first task started          {_when(min(allStart) if allStart else None)}")
    lines.append(f"  last task ended             {_when(max(allEnd) if allEnd else None)}")
    if allStart:
        lines.append(f"  wall time (first start -> last end)   {_fmt(max(allEnd) - min(allStart))}")
    if submit and allEnd:
        lines.append(f"  wall time (submission -> last end, incl. queue wait)   "
                     f"{_fmt(max(allEnd) - submit)}")
    lines.append(f"  CPU time summed over all tasks         {_fmt(cpuTotal)}  "
                 f"({cpuTotal / 3600:.1f} core-hours)")
    if detTotals:
        detTotals.sort()
        med = detTotals[len(detTotals) // 2][0]
        lines.append(f"  per-detector total: fastest {_fmt(detTotals[0][0])} (det {detTotals[0][1]}), "
                     f"median {_fmt(med)}, slowest {_fmt(detTotals[-1][0])} (det {detTotals[-1][1]})")
    if problems:
        lines.append(f"  INCOMPLETE OR FAILED detectors ({len(problems)}): "
                     + " ".join(str(d) for d in problems))
        lines.append("  (see logs/fit_*.log and logs/stitch_*.log; resubmitting fits only missing tiles)")
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", help="output directory of the visit run")
    ap.add_argument("--log", default=None, help="file to write (default OUT/logs/visit_timing.log)")
    ap.add_argument("--per-det", type=int, default=None, help="fit tasks per detector (PER_DET)")
    args = ap.parse_args()
    text = summarise(args.out, args.per_det)
    log = args.log or os.path.join(args.out, "logs", "visit_timing.log")
    os.makedirs(os.path.dirname(log), exist_ok=True)
    with open(log, "w") as fh:
        fh.write(text)
    sys.stdout.write(text)
    print(f"written to {log}")


if __name__ == "__main__":
    main()

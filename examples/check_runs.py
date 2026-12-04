#!/usr/bin/env python3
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

"""Status of the runs submitted by examples/usdf_runs.sh: one line per (visit, detector).

    python3 examples/check_runs.py OUT                 # once (or OUT=... python3 examples/check_runs.py)
    watch -n 60 python3 examples/check_runs.py OUT     # refresh every minute (Ctrl-C stops watching)

Needs only Python 3 (no stack).  Columns:

* tasks: fit tasks done / running / waiting / failed, out of the run's PER_RUN;
* state: waiting, fitting, stitching, done, or FAILED;
* elapsed: from the first fit task's start to now (to the last task's end once the run is done);
* tiles: tile files written so far, out of ~110 for an LSSTCam science detector;
* stitched: detector_catalog.fits exists;
* last log line: of the run's most recently written fit log.

The task states come from Slurm (squeue / sacct) when OUT/jobs/submitted.txt lists the job ids
(written by usdf_runs.sh), and otherwise from the logs alone.  From the logs alone a task killed
by Slurm (TIMEOUT, OUT_OF_MEMORY) looks running while other crowd_fit tasks are in the queue.
"""

import glob
import os
import re
import subprocess
import sys
import time
from collections import defaultdict

NTILES = int(os.environ.get("NTILES", 110))
DONE_STATES = {"COMPLETED"}
LIVE_STATES = {"RUNNING", "COMPLETING", "CONFIGURING", "SUSPENDED", "STAGE_OUT"}
WAIT_STATES = {"PENDING", "REQUEUED", "REQUEUE_HOLD", "RESV_DEL_HOLD"}


def _run(cmd):
    try:
        return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                              universal_newlines=True, timeout=60).stdout
    except (OSError, subprocess.SubprocessError):
        return ""


def _fmt(sec):
    if sec is None:
        return "-"
    sec = int(sec)
    return f"{sec // 3600:d}:{sec % 3600 // 60:02d}:{sec % 60:02d}"


def readSubmitted(out):
    """OUT/jobs/submitted.txt -> (perRun or None, [(name, jobId, offset)])."""
    path = os.path.join(out, "jobs", "submitted.txt")
    perRun, jobs = None, []
    if os.path.exists(path):
        for line in open(path):
            w = line.split()
            if len(w) == 2 and w[0] == "per_run":
                perRun = int(w[1])
            elif len(w) == 3:
                jobs.append((w[0], w[1].split(";")[0], int(w[2])))
    return perRun, jobs


def slurmStates(jobs):
    """{(name, global task index): state} for the array tasks of these jobs."""
    if not jobs:
        return {}
    offset = {jid: (name, off) for name, jid, off in jobs}
    ids = ",".join(offset)
    states = {}
    # finished (and running) tasks; pending tasks of an array show as one '[...]' line: skipped
    for line in _run(["sacct", "-X", "-n", "-P", "-j", ids, "-o", "JobID,State"]).splitlines():
        m = re.match(r"^(\d+)_(\d+)\|(\S+)", line)
        if m and m.group(1) in offset:
            name, off = offset[m.group(1)]
            states[(name, off + int(m.group(2)))] = m.group(3).rstrip("+")
    # the queue: running and pending tasks, one line each (-r)
    for line in _run(["squeue", "-h", "-r", "-j", ids, "-o", "%F %K %T"]).splitlines():
        w = line.split()
        if len(w) == 3 and w[0] in offset and w[1].isdigit():
            name, off = offset[w[0]]
            states[(name, off + int(w[1]))] = w[2]
    return states


def fitLogInfo(path):
    """(task count from the log or None, exit code or None) of one fit log."""
    perRun, rc = None, None
    try:
        text = open(path, errors="replace").read()
    except OSError:
        return None, None
    m = re.search(r"task \d+ of (\d+)", text)
    if m:
        perRun = int(m.group(1))
    m = re.search(r"task \d+: exit (\d+)", text)
    if m:
        rc = int(m.group(1))
    return perRun, rc


def lastLine(path, width=60):
    try:
        lines = open(path, errors="replace").read().splitlines()
    except OSError:
        return "-"
    for line in reversed(lines):
        if line.strip() and "cargo" not in line:
            return line.strip()[:width]
    return "-"


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("OUT", "")
    if not out or out in ("-h", "--help"):
        print(__doc__)
        sys.exit(0 if out else 1)
    runFile = os.path.join(out, "runs.txt")
    if not os.path.exists(runFile):
        sys.exit(f"no {runFile}: give the OUT folder usdf_runs.sh used")
    runs = [tuple(line.split()[:2]) for line in open(runFile) if line.split()]

    perRun, jobs = readSubmitted(out)
    states = slurmStates(jobs)
    queueHasFits = bool(_run(["squeue", "-h", "-u", os.environ.get("USER", ""), "-n", "crowd_fit",
                              "-o", "%i"]).strip())
    now = time.time()

    hdr = (f"{'visit':<14} {'det':>3}  {'tasks done/run/wait/fail':<25} {'state':<10} "
           f"{'elapsed':>9} {'tiles':>8} {'stitched':<8} last log line")
    print(hdr)
    print("-" * len(hdr))
    totTiles = totDone = totTasks = 0
    failedLogs = []
    for r, (visit, det) in enumerate(runs):
        d = os.path.join(out, f"visit{visit}_det{int(det):03d}")
        logs = {}
        for path in glob.glob(os.path.join(d, "logs", "fit_*.log")):
            m = re.search(r"fit_(\d+)\.log$", path)
            if m:
                logs[int(m.group(1))] = path
        n = perRun
        if n is None:                      # older submission: the task count from a log
            for path in logs.values():
                n = fitLogInfo(path)[0] or n
        n = n or max(list(logs) + [-1]) + 1

        count = defaultdict(int)
        for k in range(n):
            st = states.get(("crowd_fit", r * n + k)) if perRun else None
            log = logs.get(k)
            rc = fitLogInfo(log)[1] if log else None
            if st in DONE_STATES or (st is None and rc == 0):
                count["done"] += 1
            elif st in LIVE_STATES or (st is None and log and rc is None and queueHasFits):
                count["run"] += 1
            elif st in WAIT_STATES or (st is None and not log):
                count["wait"] += 1
            else:                          # FAILED, TIMEOUT, OUT_OF_MEMORY, CANCELLED, exit != 0
                count["fail"] += 1
                why = st or ("exit %s" % rc if rc is not None else "killed?")
                failedLogs.append(f"{log}  ({why})" if log else
                                  f"visit {visit} det {det} task {k}: {why}, no log "
                                  f"(see {out}/logs/slurm/)")

        tiles = len(glob.glob(os.path.join(d, "tile_*.fits")))
        stitched = os.path.exists(os.path.join(d, "detector_catalog.fits"))
        stitchLog = os.path.join(d, "logs", "stitch.log")
        if count["fail"]:
            state = "FAILED"
        elif count["done"] == n and n > 0:
            state = "done" if stitched else ("stitching" if os.path.exists(stitchLog) else "fitted")
        elif count["run"] or count["done"]:
            state = "fitting"
        else:
            state = "waiting"

        mtimes = [os.path.getmtime(p) for p in logs.values()]
        ctimes = [os.stat(p).st_ctime for p in logs.values()]
        elapsed = None
        if logs:
            start = min(min(ctimes), min(mtimes))
            end = max(mtimes) if state in ("done", "fitted", "FAILED") and not count["run"] else now
            elapsed = end - start
        recent = max(logs.values(), key=os.path.getmtime) if logs else None
        last = lastLine(recent) if recent else "-"

        tasks = f"{count['done']}/{count['run']}/{count['wait']}/{count['fail']} of {n}"
        print(f"{visit:<14} {det:>3}  {tasks:<25} {state:<10} {_fmt(elapsed):>9} "
              f"{tiles:>4}/{NTILES:<3} {'yes' if stitched else 'no':<8} {last}")
        totTiles += tiles
        totDone += count["done"]
        totTasks += n

    print(f"\n{len(runs)} run(s): {totTiles}/{len(runs) * NTILES} tiles, "
          f"{totDone}/{totTasks} fit tasks done")
    if not jobs:
        print("(task states from the logs only: resubmit with the current usdf_runs.sh for Slurm states)")
    if failedLogs:
        print("\nfailed tasks (see the last lines of each log; resubmitting fits only missing tiles):")
        for line in failedLogs[:20]:
            print("  " + line)
        if len(failedLogs) > 20:
            print(f"  ... {len(failedLogs) - 20} more")


if __name__ == "__main__":
    main()

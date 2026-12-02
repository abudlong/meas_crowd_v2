#!/usr/bin/env python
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

"""Run a command-line Python script with a "heartbeat" in its log.

    python crowd_heartbeat.py [--every SECONDS] SCRIPT.py ARGS...

Runs SCRIPT.py exactly as `python SCRIPT.py ARGS...` would, and every SECONDS (default 120) prints
one line to the log:

    [heartbeat 14:32:05 | 0:12:40 elapsed | memory 5.3 GB | 37 tile files | in: fitTiles > _runTiles]

* memory: this process plus its tile workers (proportional set size, from /proc: memory the
  forked workers share with the main process is counted once)
* tile files: tile_*.fits in the --out directory of the command, if it has one
* in: where the main program is right now (its innermost functions), so a long silent phase shows
  what it is doing: loading the visit image, reading Gaia, fitting, ...

Every 10th heartbeat also prints the full call stack.  Nothing in the pipeline is changed.
"""
import os
import runpy
import sys
import sysconfig
import threading
import time
import traceback


def _memGb(pid):
    # memory of a process and all its descendants [GB]: proportional set size (shared pages split
    # between the processes sharing them, so forked workers are not double-counted), else resident
    total, todo, seen = 0, [pid], set()
    while todo:
        p = todo.pop()
        if p in seen:
            continue
        seen.add(p)
        try:
            try:
                total += sum(int(line.split()[1]) * 1024 for line in open(f"/proc/{p}/smaps_rollup")
                             if line.startswith("Pss:"))
            except OSError:
                total += sum(int(line.split()[1]) * 1024 for line in open(f"/proc/{p}/status")
                             if line.startswith("VmRSS:"))
            for t in os.listdir(f"/proc/{p}/task"):
                for c in open(f"/proc/{p}/task/{t}/children").read().split():
                    todo.append(int(c))
        except (OSError, ValueError):
            pass
    return total / 1e9


def _outDir(argv):
    for k, a in enumerate(argv):
        if a == "--out" and k + 1 < len(argv):
            return argv[k + 1]
        if a.startswith("--out="):
            return a.split("=", 1)[1]
    return None


_STDLIB = (sysconfig.get_paths()["stdlib"], sysconfig.get_paths()["platstdlib"])


def _where(frame, depth=4):
    # the innermost functions of the program, outermost first ("a > b > c"), skipping Python's own
    # library (multiprocessing, threading, ...) so the pipeline's functions show
    names = []
    while frame is not None:
        f = frame.f_code.co_filename
        library = (f.startswith(_STDLIB) and "site-packages" not in f) or f.startswith("<frozen")
        if not library and f != __file__:
            names.append(frame.f_code.co_name)
        frame = frame.f_back
    names = [n for n in names if n not in ("<module>", "main")]
    return " > ".join(reversed(names[:depth])) or "(starting)"


def _beat(every, outDir, mainId, t0, stop):
    n = 0
    pid = os.getpid()
    while not stop.wait(every):
        n += 1
        frame = sys._current_frames().get(mainId)
        tiles = "-"
        if outDir and os.path.isdir(outDir):
            tiles = sum(f.startswith("tile_") and f.endswith(".fits") for f in os.listdir(outDir))
        el = int(time.time() - t0)
        print(f"[heartbeat {time.strftime('%H:%M:%S')} | {el // 3600}:{el // 60 % 60:02d}:{el % 60:02d} elapsed | "
              f"memory {_memGb(pid):.1f} GB | {tiles} tile files | in: {_where(frame)}]", flush=True)
        if n % 10 == 0 and frame is not None:
            print("[heartbeat: full call stack]\n" + "".join(traceback.format_stack(frame)), flush=True)


def main():
    args = sys.argv[1:]
    every = 120.0
    if args[:1] == ["--every"]:
        every, args = float(args[1]), args[2:]
    if not args:
        sys.exit(__doc__)
    script = args[0]
    t0 = time.time()
    stop = threading.Event()
    th = threading.Thread(target=_beat, args=(every, _outDir(args), threading.main_thread().ident, t0, stop),
                          daemon=True)
    th.start()
    print(f"[heartbeat every {every:g} s: {' '.join(args)}]", flush=True)
    sys.argv = args
    try:
        runpy.run_path(script, run_name="__main__")
    finally:
        stop.set()
        el = int(time.time() - t0)
        print(f"[heartbeat: finished after {el // 3600}:{el // 60 % 60:02d}:{el % 60:02d}]", flush=True)


if __name__ == "__main__":
    main()

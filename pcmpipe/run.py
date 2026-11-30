"""Step 4a -- execution: decompose, run chtMultiRegionFoam, reconstruct."""
from __future__ import annotations

import glob
import os
import re
import shutil

from . import case_setup, config, foam, mesh


def build_library(dry: bool = False):
    """Compile libpcmEnthalpyPorosity.so once per OpenFOAM installation."""
    lib = os.path.join(os.environ.get("FOAM_USER_LIBBIN", ""), "libpcmEnthalpyPorosity.so")
    if os.path.exists(lib) and not dry:
        return
    foam.run(["./Allwmake"], os.path.join(config.ROOT, "openfoam"), log="wmake", dry=dry)


def _times_in(d: str) -> list[float]:
    out = []
    for name in os.listdir(d) if os.path.isdir(d) else []:
        try:
            t = float(name)
        except ValueError:
            continue
        if t > 0 and os.path.isdir(os.path.join(d, name)):
            out.append(t)
    return out


def written_times(case: dict) -> list[float]:
    """Solution times after 0 written by the solver, reconstructed or still decomposed."""
    cdir = os.path.join(case["dir"], "case")
    times = _times_in(cdir)
    for p in glob.glob(os.path.join(cdir, "processor*")):
        times += _times_in(p)
    return sorted(set(times))


def solver_finished(case: dict) -> bool:
    """True if the last solver run ended normally with `stopAt endTime` still set.

    That covers reaching endTime and the meltComplete stop. A run stopped by a
    wall-clock budget (scripts/ci_long_run.sh sets `stopAt writeNow`) or one that
    crashed (no `End` line) is not finished and can be continued with `run`.
    """
    cdir = os.path.join(case["dir"], "case")
    log, ctrl = os.path.join(cdir, "log.chtMultiRegionFoam"), os.path.join(cdir, "system", "controlDict")
    if not (os.path.exists(log) and os.path.exists(ctrl)):
        return False
    with open(log, "rb") as f:
        f.seek(max(0, os.path.getsize(log) - 4096))
        ended = any(line.strip() == b"End" for line in f.read().splitlines())
    with open(ctrl) as f:
        stop = re.search(r"^stopAt\s+(\w+)\s*;", f.read(), re.M)
    return ended and stop is not None and stop.group(1) == "endTime"


def _prepare_restart(cdir: str):
    """Continue to endTime after a budget stop, keeping the earlier solver log."""
    ctrl = os.path.join(cdir, "system", "controlDict")
    if os.path.exists(ctrl):
        with open(ctrl) as f:
            text = f.read()
        fixed = re.sub(r"^stopAt\s+\w+\s*;", "stopAt          endTime;", text, flags=re.M)
        if fixed != text:
            print("  controlDict: stopAt set back to endTime")
            with open(ctrl, "w") as f:
                f.write(fixed)
    log = os.path.join(cdir, "log.chtMultiRegionFoam")
    if os.path.exists(log):
        n = 1
        while os.path.exists(f"{log}.{n}"):
            n += 1
        os.replace(log, f"{log}.{n}")
        print(f"  earlier solver log kept as log.chtMultiRegionFoam.{n}")


def run_case(case: dict, n_procs: int | None = None, dry: bool = False):
    cdir = os.path.join(case["dir"], "case")
    n = n_procs or case["run"]["n_procs"]
    if not dry:
        foam.check_openfoam()
        build_library()
        # A run that failed in parallel leaves its times in processor*/; decomposePar
        # -force below would delete them, so reconstruct them first.
        if glob.glob(os.path.join(cdir, "processor*")):
            foam.run(["reconstructPar", "-allRegions", "-newTimes"], cdir, log="reconstructPar.restart")
        _prepare_restart(cdir)
    if n > 1:
        case_setup.write_decomposition(cdir, n, case["run"]["decomposition"], mesh.regions(case))
        # -latestTime: a fresh case has only 0/; a restarted one needs only the time it
        # continues from (controlDict: startFrom latestTime)
        foam.run(["decomposePar", "-allRegions", "-force", "-latestTime"], cdir, dry=dry)
        foam.run([*foam.tool(case, "mpirun"), "-np", str(n), "chtMultiRegionFoam", "-parallel"],
                 cdir, dry=dry)
        foam.run(["reconstructPar", "-allRegions", "-newTimes"], cdir, dry=dry)
        if not dry:
            for d in glob.glob(os.path.join(cdir, "processor*")):
                shutil.rmtree(d)
    else:
        foam.run(["chtMultiRegionFoam"], cdir, dry=dry)

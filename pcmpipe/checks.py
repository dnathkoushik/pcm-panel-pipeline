"""Step 5 -- checks a solved case must pass:  python -m pcmpipe check --study <name>

- every OpenFOAM application in case/log.* printed `End`, and checkMesh found
  every region valid (`Mesh OK.`);
- the solver finished (see run.solver_finished);
- temperatures obey the maximum principle. With no heat sources, every region
  stays between the coldest and hottest of its initial temperatures and imposed
  boundary temperatures, so a PCM cell drifting below its initial temperature
  (the bug fixed in 69ac77c: one cell lost 17 K in 0.5 s) fails the check. Read
  from the fieldMinMax function objects;
- liquid fraction stays in [0, 1], volume-averaged and at the probes.

`make smoke` runs it, so CI fails when a smoke run breaks one of these.
"""
from __future__ import annotations

import csv
import glob
import os

from . import config, results, run

# Kinetic-energy and pressure-work terms of the h equation move T by ~|U|^2/cp
# (< 1e-3 K at the smoke runs' velocities); 0.05 K still catches a drifting cell.
TOL_K = 0.05
TOL_GAMMA = 1e-6


def read_field_min_max(path: str) -> dict[str, list[tuple[float, float, float]]]:
    """fieldMinMax.dat -> {field: [(time, min, max), ...]}. Handles the serial
    layout and the parallel one, which adds `processor` columns."""
    out: dict[str, list[tuple[float, float, float]]] = {}
    header = None
    with open(path) as f:
        for line in f:                 # columns are tab-separated; a location is "(x y z)"
            if line.startswith("#"):
                if "Time" in line:
                    header = [h.strip() for h in line[1:].split("\t")]
                continue
            if not line.strip() or header is None:
                continue
            row = dict(zip(header, (v.strip() for v in line.split("\t"))))
            out.setdefault(row["field"], []).append(
                (float(row["Time"]), float(row["min"]), float(row["max"])))
    return out


def temperature_bounds(case: dict) -> tuple[float, float]:
    """Coldest and hottest temperature the case starts with or imposes [K]."""
    ic = case["physics"]["initial_conditions"]
    temps = [ic["T_pcm"], ic["T_shell"], ic["T_air"]]
    profile = os.path.join(case["dir"], "loads_profile.csv")
    if config.loads_active(case) and os.path.exists(profile):
        with open(profile) as f:
            for row in csv.DictReader(f):
                temps += [float(v) + 273.15 for k, v in row.items() if k.startswith("T_") and k.endswith("_C")]
    return min(temps), max(temps)


def _logs_ended(cdir: str) -> list[str]:
    problems = []
    logs = [p for p in sorted(glob.glob(os.path.join(cdir, "log.*")))
            if not os.path.basename(p).rsplit(".", 1)[-1].isdigit()]    # kept older solver logs
    if not any(os.path.basename(p) == "log.chtMultiRegionFoam" for p in logs):
        problems.append("no log.chtMultiRegionFoam: the solver has not run")
    for p in logs:
        with open(p, errors="replace") as f:
            text = f.read()
        name = os.path.basename(p)
        if not any(line.strip() == "End" for line in text.splitlines()):
            problems.append(f"{name} has no `End` line")
        if name.startswith("log.checkMesh") and "Mesh OK." not in text:
            problems.append(f"{name}: checkMesh did not report `Mesh OK.`")
    return problems


def check_case(case: dict) -> list[str]:
    """Problems found in a solved case; an empty list means it passed."""
    cdir = os.path.join(case["dir"], "case")
    problems = _logs_ended(cdir)
    if not run.solver_finished(case):
        problems.append("the solver did not finish (no `End`, or stopAt is not endTime)")

    lo, hi = temperature_bounds(case)
    found = False
    for path in sorted(glob.glob(os.path.join(cdir, "postProcessing", "**", "fieldMinMax.dat"),
                                 recursive=True)):
        fo = os.path.basename(os.path.dirname(os.path.dirname(path)))
        for t, tmin, tmax in read_field_min_max(path).get("T", []):
            found = True
            if tmin < lo - TOL_K or tmax > hi + TOL_K:
                problems.append(f"{fo}: T in [{tmin:.3f}, {tmax:.3f}] K at t = {t:g} s, "
                                f"outside the bounds [{lo:.2f}, {hi:.2f}] K")
                break
    if not found:
        problems.append("no fieldMinMax output for T in postProcessing")

    _, g, _ = results.liquid_fraction_series(cdir)
    if g.size and (g.min() < -TOL_GAMMA or g.max() > 1 + TOL_GAMMA):
        problems.append(f"volume-averaged liquid fraction in [{g.min():.6f}, {g.max():.6f}]")
    probes = results._find(cdir, "pcmProbes", "liquidFraction")
    if probes:
        _, data = results._read_table(probes)
        if data.size and (data[:, 1:].min() < -TOL_GAMMA or data[:, 1:].max() > 1 + TOL_GAMMA):
            problems.append("probe liquid fraction outside [0, 1]")
    return problems

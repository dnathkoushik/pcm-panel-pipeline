"""Command line:  python -m pcmpipe <step> --study <name> [options]

Steps: list | cad | mesh | setup | run | results | post | plots | loads | check | all

  loads   write only the roof boundary-condition profile (CSV + PNG) of each case
          (needs no OpenFOAM; cases without a loads scenario are skipped)
  check   check solved cases: every tool ended, meshes valid, solver finished,
          temperatures within their physical bounds, liquid fraction in [0, 1]

Any configuration key can be overridden for one call, e.g. on a 16 GB laptop:
  python3 -m pcmpipe all --study octadecane_roof --mode screening --np 4 \\
      --set "mesh.wall_layer_passes={air: 0, pcm: 0}" --set run.max_end_time_min=600
--set does not change the case folder name. If it changes the physics of a case
whose folder already exists, pcmpipe stops and lists the changed keys: add
--set id_suffix=NAME for a separate folder, or pass --force to overwrite it.

A case that already has solver output is never rebuilt without --force: `all`
skips to `results` and `post` once the solver has finished, and otherwise
continues the solver from its last written time.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import traceback

from . import cad, case_setup, checks, config, foam, loads, mesh, results, run

POST_DIR = os.path.join(config.ROOT, "post")


def pv_post(case: dict, dry: bool):
    exe = foam.tool(case, "pvpython")
    times = [str(t) for t in case["post"]["contour_times_min"]]
    for script, extra in (("pv_contours.py", ["--times", *times]),
                          ("pv_liquid_fraction_3d.py", ["--times", *times]),
                          ("pv_extract_transient.py", [])):
        cmd = [*exe, os.path.join(POST_DIR, script), case["dir"], *extra]
        print("  " + " ".join(cmd))
        if not dry:
            subprocess.run(cmd, check=True)


def check_folder(case: dict, force: bool):
    """Refuse to reuse a case folder that was made with a different configuration."""
    prev = config.saved_case(case)
    if force or not prev or prev.get("fingerprint") in (None, case["fingerprint"]):
        return
    changed = config.config_changes(prev, case)
    raise RuntimeError(
        f"runs/{case['id']} was made with a different configuration "
        f"({', '.join(changed[:8]) or 'see case.json'}{', ...' if len(changed) > 8 else ''}). "
        "Add --set id_suffix=NAME to use a separate folder, or --force to overwrite it.")


def plan_steps(case: dict, steps: list[str], step: str, force: bool) -> list[str]:
    """Never throw away solver output unless --force: hours of compute live in it."""
    times = run.written_times(case)
    if force or not times:
        return steps
    if step == "all":
        if run.solver_finished(case):
            print(f"  solver already finished (t = {times[-1]:g} s): results and post only; "
                  "--force rebuilds the case")
            return ["results", "post"]
        print(f"  solver output up to t = {times[-1]:g} s: continuing the solver; "
              "--force rebuilds the case")
        return ["run", "results", "post"]
    if step in ("cad", "mesh", "setup"):
        raise RuntimeError(
            f"runs/{case['id']} has solver output up to t = {times[-1]:g} s and `{step}` would "
            "overwrite it. Pass --force to rebuild it, or --set id_suffix=NAME for a new folder.")
    return steps


def main(argv=None):
    ap = argparse.ArgumentParser(prog="pcmpipe", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["list", "cad", "mesh", "setup", "run", "results",
                                     "post", "plots", "loads", "check", "all"])
    ap.add_argument("--study", default="validation", help="study name from config/studies.yaml")
    ap.add_argument("--mode", default="paper", choices=config.mode_names(),
                    help="paper: resolved shell (Sec. 3); screening: thin shell, coarse mesh")
    ap.add_argument("--case", default=None, help="only cases whose id contains this text")
    ap.add_argument("--np", type=int, default=None, help="MPI ranks (overrides run.n_procs)")
    ap.add_argument("--np-mesh", type=int, default=1, help="MPI ranks for snappyHexMesh")
    ap.add_argument("--dry-run", action="store_true", help="write files, print commands only")
    ap.add_argument("--keep-going", action="store_true", help="continue after a failed case")
    ap.add_argument("--force", action="store_true",
                    help="rebuild cases that have solver output, and overwrite a case folder "
                         "that was made with a different configuration")
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE",
                    help="override a config key (dotted path, YAML value); repeatable")
    a = ap.parse_args(argv)
    sets = config.parse_sets(a.set)

    if a.step == "list":
        for s in config.study_names():
            print(f"{s}:")
            for c in config.expand_study(s, a.mode, sets):
                print(f"    {c['id']}")
        return 0

    cases = [c for c in config.expand_study(a.study, a.mode, sets)
             if not a.case or a.case in c["id"]]
    if not cases:
        sys.exit("no matching cases")

    if a.step == "plots":
        return subprocess.call([sys.executable, os.path.join(POST_DIR, "plot_results.py"),
                                "--study", a.study, "--mode", a.mode])

    if a.step == "loads":
        for c in cases:
            if config.loads_active(c):
                print(f"=== {c['id']} ({c['loads']}) ===")
                loads.write_profile(c, c["dir"], config.ROOT)
            else:
                print(f"=== {c['id']}: loads: none (paper set-up, delta_T = {c['delta_T']:g} K)")
        return 0

    if a.step == "check":
        bad = 0
        for c in cases:
            problems = checks.check_case(c)
            print(f"=== {c['id']}: {'FAILED' if problems else 'all checks passed'}")
            for p in problems:
                print(f"  - {p}")
            bad += bool(problems)
        return 1 if bad else 0

    steps = ["cad", "mesh", "setup", "run", "results", "post"] if a.step == "all" else [a.step]
    failed = []
    for c in cases:
        print(f"=== {c['id']} ({a.study}, {a.mode} mode) ===")
        try:
            check_folder(c, a.force)
            config.save_case(c)
            for s in plan_steps(c, steps, a.step, a.force):
                print(f"- {s}")
                if s == "cad":
                    cad.build(c, dry=a.dry_run)
                elif s == "mesh":
                    mesh.build(c, n_procs=a.np_mesh, dry=a.dry_run)
                elif s == "setup":
                    case_setup.build(c)
                elif s == "run":
                    run.run_case(c, n_procs=a.np, dry=a.dry_run)
                elif s == "results" and not a.dry_run:
                    m = results.metrics(c["dir"], c["run"]["melt_threshold_100"])
                    print("  " + json.dumps({k: m.get(k) for k in (
                        "t80_min", "t100_min", "average_melting_rate_g_min",
                        "normalised_rate_g_min_L")}))
                elif s == "post":
                    pv_post(c, a.dry_run)
        except Exception as e:   # noqa: BLE001
            failed.append(c["id"])
            traceback.print_exc()
            if not a.keep_going:
                return 1
    if a.step == "all" and not a.dry_run:
        subprocess.call([sys.executable, os.path.join(POST_DIR, "plot_results.py"),
                         "--study", a.study, "--mode", a.mode])
    if failed:
        print(f"failed cases: {failed}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

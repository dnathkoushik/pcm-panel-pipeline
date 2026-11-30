"""Offline end-to-end test of the Python side of the pipeline (no OpenFOAM needed).

Writes every case (dictionaries + 0/constant/system) for several studies into a
temporary runs folder, fakes the function-object output a chtMultiRegionFoam run
would leave behind, then runs `results` and the plotting script and checks the
outputs. Runs on Linux, macOS and Windows.
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T100_MIN = {"pyr": 292.0, "tet": 353.0, "hem": 320.0}     # paper values for pyr/tet


def fake_function_objects(case_dir, t100_min):
    """postProcessing files with the same layout/headers OpenFOAM writes."""
    T100 = 60.0 * t100_min
    t = np.arange(0.0, 1.1 * T100, 30.0)
    s = np.clip(t / T100, 0.0, 1.0)
    g = np.clip(1.25 * s - 0.25 * s**3, 0.0, 1.0)
    Tm = 278.15 + 9.0 * (1.0 - np.exp(-t / 600.0)) + 6.0 * s
    base = os.path.join(case_dir, "case", "postProcessing", "pcm")
    os.makedirs(os.path.join(base, "pcmAverages", "0"))
    with open(os.path.join(base, "pcmAverages", "0", "volFieldValue.dat"), "w") as f:
        f.write("# Region type : all\n# Time\tvolAverage(liquidFraction)\tvolAverage(T)\n")
        for row in zip(t, g, Tm):
            f.write("%g\t%.6f\t%.4f\n" % row)
    os.makedirs(os.path.join(base, "pcmProbes", "0"))
    with open(os.path.join(base, "pcmProbes", "0", "T"), "w") as f:
        f.write("# Probe 0 (0 0 0)\n# Probe 1 (0 0 0)\n# Probe 2 (0 0 0)\n#  Time  0  1  2\n")
        for a, c in zip(t, Tm):
            f.write("%g %.3f %.3f %.3f\n" % (a, c + 1.5, c + 0.5, c - 0.5))


class OfflinePipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.env = dict(os.environ, PCMPIPE_RUNS_DIR=cls.tmp.name, MPLBACKEND="Agg")

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def pcmpipe(self, *args):
        r = subprocess.run([sys.executable, "-m", "pcmpipe", *args], cwd=ROOT, env=self.env,
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, msg=f"pcmpipe {' '.join(args)}\n{r.stdout}\n{r.stderr}")
        return r.stdout

    def test_1_dry_run_every_study(self):
        out = self.pcmpipe("list")
        studies = [line[:-1] for line in out.splitlines() if line and not line.startswith(" ")]
        self.assertIn("validation", studies)
        for study in studies:
            self.pcmpipe("mesh", "--study", study, "--dry-run")
            self.pcmpipe("setup", "--study", study)
        case = os.path.join(self.tmp.name, "pyr_V250_r50_t1_g0_dT20", "case")
        for rel in ("system/snappyHexMeshDict", "system/controlDict", "constant/pcm/fvOptions",
                    "constant/regionProperties", "0/air/T", "0/pcm/T", "0/shell/T"):
            self.assertTrue(os.path.isfile(os.path.join(case, rel)), rel)
        # Boussinesq as in the paper: constant density, buoyancy as a momentum source
        for region, beta, T0 in (("air", "0.00335401643", "298.15"), ("pcm", "0.00085", "286")):
            with open(os.path.join(case, "constant", region, "thermophysicalProperties")) as f:
                self.assertIn("equationOfState rhoConst;", f.read())
            with open(os.path.join(case, "constant", region, "fvOptions")) as f:
                fvo = f.read()
            self.assertIn("type            boussinesqBuoyancySource;", fvo)
            self.assertIn(f"beta            {beta};", fvo)
            self.assertIn(f"TRef            {T0};", fvo)
            self.assertIn("g               (0 0 -9.81);", fvo)

    def test_1b_screening_mode(self):
        self.pcmpipe("mesh", "--study", "shapes", "--mode", "screening", "--dry-run")
        self.pcmpipe("setup", "--study", "shapes", "--mode", "screening")
        case = os.path.join(self.tmp.name, "hem_V250_r50_t1_g0_dT20_screen", "case")
        with open(os.path.join(case, "constant", "regionProperties")) as f:
            regions = f.read()
        self.assertIn("solid ()", regions)
        self.assertIn("fluid (pcm)", regions)            # room air as a coefficient
        self.assertFalse(os.path.exists(os.path.join(case, "0", "shell")))
        with open(os.path.join(case, "0", "pcm", "T")) as f:
            T = f.read()
        self.assertIn("pcm_to_air", T)
        self.assertIn("naturalConvectionTemperature", T)
        self.assertIn("C               3.01", T)          # hemisphere
        self.assertIn("roomHeatCapacity", T)              # closed room of the paper
        self.assertIn("thicknessLayers (0.001)", T)
        with open(os.path.join(case, "system", "controlDict")) as f:
            self.assertNotIn("region          air", f.read())
        # the resolved-air screening variant keeps the coupled interface
        self.pcmpipe("setup", "--study", "shapes", "--mode", "screening",
                     "--case", "hem_", "--set", "model.air=resolved")
        air_case = os.path.join(self.tmp.name, "hem_V250_r50_t1_g0_dT20_screen_air", "case")
        with open(os.path.join(air_case, "0", "pcm", "T")) as f:
            self.assertIn("turbulentTemperatureCoupledBaffleMixed", f.read())
        with open(os.path.join(case, "system", "snappyHexMeshDict")) as f:
            snappy = f.read()
        self.assertNotIn("panel_outer", snappy)
        self.assertIn("pcm_cavity_air", snappy)

    def test_2_results_and_plots(self):
        for study in ("validation", "volume"):
            self.pcmpipe("setup", "--study", study)
        for d in os.listdir(self.tmp.name):
            if "_r50_t1_g0_dT20" in d and d.endswith("dT20"):
                fake_function_objects(os.path.join(self.tmp.name, d), T100_MIN[d[:3]] * (
                    float(d.split("_V")[1].split("_")[0]) / 250.0) ** 0.6)
        self.pcmpipe("results", "--study", "validation")
        with open(os.path.join(self.tmp.name, "pyr_V250_r50_t1_g0_dT20", "metrics.json")) as f:
            m = json.load(f)
        self.assertAlmostEqual(m["t100_min"], 292.0, delta=1.0)
        self.assertGreater(m["t100_min"], m["t80_min"])

        for study in ("validation", "volume"):
            r = subprocess.run([sys.executable, os.path.join(ROOT, "post", "plot_results.py"),
                                "--study", study], cwd=ROOT, env=self.env, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, msg=r.stdout + r.stderr)
        figs = os.path.join(self.tmp.name, "_figures")
        for rel in ("validation/liquid_fraction_and_rate.png", "validation/probe_temperatures.png",
                    "validation/paper_comparison.png",
                    "volume/melting_time_bars.png", "volume/normalised_rate_paper.png",
                    "volume/normalised_rate_physical.png", "volume/summary.csv"):
            self.assertTrue(os.path.isfile(os.path.join(figs, rel)), rel)

    def test_3_roof_scenario(self):
        for mode in ("paper", "screening"):
            self.pcmpipe("setup", "--study", "octadecane_roof", "--mode", mode)
        case = os.path.join(self.tmp.name, "pyr_V250_r50_t1_g0_kgp_c18_screen")
        with open(os.path.join(case, "case", "0", "pcm", "T")) as f:
            self.assertIn("externalWallHeatFluxTemperature", f.read())   # PCM under the slab
        with open(os.path.join(case, "case", "0", "air", "T")) as f:
            T = f.read()
        self.assertIn('"(walls|floor)"', T)
        self.assertIn("uniformValue    table ((0 ", T)
        with open(os.path.join(case, "case", "constant", "pcm", "fvOptions")) as f:
            fvo = f.read()
        self.assertIn("kinkLimiter     true;", fvo)
        self.assertIn("Tsolidus        300.63;", fvo)
        self.assertTrue(os.path.isfile(os.path.join(case, "loads_profile.csv")))
        with open(os.path.join(self.tmp.name, "pyr_V250_r50_t1_g0_kgp_c18", "case", "0",
                               "shell", "T")) as f:
            self.assertIn("ceiling", f.read())                            # resolved shell

        for d in os.listdir(self.tmp.name):
            if d.endswith("_kgp_c18_screen"):
                fake_function_objects(os.path.join(self.tmp.name, d), T100_MIN[d[:3]])
        self.pcmpipe("results", "--study", "octadecane_roof", "--mode", "screening")
        self.pcmpipe("plots", "--study", "octadecane_roof", "--mode", "screening")
        figs = os.path.join(self.tmp.name, "_figures", "octadecane_roof_screening")
        for rel in ("liquid_fraction_vs_time.csv", "mean_pcm_temperature_vs_time.csv",
                    "liquid_fraction_curves.png", "mean_pcm_temperature.png"):
            self.assertTrue(os.path.isfile(os.path.join(figs, rel)), rel)
        with open(os.path.join(figs, "liquid_fraction_vs_time.csv")) as f:
            header = f.readline().strip().split(",")
        self.assertEqual(len(header), 4)          # time + pyramid, tetrahedron, hemisphere


class SmokeCaseFolder(unittest.TestCase):
    """Helpers for tests on the smoke case in a temporary runs folder."""

    CASE = "pyr_V250_r50_t1_g0_dT20_smoke"

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.env = dict(os.environ, PCMPIPE_RUNS_DIR=self.tmp.name, MPLBACKEND="Agg")
        self.case = os.path.join(self.tmp.name, self.CASE, "case")

    def tearDown(self):
        self.tmp.cleanup()

    def pcmpipe(self, *args, ok=True):
        r = subprocess.run([sys.executable, "-m", "pcmpipe", *args], cwd=ROOT, env=self.env,
                           capture_output=True, text=True)
        self.assertEqual(r.returncode == 0, ok, msg=f"pcmpipe {' '.join(args)}\n{r.stdout}\n{r.stderr}")
        return r.stdout + r.stderr

    def fake_solution(self, stop_at="endTime", ended=True):
        os.makedirs(os.path.join(self.case, "0.6", "pcm"))
        with open(os.path.join(self.case, "log.chtMultiRegionFoam"), "w") as f:
            f.write("Time = 0.6\n\n" + ("End\n\nFinalising parallel run\n" if ended else ""))
        ctrl = os.path.join(self.case, "system", "controlDict")
        with open(ctrl) as f:
            text = f.read()
        with open(ctrl, "w") as f:
            f.write(text.replace("stopAt          endTime;", f"stopAt          {stop_at};"))


class CaseFolderSafety(SmokeCaseFolder):
    """A case folder is never silently reused for other physics, and solver output
    is never thrown away without --force."""

    def test_changed_physics_needs_a_new_folder_or_force(self):
        self.pcmpipe("setup", "--study", "smoke")
        out = self.pcmpipe("setup", "--study", "smoke", "--set", "physics.pcm.mu=0.01", ok=False)
        self.assertIn("different configuration (physics.pcm.mu)", out)
        self.pcmpipe("setup", "--study", "smoke", "--set", "physics.pcm.mu=0.01",
                     "--set", "id_suffix=visc")
        self.assertTrue(os.path.isdir(os.path.join(self.tmp.name, self.CASE + "_visc")))
        self.pcmpipe("setup", "--study", "smoke", "--set", "physics.pcm.mu=0.01", "--force")
        # run and post settings do not change the solution
        self.pcmpipe("setup", "--study", "smoke", "--set", "physics.pcm.mu=0.01",
                     "--set", "run.write_interval_min=0.01", "--set", "post.contour_times_min=[0.01]")

    def test_finished_case_is_not_rebuilt(self):
        self.pcmpipe("setup", "--study", "smoke")
        self.fake_solution()
        out = self.pcmpipe("all", "--study", "smoke", "--dry-run")
        self.assertIn("solver already finished (t = 0.6 s)", out)
        for step in ("- cad", "- mesh", "- setup", "- run"):
            self.assertNotIn(step + "\n", out)
        self.assertIn("- post", out)
        for step in ("cad", "mesh", "setup"):
            self.assertIn("would overwrite it", self.pcmpipe(step, "--study", "smoke", "--dry-run", ok=False))
        self.assertIn("- mesh", self.pcmpipe("mesh", "--study", "smoke", "--dry-run", "--force"))

    def test_unfinished_case_is_continued(self):
        self.pcmpipe("setup", "--study", "smoke")
        for stop_at, ended in (("writeNow", True), ("endTime", False)):   # budget stop, crash
            with self.subTest(stop_at=stop_at, ended=ended):
                self.fake_solution(stop_at, ended)
                out = self.pcmpipe("all", "--study", "smoke", "--dry-run")
                self.assertIn("continuing the solver", out)
                self.assertIn("- run\n", out)
                self.assertNotIn("- mesh\n", out)
                shutil.rmtree(os.path.join(self.case, "0.6"))


class SolvedCaseChecks(SmokeCaseFolder):
    """`pcmpipe check` on fake solver output in OpenFOAM's file layout."""

    MINMAX = ("# Field minima and maxima\n"
              "# Time\tfield\tmin\tlocation(min)\tprocessor\tmax\tlocation(max)\tprocessor\n"
              "0.3\tT\t{lo}\t(-0.03 -0.03 -0.03)\t0\t279.4\t(-0.05 0.05 -0.01)\t1\n"
              "0.3\tmag(U)\t0\t(-0.03 -0.03 0)\t0\t3e-08\t(-0.05 -0.04 -0.0009)\t0\n")

    def solved(self, t_min="278.149999", end=True):
        self.pcmpipe("setup", "--study", "smoke")
        fake_function_objects(os.path.dirname(self.case), 300.0)
        self.fake_solution(ended=end)
        for name, text in (("blockMesh", "End\n"), ("checkMesh.pcm", "Mesh OK.\n\nEnd\n")):
            with open(os.path.join(self.case, f"log.{name}"), "w") as f:
                f.write(text)
        d = os.path.join(self.case, "postProcessing", "pcm", "pcmTMinMax", "0")
        os.makedirs(d)
        with open(os.path.join(d, "fieldMinMax.dat"), "w") as f:
            f.write(self.MINMAX.format(lo=t_min))

    def test_good_case_passes(self):
        self.solved()
        self.assertIn("all checks passed", self.pcmpipe("check", "--study", "smoke"))

    def test_drifting_pcm_cell_fails(self):     # the Boussinesq bug: 260.9 K from 278.15 K
        self.solved(t_min="260.9")
        out = self.pcmpipe("check", "--study", "smoke", ok=False)
        self.assertIn("pcmTMinMax: T in [260.900, 279.400] K at t = 0.3 s", out)

    def test_unfinished_solver_fails(self):
        self.solved(end=False)
        out = self.pcmpipe("check", "--study", "smoke", ok=False)
        self.assertIn("log.chtMultiRegionFoam has no `End` line", out)
        self.assertIn("the solver did not finish", out)


if __name__ == "__main__":
    unittest.main(verbosity=2)

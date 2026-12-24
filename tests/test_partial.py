"""Exercise the standalone driver without any simulation inputs."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd
import yaml


DRIVER = Path(__file__).resolve().parents[1] / "driver/driver_uq.py"


class PartialTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.root = self.work / "results"
        ils = self.work / "ils.csv"
        # A sharp length-scale change gives an indefinite arithmetic-mean matrix.
        ils.write_text("X (m),Y (m),Z (m),ILS\n0,0,0,0.001\n0.1,0,0,100\n0.2,0,0,0.001\n0.3,0,0,0.001\n")
        self.config = {
            "execution": {"stop_after": "eigendecomposition"},
            "path": {"root": str(self.root), "ils_filepath": str(ils)},
            "rf": {"target_quantity": "ILS", "k_l0": 1.22, "s_2": 1.24,
                   "model_error_on": True, "disc_error_on": False},
        }

    def run_driver(self, success=True):
        path = self.work / "input.yaml"
        path.write_text(yaml.safe_dump(self.config))
        result = subprocess.run([sys.executable, "-B", DRIVER, path], cwd=self.work,
                                text=True, capture_output=True, timeout=30)
        self.assertEqual(result.returncode == 0, success, result.stderr)
        return result.stderr

    def test_signed_spectrum_without_samples(self):
        self.run_driver()
        raw = np.loadtxt(self.root / "D_raw.csv")
        modes = np.loadtxt(self.root / "V.csv", delimiter=",")
        cov = np.loadtxt(self.root / "cov_matrix.csv", delimiter=",")
        self.assertLess(raw[-1], -0.01)
        np.testing.assert_allclose((modes * raw) @ modes.T, cov, atol=1e-12)
        np.testing.assert_allclose(np.loadtxt(self.root / "D.csv"), raw.clip(min=0))
        table = pd.read_csv(self.root / "modes.csv", float_precision="round_trip")
        self.assertEqual(list(table), ["X (m)", "Y (m)", "Z (m)", "mode_0", "mode_1", "mode_2", "mode_3"])
        np.testing.assert_array_equal(table.iloc[:, 3:].values, modes)
        np.testing.assert_allclose(table["X (m)"], [0, 0.1, 0.2, 0.3])
        self.assertFalse((self.root / "modes").exists())
        self.assertFalse(list(self.root.rglob("rf.csv")))
        self.assertIn("new or empty", self.run_driver(False))

    def test_pure_matern_diagonal(self):
        """The diagonal is s_2, without the sqrt(2) nugget, in every implementation."""
        import importlib.util
        ils = self.config["path"]["ils_filepath"]
        for script in ("grf_remote.py", "grf_remote_tr.py"):
            spec = importlib.util.spec_from_file_location(script[:-3], DRIVER.parent / "src" / script)
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            for form in ("mean", "paciorek"):
                with self.subTest(script=script, form=form):
                    model = module.MultiplierBepu("ILS", 1.22, 1.24, ils, None, {}, self.work / "cov", True, False,
                                                  cov_form=form)
                    model.compute_ils_me()
                    model.compute_ils_de(None)
                    model.compute_ils_ie()
                    C = model.get_cov_matrix()
                    np.testing.assert_allclose(np.diag(C), 1.24, rtol=1e-15)
                    if form == "mean":
                        np.testing.assert_allclose(C, model.get_cov_matrix_v0(), atol=1e-12)

    def test_random_field_without_simulation(self):
        self.config["execution"]["stop_after"] = "random_field"
        bepu = self.work / "lhs.csv"
        bepu.write_text("SampleID,XI_0,XI_1\n3,1,-1\n7,0,0\n")
        self.config["path"]["bepu_input_path"] = str(bepu)
        self.config["rf"].update(n_trunc=2, sample_list=[7, 3], cov_form="paciorek",
                                 ils_norm={"ils_ref": "median"})
        self.run_driver()
        np.testing.assert_allclose(pd.read_csv(self.root / "7/rf.csv").phi, 1)
        v = np.loadtxt(self.root / "3/V.csv", delimiter=",")
        d = np.loadtxt(self.root / "3/D.csv")
        expected = np.exp(v[:, :2] @ (np.sqrt(d[:2]) * [1, -1]))
        np.testing.assert_allclose(pd.read_csv(self.root / "3/rf.csv").phi, expected)
        self.assertFalse(list(self.root.rglob("*.slurm")))

    def test_log_variance_is_s_2(self):
        """With all modes kept, Var[ln phi] = s_2 at every point (both scripts)."""
        import importlib.util
        ils = self.work / "uniform.csv"
        ils.write_text("X (m),Y (m),Z (m),ILS\n" + "".join(f"{i * 0.1},0,0,0.5\n" for i in range(24)))
        n, s_2 = 24, 1.24
        for script in ("grf_remote.py", "grf_remote_tr.py"):
            spec = importlib.util.spec_from_file_location(script[:-3], DRIVER.parent / "src" / script)
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            with self.subTest(script=script):
                # ln phi is linear in xi: unit vectors give its exact variance
                var = np.zeros(n)
                for k in range(n):
                    xi = {f"XI_{i}": float(i == k) for i in range(n)} | {"DEVAR": 0.0}
                    model = module.MultiplierBepu("ILS", 1.22, s_2, ils, None, xi, self.work / "var", True, False)
                    var += np.log(model.get_kle(n)["phi"].to_numpy()) ** 2
                np.testing.assert_allclose(var, s_2, rtol=1e-10)

    def test_invalid_stage(self):
        self.config["execution"]["stop_after"] = "unknown"
        self.assertIn("Unknown execution.stop_after", self.run_driver(False))
        self.assertFalse(self.root.exists())


if __name__ == "__main__":
    unittest.main()

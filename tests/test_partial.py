"""Exercise the standalone driver without any simulation inputs."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd
from scipy.special import k1
import yaml


DRIVER = Path(__file__).resolve().parents[1] / "driver/driver_uq.py"


class PartialTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.root = self.work / "results"
        ils = self.work / "ils.csv"
        # A sharp length-scale change makes the arithmetic-mean matrix indefinite.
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
        self.assertGreater(raw[-1], -1e-12)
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
            uniform = self.work / "uniform.csv"
            uniform.write_text("X (m),Y (m),Z (m),ILS\n0,0,0,0.1\n0.1,0,0,0.1\n0.2,0,0,0.1\n")
            for table in (ils, uniform):
                with self.subTest(script=script, table=table):
                    model = module.MultiplierBepu("ILS", 1.22, 1.24, table, None, {}, self.work / "cov", True, False)
                    model.compute_ils_me()
                    model.compute_ils_de(None)
                    model.compute_ils_ie()
                    C = model.get_cov_matrix()
                    np.testing.assert_allclose(np.diag(C), 1.24, rtol=1e-15)
                    # Independent evaluation of the documented formula: ILS_peak is 0.001 (100 lies above the
                    # 0.3 m extent, so it is left out and capped) or 0.1, and l_dom is the full extent.
                    peak, extent = (0.001, 0.3) if table == ils else (0.1, 0.2)
                    L = np.minimum(1.22 * extent / 5 * model.ils_base / peak, extent)
                    self.assertEqual(np.count_nonzero(L == extent), int(table == ils))
                    for i in range(len(L)):
                        for j in range(i):
                            q = (L[i]**2 + L[j]**2) / 2
                            u = 2 * np.sqrt(2) * np.linalg.norm(model.coord[i] - model.coord[j]) / np.sqrt(q)
                            np.testing.assert_allclose(C[i, j], (L[i] * L[j] / q)**1.5 * 1.24 * u * k1(u), atol=1e-14)

    def test_random_field_without_simulation(self):
        self.config["execution"]["stop_after"] = "random_field"
        bepu = self.work / "lhs.csv"
        bepu.write_text("SampleID,XI_0,XI_1\n3,1,-1\n7,0,0\n")
        self.config["path"]["bepu_input_path"] = str(bepu)
        self.config["rf"].update(n_trunc=2, sample_list=[7, 3], cov_form="paciorek",
                                 domain_norm={"eta": 0.05, "n_dom": 5})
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

    def test_domain_size_ignores_padding_and_units_of_ils(self):
        """l_dom spans only the turbulent points, and scaling the ILS leaves the field unchanged."""
        import importlib.util
        spec = importlib.util.spec_from_file_location("grf_remote", DRIVER.parent / "src/grf_remote.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        lengths = []
        for scale in (1, 0.1):
            table = self.work / f"padded_{scale}.csv"
            # Turbulent for x in [0.3, 0.6]; elsewhere the ILS is 1% of the peak.
            table.write_text("X (m),Y (m),Z (m),ILS\n" + "".join(
                f"{i / 10},0,0,{scale * (0.2 if 3 <= i <= 6 else 0.002)}\n" for i in range(11)))
            for norm, n_dom in (({}, 5), ({"n_dom": 10}, 10)):
                model = module.MultiplierBepu("ILS", 1.22, 1.24, table, None, {}, self.work / "pad", True, False,
                                              domain_norm=norm)
                self.assertAlmostEqual(model.l_dom, 0.3)
                L = model.get_length_scale(model.ils_base)
                self.assertAlmostEqual(L.max(), 1.22 * 0.3 / n_dom)
                lengths.append(L)
        np.testing.assert_allclose(lengths[0], lengths[2])

    def test_other_normalizations_are_rejected(self):
        for i, (key, value, message) in enumerate((("domain_norm", False, "must be a mapping"), ("domain_norm", None, "must be a mapping"),
                                    ("domain_norm", {"ndom": 5}, "must be a mapping"), ("domain_norm", {"n_dom": 0}, "n_dom > 0"),
                                    ("ils_norm", {"ils_ref": "median"}, "replaces ils_norm"))):
            with self.subTest(key=key, value=value):
                self.config["rf"].pop("domain_norm", None)
                self.config["rf"][key] = value
                self.config["path"]["root"] = str(self.work / f"rejected_{i}")
                self.assertIn(message, self.run_driver(False))

    def test_mean_form_is_rejected(self):
        self.config["rf"]["cov_form"] = "mean"
        self.assertIn("supports cov_form 'paciorek' only", self.run_driver(False))

    def test_invalid_stage(self):
        self.config["execution"]["stop_after"] = "unknown"
        self.assertIn("Unknown execution.stop_after", self.run_driver(False))
        self.assertFalse(self.root.exists())


if __name__ == "__main__":
    unittest.main()

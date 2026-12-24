"""Local steady-state stages that require no STAR-CCM+ job or macro."""

from pathlib import Path
import shutil

import pandas as pd

from .config import parse_sample_list
from .grf_remote import MultiplierBepu, write_rf_csv


def run_partial(config, config_path, stage):
    if stage not in ("eigendecomposition", "random_field"):
        raise ValueError(f"Unknown execution.stop_after: {stage!r}")
    paths, rf = config["path"], config["rf"]
    if rf.get("grf_script", "grf_remote.py") != "grf_remote.py":
        raise ValueError("Partial execution supports steady grf_remote.py only")

    bounds = None
    if rf["disc_error_on"]:
        if not paths.get("de_folderpath") or paths["de_folderpath"] == "none":
            raise ValueError("Discretization error requires path.de_folderpath")
        bounds = Path(paths["de_folderpath"]) / "U.csv"
        if not bounds.is_file():
            raise FileNotFoundError(bounds)

    root = Path(paths["root"])
    if stage == "eigendecomposition":
        # A DE perturbation changes the matrix. Never silently pick a sample.
        inputs = {}
        if rf["disc_error_on"]:
            if "devar" not in config["execution"]:
                raise ValueError("Set execution.devar for a decomposition with discretization error")
            inputs["DEVAR"] = float(config["execution"]["devar"])
        jobs = [(root, inputs)]
    else:
        ids = parse_sample_list(rf["sample_list"])
        if not ids or any(type(i) is not int or i < 0 for i in ids) or len(set(ids)) != len(ids):
            raise ValueError("Expected unique nonnegative integer sample IDs")
        samples = pd.read_csv(paths["bepu_input_path"]).set_index("SampleID", verify_integrity=True)
        jobs = [(root / str(i), samples.loc[i].to_dict()) for i in ids]

    if root.exists() and any(root.iterdir()):
        raise FileExistsError(f"Partial execution requires a new or empty path.root: {root}")
    root.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(config_path, root / "config.yaml")
    for folder, inputs in jobs:
        model = MultiplierBepu(
            target_quantity=rf["target_quantity"], k_l0=float(rf["k_l0"]),
            s_2=float(rf["s_2"]), ils_filepath=paths["ils_filepath"],
            de_filepath=bounds, bepu_input_dict=inputs, save_to=folder,
            model_error_on=rf["model_error_on"], disc_error_on=rf["disc_error_on"],
            domain_norm=rf.get("domain_norm", {}), cov_form=rf.get("cov_form", "paciorek"),
        )
        if stage == "eigendecomposition":
            model.eigendecomposition(mode_count=rf.get("n_modes", 20))
        else:
            field = model.get_kle(N_truncate=rf["n_trunc"])
            write_rf_csv(field, folder / "rf.csv")

"""Compare IDE spectra with spectra from a separately built CAMB worktree.

Run, for example::

    OMP_NUM_THREADS=1 python analysis/ide_clean_parity.py \
        --clean-tree /private/tmp/camb-ide-clean-20261115

To check the coupled exponential spectra against the parent IDE revision, use
`--exponential-regression --lmax 500 --clean-tree /path/to/base-ide`.

Use `--ideq-ppf-regression --lmax 500` to compare both IDEQ PPF entry points
against the pre-rename PR head, including linear matter power and sigma8.
Use `--ideq-regression` against ed3cbb6 to check the original law with both closures.

The script launches separate Python processes from each worktree, so they load
their own Fortran extensions. Both use the same physical densities, primordial
spectrum, RECFAST, scalar modes, linear lensing, and late-radiation setting.
"""

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

CASE_CODE = r"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path.cwd()))
import camb

kind, output_path, lmax_text, h0_text, *fluid_args = sys.argv[1:]
lmax = int(lmax_text)
pars = camb.CAMBparams()
if fluid_args:
    xi, wa = map(float, fluid_args)
    name = "IDEFluidPPF" if kind == "reference-ppf" else "IDEQ"
    selector = {}
    if kind == "explicit-ppf":
        selector = {"ide_perturbations": "ppf"}
    elif kind == "fluid":
        selector = {"ide_perturbations": "fluid", "cs2": 0.1}
    pars = camb.set_params(dark_energy_model=name, ide_q_model="hd_rho_de", xi=xi, w=-0.9, wa=wa,
                           H0=67, omch2=0.12, ombh2=0.02237, mnu=0.06, tau=0.0544, **selector)
    pars.set_matter_power(redshifts=[1, 0], kmax=1.0, nonlinear=False, silent=True)
elif kind in ("ide", "exponential"):
    pars.set_ide_cosmology(
        V0_over_rho100=0.31,
        omc_early=0.12,
        beta=0.08 if kind == "exponential" else 0.0,
        lam=0.7 if kind == "exponential" else 0.0,
        ombh2=0.02237,
        mnu=0.06,
        tau=0.0544,
    )
else:
    pars.set_cosmology(H0=float(h0_text), ombh2=0.02237, omch2=0.12, mnu=0.06, tau=0.0544)
pars.InitPower.set_params(As=2.10e-9, ns=0.9649)
pars.set_accuracy(AccuracyBoost=1.0, lAccuracyBoost=1.0, DoLateRadTruncation=False)
pars.set_for_lmax(lmax, lens_potential_accuracy=0, nonlinear=False)
result = camb.get_results(pars)
z_distance = np.array([0.1, 0.5, 2.0, 10.0, 100.0, 1100.0, 2500.0])
z_thermal = np.geomspace(1.0, 5000.0, 500) - 1.0
thermal = result.get_background_redshift_evolution(
    z_thermal, vars=["x_e", "visibility"], format="array"
)
model_outputs = {}
if fluid_args:
    densities = result.get_background_densities(1 / (1 + z_distance), vars=["cdm", "de"])
    model_outputs.update(cdm=densities["cdm"], de=densities["de"], sigma8=result.get_sigma8())
    for species in ("delta_tot", "delta_cdm", "Weyl"):
        _, _, power = result.get_matter_power_spectrum(minkh=0.005, maxkh=0.5, npoints=50, var1=species, var2=species)
        model_outputs["pk_" + species] = power
elif kind == "exponential":
    history = result.get_ide_history(np.geomspace(1e-10, 1, 150))
    model_outputs.update(phi=history["phi"], rho_c=history["rho_c_over_rho100"])

np.savez(
    output_path,
    **model_outputs,
    camb_module=str(Path(camb.__file__).resolve()),
    H0=result.Params.H0,
    omch2=result.Params.omch2,
    hubble=result.hubble_parameter(z_distance),
    distance=result.angular_diameter_distance(z_distance),
    xe=thermal[:, 0],
    visibility=thermal[:, 1],
    unlensed=result.get_unlensed_scalar_cls(lmax),
    lensed=result.get_lensed_scalar_cls(lmax),
    pp=result.get_lens_potential_cls(lmax)[:, 0],
)
"""


def run_case(interpreter, tree, kind, output, lmax, h0=None, fluid_args=()):
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    env["OMP_NUM_THREADS"] = "1"
    command = [str(interpreter), "-c", CASE_CODE, kind, str(output), str(lmax), "" if h0 is None else str(h0)]
    command.extend(str(x) for x in fluid_args)
    process = subprocess.run(
        command, cwd=tree, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False
    )
    if process.returncode:
        raise RuntimeError(f"{kind} CAMB calculation failed in {tree}:\n{process.stdout}")


def max_scaled(actual, reference, floor_fraction=1e-4):
    scale = np.maximum(np.abs(reference), floor_fraction * np.max(np.abs(reference)))
    return float(np.max(np.abs(actual - reference) / scale))


def compare(ide, clean):
    report = {
        "H0_km_s_Mpc": float(ide["H0"]),
        "omch2_ide": float(ide["omch2"]),
        "hubble_max_relative": max_scaled(ide["hubble"], clean["hubble"], 0.0),
        "distance_max_relative": max_scaled(ide["distance"], clean["distance"], 0.0),
        "xe_max_scaled": max_scaled(ide["xe"], clean["xe"], 1e-6),
        "visibility_peak_normalized": float(
            np.max(np.abs(ide["visibility"] - clean["visibility"])) / np.max(clean["visibility"])
        ),
    }
    if "phi" in clean:
        report["phi_max_scaled"] = max_scaled(ide["phi"], clean["phi"])
        report["rho_c_max_relative"] = max_scaled(ide["rho_c"], clean["rho_c"], 0.0)
        report["H0_relative"] = abs(float(ide["H0"] / clean["H0"] - 1))
        report["omch2_relative"] = abs(float(ide["omch2"] / clean["omch2"] - 1))
    for name in ("unlensed", "lensed"):
        actual = ide[name][2:]
        reference = clean[name][2:]
        report[f"{name}_TT_max_scaled"] = max_scaled(actual[:, 0], reference[:, 0])
        report[f"{name}_EE_max_scaled"] = max_scaled(actual[:, 1], reference[:, 1])
        te_scale = np.sqrt(np.maximum(reference[:, 0] * reference[:, 1], 0.0))
        te_scale = np.maximum(te_scale, 1e-5 * np.max(te_scale))
        report[f"{name}_TE_over_sqrt_TT_EE"] = float(np.max(np.abs(actual[:, 3] - reference[:, 3]) / te_scale))
        if name == "lensed":
            report["lensed_BB_max_scaled"] = max_scaled(actual[:, 2], reference[:, 2])
        else:
            # Pure scalar modes have identically zero unlensed BB.
            report["unlensed_BB_max_absolute"] = float(np.max(np.abs(actual[:, 2] - reference[:, 2])))
    report["PP_max_scaled"] = max_scaled(ide["pp"][2:], clean["pp"][2:])
    return report


def run_ideq_regression(clean_tree, ide_tree, lmax, temp, pre_rename):
    reference_file = Path(temp) / "reference.npz"
    candidate_file = Path(temp) / "candidate.npz"
    report = {}
    for xi in (0.0, -0.08, 0.08):
        cases = [(wa, "default-ppf", ("default-ppf", "explicit-ppf")) for wa in (0.0, -0.25)]
        if not pre_rename:
            cases.append((-0.05, "fluid", ("fluid",)))
        for wa, baseline, selectors in cases:
            settings = (xi, wa)
            run_case(
                sys.executable,
                clean_tree,
                "reference-ppf" if pre_rename else baseline,
                reference_file,
                lmax,
                fluid_args=settings,
            )
            with np.load(reference_file) as reference:
                for selector in selectors:
                    run_case(sys.executable, ide_tree, selector, candidate_file, lmax, fluid_args=settings)
                    with np.load(candidate_file) as candidate:
                        for data, tree in ((reference, clean_tree), (candidate, ide_tree)):
                            if not Path(str(data["camb_module"])).resolve().is_relative_to(tree):
                                raise RuntimeError(f"CAMB was not loaded from {tree}")
                        comparison = compare(candidate, reference)
                        for key in ("H0_km_s_Mpc", "omch2_ide"):
                            del comparison[key]
                        for key in ("cdm", "de", "sigma8", "pk_delta_tot", "pk_delta_cdm", "pk_Weyl"):
                            comparison[key] = max_scaled(candidate[key], reference[key], 0.0)
                        report[f"xi={xi},wa={wa},{selector}"] = comparison
    print(json.dumps(report, indent=2, sort_keys=True))
    if not all(np.isfinite(v) and v <= 1e-10 for case in report.values() for v in case.values()):
        raise SystemExit("The IDEQ regression exceeded 1e-10.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--clean-tree", required=True, type=Path, help="separate unmodified CAMB worktree with camblib")
    parser.add_argument("--ide-tree", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--lmax", type=int, default=1000)
    comparison = parser.add_mutually_exclusive_group()
    comparison.add_argument("--ideq-ppf-regression", action="store_true", help="compare IDEQ PPF to pre-rename PR head")
    comparison.add_argument(
        "--ideq-regression", action="store_true", help="compare hd_rho_de PPF and fluid against ed3cbb6"
    )
    comparison.add_argument(
        "--exponential-regression",
        action="store_true",
        help="compare the same nonzero-beta exponential model on both trees; fail for spectral errors above 1e-10",
    )
    args = parser.parse_args()
    clean_tree = args.clean_tree.resolve()
    ide_tree = args.ide_tree.resolve()
    if clean_tree == ide_tree:
        parser.error("the reference and candidate must be separate CAMB builds")
    for tree in (clean_tree, ide_tree):
        if not (tree / "camb" / "camblib.so").exists():
            parser.error(f"{tree} has no built camb/camblib.so")
    if args.lmax < 2:
        parser.error("--lmax must be at least 2")

    with tempfile.TemporaryDirectory(prefix="ide-clean-parity-") as temp:
        if args.ideq_ppf_regression or args.ideq_regression:
            run_ideq_regression(clean_tree, ide_tree, args.lmax, temp, pre_rename=args.ideq_ppf_regression)
            return
        ide_file = Path(temp) / "ide.npz"
        clean_file = Path(temp) / "clean.npz"
        kind = "exponential" if args.exponential_regression else "ide"
        run_case(sys.executable, ide_tree, kind, ide_file, args.lmax)
        with np.load(ide_file) as ide:
            reference_kind = "exponential" if args.exponential_regression else "clean"
            run_case(sys.executable, clean_tree, reference_kind, clean_file, args.lmax, float(ide["H0"]))
            with np.load(clean_file) as clean:
                ide_module = Path(str(ide["camb_module"])).resolve()
                clean_module = Path(str(clean["camb_module"])).resolve()
                if not ide_module.is_relative_to(ide_tree) or not clean_module.is_relative_to(clean_tree):
                    raise RuntimeError("The two subprocesses did not import CAMB from their requested worktrees")
                report = compare(ide, clean)
                report.update(ide_module=str(ide_module), clean_module=str(clean_module), lmax=args.lmax)
                print(json.dumps(report, indent=2, sort_keys=True))
                if args.exponential_regression:
                    regression_errors = [
                        v
                        for k, v in report.items()
                        if k not in ("H0_km_s_Mpc", "omch2_ide", "ide_module", "clean_module", "lmax")
                    ]
                    if not all(np.isfinite(v) and v <= 1e-10 for v in regression_errors):
                        raise SystemExit("The coupled exponential regression exceeded 1e-10.")


if __name__ == "__main__":
    main()

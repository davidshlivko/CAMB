import tempfile
import unittest
from pathlib import Path

import numpy as np

import camb
from camb import constants
from camb.tests.ide_cmb_test import relative_rms_residual


def params(**overrides):
    values = {
        "dark_energy_model": "IDEQCD",
        "V0_over_rho100": 0.374,
        "omc_early": 0.12229,
        "f_over_mpl": 0.22,
        "sigma_over_m": 0.032,
        "theta_i": 1.91,
        "quark_mass_ratio": 0.8,
        "ombh2": 0.0226,
        "mnu": 0.06,
        "nnu": 3.046,
        "As": 2.1e-9,
        "ns": 0.973,
        "tau": 0.054,
        "lmax": 150,
    }
    return camb.set_params(**(values | overrides))


class IDEQCDTest(unittest.TestCase):
    def test_input_update_and_ini(self):
        valid = camb.get_valid_numerical_params(dark_energy_model="IDEQCD")
        self.assertTrue({"theta_i", "sigma_over_m", "f_over_mpl", "omc_early"} <= valid)
        self.assertFalse({"H0", "omch2", "beta", "lam", "xi", "ide_perturbations"} & valid)
        p = camb.set_params(params(), dark_energy_model="IDEQCD", sigma_over_m=0.08)
        with tempfile.TemporaryDirectory() as folder:
            path = str(Path(folder) / "qcd.ini")
            resolved = camb.get_background(p)
            resolved.Params.write_ini(path)
            reread = camb.read_ini(path)
        self.assertEqual(reread.DarkEnergy.__getstate__(), p.DarkEnergy.__getstate__())
        self.assertEqual(reread.DarkEnergy.sigma_over_m, 0.08)
        self.assertEqual(reread.DarkEnergy.theta_i, 1.91)
        with self.assertRaises(ValueError):
            params(quark_mass_ratio=1)
        with self.assertRaisesRegex(ValueError, "applies only to IDEQ"):
            params(ide_perturbations="ppf")

    def test_frozen_axion(self):
        # At the stationary hilltop the scalar and dark baryon mass are constant.
        p = params(theta_i=np.pi)
        b = camb.get_results(p)
        a = np.geomspace(1e-9, 1, 61)
        history = b.get_ide_history(a)
        np.testing.assert_allclose(a**3 * history["rho_c_over_rho100"], p.DarkEnergy.omc_early, rtol=1e-12)
        ordinary = camb.set_params(
            H0=b.Params.H0,
            omch2=b.Params.omch2,
            ombh2=p.ombh2,
            mnu=0.06,
            nnu=3.046,
            tau=0.054,
            ns=0.973,
            As=2.1e-9,
            lmax=150,
            DoLateRadTruncation=False,
        )
        reference = camb.get_results(ordinary).get_lensed_scalar_cls(150)[2:, :2]
        np.testing.assert_allclose(b.get_lensed_scalar_cls(150)[2:, :2], reference, rtol=0.002)

    def test_number_conservation_and_scalar_force(self):
        p = params()
        result = camb.get_results(p)
        k = 0.02
        z = np.r_[1e8, np.geomspace(2e4, 1e3, 900)]
        eta = result.conformal_time(z)
        names = ["a", "H", "delta_cdm", "delta_phi_ide", "delta_phi_prime_ide", "v_cdm_synch_ide", "z_synch_ide"]
        a, hubble, dc, dphi, dphi_prime, vc, zs = result.get_time_evolution(k, eta, vars=names, lAccuracyBoost=1)[1:].T
        eta = eta[1:]
        history = result.get_ide_history(a)
        field = history["phi"]
        field_prime = np.gradient(field, eta)
        f, sigma, ratio = p.DarkEnergy.f_over_mpl, p.DarkEnergy.sigma_over_m, p.DarkEnergy.quark_mass_ratio
        xi = 4 * ratio / (1 + ratio) ** 2

        def root(x):
            return np.sqrt(1 - xi * np.sin(x / (2 * f)) ** 2)

        def mass(x):
            return 1 + 2 * sigma * root(x)

        def alpha(x):
            return -sigma * xi * np.sin(x / f) / (2 * f * root(x) * mass(x))

        step = 1e-5 * f
        alpha_phi = (alpha(field + step) - alpha(field - step)) / (2 * step)
        g100 = 3 * (100e3 / constants.c) ** 2
        # V' = -Lambda^4 B' = -Lambda^4 A alpha / (2 sigma).
        vpp = (
            -g100
            * p.DarkEnergy.V0_over_rho100
            * (mass(field + step) * alpha(field + step) - mass(field - step) * alpha(field - step))
            / (4 * sigma * step)
        )
        gc = g100 * a**2 * history["rho_c_over_rho100"]
        n_contrast = dc - alpha(field) * dphi
        n_source = -k * (zs + vc)
        euler = -(hubble + alpha(field) * field_prime) * vc + k * alpha(field) * dphi
        kg = (
            -2 * hubble * dphi_prime
            - k * zs * field_prime
            - (k**2 + a**2 * vpp) * dphi
            - gc * (alpha(field) * dc + alpha_phi * dphi)
        )
        for y, rhs in ((n_contrast, n_source), (vc, euler), (dphi_prime, kg)):
            self.assertLess(relative_rms_residual(np.gradient(y, eta) - rhs, rhs), 0.001)

"""Regression tests for the density-dependent CDM-to-DE transfer and its two perturbation closures."""

import pickle
import tempfile
import unittest
from ctypes import POINTER, byref, c_double, c_int
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

import camb
from camb.baseconfig import CAMBError, CAMBValueError, lib_import
from camb.tests.ide_cmb_test import max_scaled_difference

LMAX = 300


def parameters(*, xi=0.0, w=-0.9, wa=0.0, standard=False, mnu=0.06, closure="ppf", cs2=1.0):
    de = (
        {"dark_energy_model": closure}
        if standard
        else {
            "dark_energy_model": "IDEQ",
            "ide_perturbations": closure,
            "xi": xi,
        }
    )
    pars = camb.set_params(
        **de,
        w=w,
        wa=wa,
        cs2=cs2,
        H0=67.0,
        ombh2=0.02237,
        omch2=0.12,
        mnu=mnu,
        tau=0.0544,
        As=2.1e-9,
        ns=0.9649,
        lmax=LMAX,
        lens_potential_accuracy=0,
        DoLateRadTruncation=False,
    )
    pars.set_matter_power(redshifts=[1.0, 0.0], kmax=1, nonlinear=False, silent=True)
    return pars


def time_derivative(values, eta):
    """Fourth-order centered derivative on a uniform conformal time grid."""
    return (values[:-4] - 8 * values[1:-3] + 8 * values[3:-1] - values[4:]) / (12 * (eta[1] - eta[0]))


def dark_sector_conservation(tau, state, forcing, xi, w0, wa, cs2, k):
    a_i, h_i, z_i, rc, re = forcing(tau)
    dc_mass, de_mass, momentum = state
    w_i = w0 + wa * (1 - a_i)
    rate = xi * np.sqrt((rc + re) / 3) / a_i
    dlnrho = -3 * h_i * (1 + w_i) + rate
    velocity_i = momentum / ((1 + w_i) * re)
    pressure = cs2 * de_mass + re * ((w_i - cs2) * dlnrho - wa * a_i * h_i) * velocity_i / k
    perturb_q = rate * (de_mass + re * (dc_mass + de_mass) / (2 * (rc + re)))
    return (
        h_i * dc_mass - k * z_i * rc - perturb_q,
        h_i * (de_mass - 3 * pressure) - k * (momentum + z_i * (1 + w_i) * re) + perturb_q,
        k * pressure,
    )


class IDEQTest(unittest.TestCase):
    def test_reselecting_ideq_preserves_partial_updates(self):
        pars = parameters(xi=0.04, w=-0.85, wa=0.05, closure="fluid", cs2=0.1)
        for model in ("IDEQ", type(pars.DarkEnergy)):
            with self.subTest(model=model):
                updated = camb.set_params(pars.copy(), dark_energy_model=model, xi=-0.03)
                de = updated.DarkEnergy
                self.assertEqual((de.ide_q_model, de.ide_perturbations, de.cs2), ("hd_rho_de", "fluid", 0.1))
                self.assertEqual((de.w, de.wa, de.xi), (-0.85, 0.05, -0.03))
                self.assertTrue(updated.WantTransfer)

    def test_parameter_selection_and_ini_round_trip(self):
        names = camb.get_valid_numerical_params(dark_energy_model="IDEQ")
        self.assertTrue({"w", "wa", "xi", "cs2", "H0", "omch2"} <= names)
        self.assertNotIn("ide_perturbations", names)
        self.assertFalse({"V0_over_rho100", "omc_early", "beta", "lam"} & names)
        default = camb.set_params(dark_energy_model="IDEQ")
        self.assertEqual(default.DarkEnergy.w, -0.9)
        self.assertEqual(default.DarkEnergy.ide_perturbations, "ppf")
        self.assertEqual(default.DarkEnergy.cs2, 1.0)
        self.assertEqual(default.DarkEnergy.ide_q_model, "hd_rho_de")
        pars = parameters(xi=0.06, w=-0.86, wa=-0.2)
        expected = camb.get_background(pars, no_thermo=True).hubble_parameter([0.5, 2.0, 1000.0])
        explicit = camb.set_params(pars.copy(), ide_q_model="hd_rho_de")
        actual = camb.get_background(explicit, no_thermo=True).hubble_parameter([0.5, 2.0, 1000.0])
        np.testing.assert_allclose(actual, expected, rtol=1e-12)
        pars = camb.set_params(pars, ide_q_model="hd_rho_de", xi=-0.03)
        self.assertEqual((pars.DarkEnergy.xi, pars.DarkEnergy.w, pars.DarkEnergy.wa), (-0.03, -0.86, -0.2))
        self.assertTrue(pars.WantTransfer)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "ide.ini"
            camb.write_ini(pars, str(path))
            restored = camb.read_ini(str(path))
        self.assertIs(type(restored.DarkEnergy), type(pars.DarkEnergy))
        self.assertEqual(restored.DarkEnergy.ide_q_model, "hd_rho_de")
        self.assertEqual((restored.DarkEnergy.xi, restored.DarkEnergy.w, restored.DarkEnergy.wa), (-0.03, -0.86, -0.2))
        self.assertAlmostEqual(restored.H0, pars.H0)
        self.assertAlmostEqual(restored.omch2, pars.omch2)
        with self.assertRaises((CAMBError, ValueError)):
            camb.set_params(dark_energy_model="IDEQ", ide_q_model="unknown")

    def test_density_transfer_and_cdm_continuity_source(self):
        # Exercise the transfer coefficients and source used in the solver.
        # The finite difference independently perturbs both densities in Q.
        law = lib_import("DarkEnergyIDEQ", "", "EvaluateTransferLaw")
        law.argtypes = [POINTER(c_int)] + [POINTER(c_double)] * 6
        law.restype = None
        transfer = lib_import("DarkEnergyIDEQ", "", "LinearTransfer")
        transfer.argtypes = [POINTER(c_double)] * 8
        transfer.restype = None
        for xi in (-0.1, 0.1):
            for gc, gde, dc, dde in [(1.0, 1e-5, 0.7, 0.0), (0.3, 0.7, -0.4, 0.2)]:
                with self.subTest(xi=xi, gc=gc):
                    step = 1e-5
                    eps = np.array([-step, 0.0, step])
                    rho_c, rho_de = gc * (1 + eps * dc), gde * (1 + eps * dde)
                    q_minus, q, q_plus = xi * np.sqrt((rho_c + rho_de) / 3) * rho_de
                    frequency, power_c, power_de = c_double(), c_double(), c_double()
                    densities = [c_double(x) for x in (xi, gc, gde)]
                    law(byref(c_int(1)), *(byref(x) for x in [*densities, frequency, power_c, power_de]))
                    np.testing.assert_allclose(frequency.value * gde, q, rtol=1e-14)
                    delta_q, source = c_double(), c_double()
                    inputs = [c_double(x) for x in (q, gc, q * power_de.value, q * power_c.value, dc, dde)]
                    transfer(*(byref(x) for x in [*inputs, delta_q, source]))
                    derivative = (q_plus - q_minus) / (2 * step)
                    np.testing.assert_allclose(delta_q.value, derivative, rtol=1e-8)
                    np.testing.assert_allclose(source.value, (q * dc - derivative) / gc, rtol=1e-8)
                    if dde == 0:
                        # At fixed nonzero Q, removing the synchronous metric
                        # term leaves +1/2 for positive energy transfer into DE.
                        ratio = source.value / (q * dc / gc)
                        self.assertAlmostEqual(ratio, 1 - 0.5 * gc / (gc + gde), delta=1e-12)
                        self.assertAlmostEqual(ratio, 0.5, delta=6e-6)

    def test_background_against_independent_continuity_solution(self):
        w, wa = -0.9, -0.15
        a = np.geomspace(1e-5, 1.0, 41)
        for xi in (-0.08, 0.08):
            with self.subTest(xi=xi):
                result = camb.get_background(parameters(xi=xi, w=w, wa=wa, mnu=0), no_thermo=True)
                densities = result.get_background_densities(a)
                critical = densities["tot"][-1]
                omega_b = densities["baryon"][-1] / critical
                omega_r = (densities["photon"][-1] + densities["neutrino"][-1]) / critical
                present = np.array([densities[name][-1] for name in ("cdm", "de")]) / critical
                self.assertAlmostEqual(present[0], 0.12 / 0.67**2, delta=1e-9)

                def continuity(log_a, log_densities, xi, omega_b, omega_r):
                    a_i = np.exp(log_a)
                    rc, rde = np.exp(log_densities)
                    total = rc + rde + omega_b / a_i**3 + omega_r / a_i**4
                    rate = xi * np.sqrt((rc + rde) / total)
                    return -3 - rate * rde / rc, -3 * (1 + w + wa * (1 - a_i)) + rate

                reference = solve_ivp(
                    continuity,
                    (0, np.log(a[0])),
                    np.log(present),
                    t_eval=np.log(a[::-1]),
                    method="DOP853",
                    args=(xi, omega_b, omega_r),
                    rtol=1e-11,
                    atol=1e-12,
                )
                self.assertTrue(reference.success, reference.message)
                rc, rde = np.exp(reference.y[:, ::-1])
                for name, rho in (("cdm", rc), ("de", rde)):
                    np.testing.assert_allclose(densities[name] / critical, rho * a**4, rtol=2e-5)
                h = np.sqrt(rc + rde + omega_b / a**3 + omega_r / a**4)
                np.testing.assert_allclose(result.hubble_parameter(1 / a - 1), 67.0 * h, rtol=2e-5)

    def assert_matches_uncoupled(self, actual, reference, tolerance):
        z = np.array([0, 0.5, 2, 10, 1100])
        np.testing.assert_allclose(actual.hubble_parameter(z), reference.hubble_parameter(z), rtol=min(tolerance, 1e-5))
        np.testing.assert_allclose(
            actual.angular_diameter_distance(z), reference.angular_diameter_distance(z), rtol=min(tolerance, 1e-5)
        )
        for getter in ("get_unlensed_scalar_cls", "get_lensed_scalar_cls"):
            cl = getattr(actual, getter)(LMAX)[2:]
            ref = getattr(reference, getter)(LMAX)[2:]
            columns = (0, 1, 2) if getter == "get_lensed_scalar_cls" else (0, 1)
            for column in columns:
                self.assertLess(max_scaled_difference(cl[:, column], ref[:, column]), tolerance)
            te_scale = np.sqrt(ref[:, 0] * ref[:, 1])
            self.assertLess(np.max(np.abs(cl[:, 3] - ref[:, 3]) / te_scale), tolerance)
        self.assertLess(
            max_scaled_difference(
                actual.get_lens_potential_cls(LMAX)[2:, 0], reference.get_lens_potential_cls(LMAX)[2:, 0]
            ),
            tolerance,
        )
        for species in ("delta_tot", "delta_cdm", "Weyl"):
            spectrum = {"minkh": 0.005, "maxkh": 0.5, "npoints": 20, "var1": species, "var2": species}
            actual_pk = actual.get_matter_power_spectrum(**spectrum)[2]
            reference_pk = reference.get_matter_power_spectrum(**spectrum)[2]
            np.testing.assert_allclose(actual_pk, reference_pk, rtol=tolerance)
        np.testing.assert_allclose(actual.get_sigma8(), reference.get_sigma8(), rtol=tolerance)

    def test_zero_and_continuous_zero_limit(self):
        for w, wa in [(-1.0, 0.0), (-0.9, 0.0), (-0.9, -0.25)]:
            reference = camb.get_results(parameters(w=w, wa=wa, standard=True))
            for xi in (0.0, -1e-8, 1e-8) if (w, wa) == (-0.9, 0.0) else (0.0,):
                with self.subTest(w=w, wa=wa, xi=xi):
                    tolerance = 1e-10 if xi == 0 else 3e-4
                    self.assert_matches_uncoupled(camb.get_results(parameters(xi=xi, w=w, wa=wa)), reference, tolerance)

    def test_finite_coupling_crossing_and_exact_vacuum(self):
        w, wa, xi = -0.9, -0.25, 0.06
        crossing_a = 1 + (1 + w) / wa
        result = camb.get_results(parameters(xi=xi, w=w, wa=wa))
        times = result.conformal_time(1 / (crossing_a * np.array([0.999, 1.0, 1.001])) - 1)
        modes = result.get_time_evolution([0.001, 0.1], times, ["delta_cdm", "Weyl"], lAccuracyBoost=1)
        self.assertTrue(np.isfinite(modes).all())
        self.assertGreater(np.min(np.abs(modes)), 0)
        uncoupled = camb.get_results(parameters(w=w, wa=wa))
        self.assertGreater(abs(result.get_sigma8_0() / uncoupled.get_sigma8_0() - 1), 1e-3)
        with self.assertRaises((CAMBError, ValueError)):
            camb.get_results(parameters(xi=xi, w=-1.0))

    def test_weyl_and_cdm_evolution_sources(self):
        from camb import symbolic as s

        xi = 0.08
        result = camb.get_results(parameters(xi=xi))
        # These two symbolic outputs compile to CAMB's phi and phidot, the
        # latter being the actual source used in ISW = 2 * phidot * exp(-tau).
        eta = np.linspace(result.conformal_time(1.5), result.conformal_time(0.1), 251)

        for k in (0.001, 0.015):
            with self.subTest(k=k):
                variables = [s.phi, s.phi.diff(s.t), "a", s.Delta_c, s.Delta_de, s.z]
                phi, phi_dot, a, dc, dde, z = result.get_time_evolution(k, eta, variables, lAccuracyBoost=1).T
                error = time_derivative(phi, eta) - phi_dot[2:-2]
                self.assertLess(np.linalg.norm(error) / np.linalg.norm(phi_dot[2:-2]), 2e-4)

                # Now extract the interaction directly from the integrated CDM
                # solution, removing the synchronous metric source -k*z.
                gc, gde = result.get_background_densities(a, vars=["cdm", "de"], format="array").T
                q_over_c = xi * np.sqrt((gc + gde) / 3) / a * gde / gc
                source = q_over_c * (dc - dde - 0.5 * (gc * dc + gde * dde) / (gc + gde))
                error = time_derivative(dc, eta) + k * z[2:-2] - source[2:-2]
                self.assertLess(np.linalg.norm(error) / np.linalg.norm(source[2:-2]), 2e-4)

    def test_fluid_selectors_and_domain(self):
        pars = parameters(xi=0.04, w=-0.85, wa=-0.05, closure="fluid", cs2=0.1)
        pars = camb.set_params(pars, xi=0.03)
        self.assertEqual((pars.DarkEnergy.ide_perturbations, pars.DarkEnergy.cs2), ("fluid", 0.1))
        with tempfile.TemporaryDirectory() as directory:
            name = Path(directory) / "coupled-fluid.ini"
            camb.write_ini(pars, str(name))
            restored = camb.read_ini(str(name))
            de = restored.DarkEnergy
            self.assertEqual((de.ide_perturbations, de.cs2, de.xi), ("fluid", 0.1, 0.03))
        de = pickle.loads(pickle.dumps(pars.DarkEnergy))
        self.assertEqual((de.ide_q_model, de.ide_perturbations, de.cs2, de.xi), ("hd_rho_de", "fluid", 0.1, 0.03))

        for old_name in ("IDEFluidPPF", "IDE-Q"):
            with self.subTest(name=old_name), self.assertRaises((CAMBError, ValueError)):
                camb.set_params(dark_energy_model=old_name)
        # Start with valid exponential inputs; only the irrelevant selector should fail.
        exponential = {"dark_energy_model": "IDEExponential", "V0_over_rho100": 0.31, "omc_early": 0.12}
        for closure in ("ppf", "fluid"):
            with self.subTest(closure=closure), self.assertRaisesRegex(CAMBValueError, "only to IDEQ"):
                camb.set_params(**exponential, ide_perturbations=closure)
        for w, wa in [(-0.9, -0.2), (-1.0, 0.1), (-1.0, 0.0), (-0.875, -0.125)]:
            with self.subTest(w=w, wa=wa), self.assertRaises((CAMBError, ValueError)):
                camb.get_background(parameters(xi=0.03, closure="fluid", w=w, wa=wa), no_thermo=True)
        for s in (-0.01, 1.01):
            with self.subTest(cs2=s), self.assertRaises((CAMBError, ValueError)):
                camb.set_params(dark_energy_model="IDEQ", ide_perturbations="fluid", cs2=s)
        with self.assertRaises((CAMBError, ValueError)):
            camb.set_params(dark_energy_model="IDEQ", ide_perturbations="unknown")

    def test_fluid_zero_coupling_against_native_fluid(self):
        vacuum = parameters(w=-1, closure="fluid", cs2=0.1)
        self.assert_matches_uncoupled(
            camb.get_results(vacuum), camb.get_results(parameters(w=-1, standard=True)), 1e-10
        )
        for cs2, w, wa in [(0.0, -0.8, 0.05), (0.1, -1.12, 0.0), (1.0, -0.9, 0.0)]:
            with self.subTest(cs2=cs2, w=w, wa=wa):
                args = {"cs2": cs2, "w": w, "wa": wa, "closure": "fluid"}
                reference = camb.get_results(parameters(**args, standard=True))
                self.assert_matches_uncoupled(camb.get_results(parameters(**args)), reference, 1e-10)
                # Exercise the separately evolved, finite-interaction equations on approach to zero.
                self.assert_matches_uncoupled(camb.get_results(parameters(**args, xi=1e-8)), reference, 4e-4)

    def test_fluid_initial_growing_mode_and_start_convergence(self):
        from camb import symbolic as s

        k = 0.005
        common_times = [1, 5, 10, 100, 1000]
        # Uniform-total-density curvature in the flat, synchronous CDM frame.
        zeta = s.eta / 2 + s.delta / (3 * (s.rho + s.P))
        variables = [s.Delta_c, s.Delta_de, s.v_de, s.phi, zeta]
        for xi, w, wa, cs2 in [(0.04, -0.84, -0.04, 0.1), (-0.04, -1.15, 0.02, 1.0)]:
            with self.subTest(xi=xi, cs2=cs2):
                pars = parameters(closure="fluid", xi=xi, w=w, wa=wa, cs2=cs2, mnu=0)
                # The growing DE velocity starts at O((k*tau)^3), well below
                # the absolute tolerance used in a default CMB spectrum run.
                pars.Accuracy.IntTolBoost = 13
                result = camb.get_background(pars)
                trajectories = []
                # Both requested epochs precede CAMB's default start (0.1 Mpc for this k).
                for start in (0.01, 0.04):
                    evolution = result.get_time_evolution(k, [start, *common_times], variables, lAccuracyBoost=1)
                    dc, dde, velocity, _, zeta_initial = evolution[0]
                    self.assertGreater(abs(dc), 0)
                    w_early = w + wa
                    denominator = 4 + 3 * cs2 - 6 * w_early
                    self.assertAlmostEqual(dde / dc, (1 + w_early) * (4 - 3 * cs2) / denominator, delta=1e-6)
                    self.assertAlmostEqual(velocity / (k * start * dc), cs2 / denominator, delta=1e-6)
                    # At the first common time k*tau=0.005 in radiation domination.
                    self.assertAlmostEqual(evolution[1, -1] / zeta_initial, 1.0, delta=2e-5)
                    trajectories.append(evolution[1:])
                np.testing.assert_allclose(trajectories[0], trajectories[1], rtol=2e-3, atol=1e-15)

    def test_fluid_conservation_and_independent_evolution(self):
        from scipy.interpolate import CubicSpline

        from camb import symbolic as s

        # Evolve a^4 times the physical density and momentum perturbations in a
        # second solver. In these variables the equal and opposite energy sources
        # are explicit, and the CDM-aligned transfer supplies zero DE momentum.
        k = 0.005
        cases = [
            (0.08, -0.98, 0.014, 0.1),  # rho'_de passes through zero
            (-0.05, -1.14, 0.04, 1.0),  # time-dependent, entirely phantom CPL
            (0.04, -0.84, -0.03, 0.0),  # zero sound speed
        ]
        for xi, w0, wa, cs2 in cases:
            with self.subTest(xi=xi, cs2=cs2):
                pars = parameters(closure="fluid", xi=xi, w=w0, wa=wa, cs2=cs2)
                pars.Accuracy.IntTolBoost = 3
                result = camb.get_background(pars)
                eta = np.linspace(result.conformal_time(3.0), result.conformal_time(0.01), 401)
                variables = ["a", "H", s.z, s.Delta_c, s.Delta_de, s.v_de, s.phi, s.phi.diff(s.t)]
                a, hubble, z, dc, dde, velocity, phi, phi_dot = result.get_time_evolution(
                    k, eta, variables, lAccuracyBoost=1
                ).T
                gc, ge = result.get_background_densities(a, vars=["cdm", "de"], format="array").T
                w = w0 + wa * (1 - a)
                numeric = np.stack((gc * dc, ge * dde, ge * (1 + w) * velocity))
                # Interpolate only the homogeneous solution and the metric forcing.
                # The three perturbed dark-sector variables evolve independently.
                forcing = CubicSpline(eta, np.stack((a, hubble, z, gc, ge)), axis=1)

                ref = solve_ivp(
                    dark_sector_conservation,
                    (eta[0], eta[-1]),
                    numeric[:, 0],
                    args=(forcing, xi, w0, wa, cs2, k),
                    t_eval=eta,
                    method="DOP853",
                    rtol=1e-11,
                    atol=1e-22,
                )
                self.assertTrue(ref.success, ref.message)
                for got, expected in zip(numeric, ref.y):
                    np.testing.assert_allclose(got, expected, rtol=0, atol=5e-7 * np.max(np.abs(expected)) + 1e-23)

                # Independently measure the transfer from each continuity equation
                # and compare their sum with zero in units of the transfer itself.
                rate = xi * np.sqrt((gc + ge) / 3) / a
                dlnrho = -3 * hubble * (1 + w) + rate
                if xi == 0.08:
                    self.assertLess(np.min(dlnrho), 0)
                    self.assertGreater(np.max(dlnrho), 0)
                pressure = ge * (cs2 * dde + ((w - cs2) * dlnrho - wa * a * hubble) * velocity / k)
                pert_q = rate * ge * (dde + (gc * dc + ge * dde) / (2 * (gc + ge)))
                interior = slice(2, -2)
                de_gain = (
                    time_derivative(numeric[1], eta)
                    - (hubble * (numeric[1] - 3 * pressure) - k * (numeric[2] + z * (1 + w) * ge))[interior]
                )
                cdm_gain = time_derivative(numeric[0], eta) - (hubble * numeric[0] - k * z * gc)[interior]
                scale = np.linalg.norm(pert_q[interior])
                self.assertLess(np.linalg.norm(de_gain - pert_q[interior]) / scale, 1e-6)
                self.assertLess(np.linalg.norm(cdm_gain + pert_q[interior]) / scale, 3e-5)
                self.assertLess(np.linalg.norm(cdm_gain + de_gain) / scale, 4e-5)
                self.assertLess(
                    np.linalg.norm(time_derivative(phi, eta) - phi_dot[interior]) / np.linalg.norm(phi_dot[interior]),
                    2e-4,
                )

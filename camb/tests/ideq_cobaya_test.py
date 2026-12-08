"""Exercise the public IDEQ fluid-closure parameters through the Cobaya CAMB interface."""

import importlib.util
import unittest
from pathlib import Path

import numpy as np


@unittest.skipUnless(importlib.util.find_spec("cobaya"), "Cobaya not installed")
class IDEQCobayaTest(unittest.TestCase):
    def test_yaml_law_closure_and_sound_speed(self):
        from cobaya.model import get_model
        from cobaya.yaml import yaml_load

        def model_info(sound_speed_setting, sound_speed_param, law="hd_rho_de", closure="fluid", w=-0.85, xi=0.04):
            yaml = f"""
                theory:
                  camb:
                    stop_at_error: true
                    extra_args:
                      dark_energy_model: IDEQ
                      ide_q_model: {law}
                      ide_perturbations: {closure}
                      {sound_speed_setting}
                      lens_potential_accuracy: 0
                likelihood:
                  one:
                    requires:
                      Cl: {{tt: 100}}
                      Hubble: {{z: [0.5, 1]}}
                params:
                  xi: {xi}
                  w: {w}
                  wa: 0
                  H0: 67
                  ombh2: 0.02237
                  omch2: 0.12
                  mnu: 0.06
                  tau: 0.0544
                  As: 2.1e-9
                  ns: 0.9649
                  {sound_speed_param}
                """
            info = yaml_load(yaml)
            info["theory"]["camb"]["path"] = str(Path(__file__).resolve().parents[2])
            return info

        def evaluate(model, point):
            self.assertTrue(np.isfinite(model.logposterior(point).logpost))
            return model.provider.get_Hubble([0.5, 1.0]).copy(), model.provider.get_Cl()["tt"][2:31].copy()

        fixed = model_info("cs2: 0.01", "")
        with get_model(fixed) as model:
            h_fixed, tt_fixed = evaluate(model, {})

        sampled = model_info("", "cs2: {prior: {min: 0, max: 1}}")
        with get_model(sampled) as model:
            h_low, tt_low = evaluate(model, {"cs2": 0.01})
            h_high, tt_high = evaluate(model, {"cs2": 1.0})

        np.testing.assert_allclose(h_fixed, h_low, rtol=1e-10, atol=0)
        np.testing.assert_allclose(h_low, h_high, rtol=1e-10, atol=0)
        np.testing.assert_allclose(tt_fixed, tt_low, rtol=1e-8, atol=0)
        self.assertGreater(np.max(np.abs(tt_low / tt_high - 1)), 1e-4)

        for law in ("h_rho_de", "h_rho_c", "hd_rho_c"):
            with self.subTest(law=law):
                outputs = {}
                for closure, cs2 in [("ppf", 1), ("fluid", 0.1)]:
                    info = model_info(f"cs2: {cs2}", "", law=law, closure=closure, w=-1.2, xi=-0.04)
                    with get_model(info) as model:
                        outputs[closure] = evaluate(model, {})
                np.testing.assert_allclose(outputs["ppf"][0], outputs["fluid"][0], rtol=1e-10, atol=0)
                self.assertGreater(np.max(np.abs(outputs["ppf"][1] / outputs["fluid"][1] - 1)), 1e-5)

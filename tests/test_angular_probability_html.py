"""Focused checks for the self-contained AMPS HTML export."""

import json
import re
import unittest

import numpy as np

from alkali_pumping_app.ui.angular_camera import default_angular_camera
from alkali_pumping_app.ui.angular_probability_html import angular_probability_html


class AngularProbabilityHtmlTests(unittest.TestCase):
    def setUp(self):
        self.result = {
            "ground_states": [
                {"F": 0.5, "m": -0.5}, {"F": 0.5, "m": 0.5},
            ],
            "population": np.array([0.5, 0.5]),
            "q_axis": "z",
        }
        self.phasor = np.array([[0, 0.1], [0, 0]], dtype=complex)

    def test_embeds_one_cycle_and_current_view_without_external_assets(self):
        camera = default_angular_camera()
        camera.update(panX=24, panY=-12, zoom=1.3)
        html = angular_probability_html(
            self.result, 0.5, self.phasor, 1.0, 1.0,
            camera=camera, phase_deg=90,
        ).decode("utf-8")
        payload = json.loads(re.search(r"const payload = (\{.*?\});", html, re.S).group(1))
        self.assertEqual(len(payload["frames"]), 36)
        self.assertEqual(len(payload["frames"][0]["radii"]), 31 * 61)
        self.assertEqual(payload["phase_deg"], 90)
        self.assertEqual(payload["base"]["camera"]["panX"], 24)
        self.assertEqual(payload["base"]["camera"]["zoom"], 1.3)
        self.assertIn("function renderSurface(", html)
        self.assertIn("Double-click to center", html)
        self.assertNotIn("src=", html)

    def test_rejects_nonphysical_density_during_cycle(self):
        with self.assertRaisesRegex(ValueError, "physical range"):
            angular_probability_html(
                self.result, 0.5, self.phasor, 10.0, 1.0,
            )


if __name__ == "__main__":
    unittest.main()

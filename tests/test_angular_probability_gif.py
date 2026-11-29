"""Check the exported AMPS animation's duration and physical guard."""

from io import BytesIO
import unittest

import numpy as np
from PIL import Image

from alkali_pumping_app.ui.angular_camera import (
    angular_camera_matrix, default_angular_camera, normalized_angular_camera,
)
from alkali_pumping_app.ui.angular_probability_gif import (
    _canvas_surface_colors, _visible_axis_intervals, angular_probability_gif,
)


class AngularProbabilityGifTests(unittest.TestCase):
    def test_axis_is_clipped_only_where_a_surface_face_is_in_front(self):
        points = np.array([[2, -1], [8, -1], [5, 2]])
        faces = np.array([[0, 1, 2]])
        front = np.column_stack((np.zeros((3, 2)), np.ones(3)))
        visible = _visible_axis_intervals(
            np.array([0, 0]), np.array([10, 0]), 0, 0,
            points, front, faces, 1,
        )
        np.testing.assert_allclose(visible, [(0, 0.3), (0.7, 1)])
        behind = front.copy()
        behind[:, 2] = -1
        self.assertEqual(_visible_axis_intervals(
            np.array([0, 0]), np.array([10, 0]), 0, 0,
            points, behind, faces, 1,
        ), [(0.0, 1.0)])

    def test_export_palette_and_lighting_match_canvas(self):
        colors = _canvas_surface_colors(
            np.array([0.0, 0.35, 0.70, 1.0, 0.70]),
            np.array([1.0, 1.0, 1.0, 1.0, 0.74]),
        )
        np.testing.assert_array_equal(
            np.rint(colors[:, :3] * 255).astype(int),
            [[210, 95, 0], [245, 135, 0], [255, 185, 10],
             [255, 225, 48], [189, 137, 7]],
        )

    def setUp(self):
        self.result = {
            "ground_states": [
                {"F": 0.5, "m": -0.5}, {"F": 0.5, "m": 0.5},
            ],
            "population": np.array([0.5, 0.5]),
            "q_axis": "z",
            "atom_name": "Rb87",
        }
        self.phasor = np.array([[0, 0.1], [0, 0]], dtype=complex)

    def test_export_contains_one_four_second_cycle_at_live_resolution(self):
        data = angular_probability_gif(self.result, 0.5, self.phasor, 1.0, 1.0)
        self.assertTrue(data.startswith(b"GIF89a"))
        with Image.open(BytesIO(data)) as image:
            self.assertEqual(image.n_frames, 12)
            self.assertEqual(image.size, (660, 495))
            durations = []
            for frame in range(image.n_frames):
                image.seek(frame)
                durations.append(image.info["duration"])
            self.assertAlmostEqual(sum(durations), 4_000, delta=200)

    def test_rejects_nonphysical_density_during_cycle(self):
        with self.assertRaisesRegex(ValueError, "physical range"):
            angular_probability_gif(self.result, 0.5, self.phasor, 10.0, 1.0)

    def test_default_view_and_unrestricted_orientation(self):
        matrix = angular_camera_matrix(default_angular_camera())
        np.testing.assert_allclose(matrix @ matrix.T, np.eye(3), atol=1e-14)
        self.assertLess(matrix[0, 0], 0)  # x points left
        self.assertGreater(matrix[0, 1], 0)  # y points right
        self.assertGreater(matrix[1, 2], 0)  # z points up
        flipped = normalized_angular_camera({
            "orientation": [0, 1, 0, 0], "zoom": 1.8,
            "panX": 35, "panY": -20,
        })
        self.assertAlmostEqual(flipped["zoom"], 1.8)
        np.testing.assert_allclose(angular_camera_matrix(flipped) @ [0, 1, 0], [0, -1, 0])

    def test_export_uses_current_pan_and_phase(self):
        camera = default_angular_camera()
        camera.update(panX=120, panY=-40, zoom=1.2, viewportHeight=720)
        data = angular_probability_gif(
            self.result, 0.5, self.phasor, 1.0, 1.0,
            camera=camera, phase_deg=90,
        )
        with Image.open(BytesIO(data)) as image:
            self.assertEqual(image.n_frames, 12)
            self.assertEqual(image.size, (660, 720))
            pixels = np.asarray(image.convert("RGB"))
            gold = ((pixels[..., 0] > 120) & (pixels[..., 1] > 60)
                    & (pixels[..., 2] < 70))
            self.assertGreater(np.nonzero(gold)[1].mean(), 250)


if __name__ == "__main__":
    unittest.main()

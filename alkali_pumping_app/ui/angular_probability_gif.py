"""Export the selected weak-RF angular probability surface as a GIF."""

from math import pi
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from matplotlib.animation import PillowWriter
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.figure import Figure

from .angular_camera import angular_camera_matrix, normalized_angular_camera
from ..physics.spin_coherent import angular_probability_surface


_PALETTE_STOPS = np.array([0.0, 0.35, 0.70, 1.0])
_PALETTE_RGB = np.array([
    [176, 83, 8], [229, 119, 5], [255, 171, 14], [255, 211, 43],
], dtype=float)
_FRAMES_PER_CYCLE = 12
_CYCLES = 1
_FRAMES_PER_SECOND = 3  # The on-screen animation takes four seconds per cycle.
_CANVAS_WIDTH, _DEFAULT_CANVAS_HEIGHT = 660, 660


def _canvas_surface_colors(level, light):
    """Match the canvas's RGB interpolation, lighting, and integer rounding."""
    base = np.stack([
        np.interp(level, _PALETTE_STOPS, _PALETTE_RGB[:, channel])
        for channel in range(3)
    ], axis=-1)
    rgb = np.clip(np.floor(base * light[:, None] + 0.5), 0, 255) / 255
    return np.column_stack((rgb, np.ones(len(rgb))))


def angular_probability_gif(
    result, selected_F, phasor, amplitude_nT, omega_per_nT,
    *, camera=None, phase_deg=0,
):
    """Render one RF period from the current phase and camera snapshot.

    The GIF uses the page's visual four-second period, not physical RF time.
    Its orthographic projection, pan, zoom, and local-axis orientation follow
    the interactive canvas, including unrestricted trackball rotation.
    """
    camera = normalized_angular_camera(camera)
    canvas_height = camera.get("viewportHeight", _DEFAULT_CANVAS_HEIGHT)
    rotation = angular_camera_matrix(camera)
    states = result["ground_states"]
    populations = np.asarray(result["population"], dtype=float)
    manifold_population = sum(
        populations[i] for i, state in enumerate(states)
        if np.isclose(float(state["F"]), selected_F)
    )
    if manifold_population <= 0:
        raise ValueError("The selected manifold has no population.")

    theta, phi = np.meshgrid(
        np.linspace(0, pi, 31), np.linspace(0, 2 * pi, 61), indexing="ij"
    )
    unit_vectors = np.stack((
        np.sin(theta) * np.cos(phi),
        np.sin(theta) * np.sin(phi),
        np.cos(theta),
    ), axis=-1)
    rotated_units = unit_vectors @ rotation.T
    rows, columns = theta.shape
    row, column = np.indices((rows - 1, columns - 1))
    top_left = row * columns + column
    top_right = top_left + 1
    bottom_left = (row + 1) * columns + column
    bottom_right = bottom_left + 1
    faces = np.stack((
        np.stack((top_left, top_right, bottom_left), axis=-1),
        np.stack((top_right, bottom_right, bottom_left), axis=-1),
    ), axis=-2).reshape(-1, 3)

    drive = float(amplitude_nT) * float(omega_per_nT)
    base_density = np.diag(populations.astype(complex))
    phasor = np.asarray(phasor, dtype=complex)
    radii = []
    for frame in range(_FRAMES_PER_CYCLE):
        phase = np.deg2rad(phase_deg) + 2 * pi * frame / _FRAMES_PER_CYCLE
        oscillation = phasor * np.exp(-1j * phase)
        density = base_density + drive * (oscillation + oscillation.conj().T)
        if np.min(np.linalg.eigvalsh(density)) < -1e-9:
            raise ValueError(
                "This RF amplitude exceeds the physical range during the cycle. "
                "Reduce it before saving the GIF."
            )
        probability = angular_probability_surface(
            density, states, selected_F, theta, phi
        )
        radii.append(4 * pi * probability / manifold_population)

    center = np.array([
        _CANVAS_WIDTH / 2 + camera["panX"],
        canvas_height / 2 + camera["panY"],
    ])
    labels = {
        "z": ("x", "y", "z"),
        "x": ("y", "z", "x"),
        "y": ("z", "x", "y"),
    }[result["q_axis"]]
    # Match the live canvas's current aspect ratio and 31×61 surface mesh.
    figure = Figure(figsize=(6.6, canvas_height / 100), dpi=100, facecolor="white")
    axes = figure.add_axes((0, 0, 1, 1))

    # Matplotlib's GIF writer uses the already installed Pillow backend.
    with TemporaryDirectory(prefix="amps_gif_") as directory:
        path = Path(directory) / "angular_probability.gif"
        with PillowWriter(fps=_FRAMES_PER_SECOND).saving(figure, path, dpi=100) as writer:
            for frame in range(_CYCLES * _FRAMES_PER_CYCLE):
                radius = radii[frame % _FRAMES_PER_CYCLE]
                limit = max(1.1, float(radius.max()) * 1.05)
                scale = 0.43 * min(_CANVAS_WIDTH, canvas_height) * camera["zoom"] / limit
                axes.clear()
                axes.set(xlim=(0, _CANVAS_WIDTH), ylim=(canvas_height, 0))
                axes.set_aspect("equal")
                axes.set_axis_off()

                view = rotated_units * radius[..., None]
                points = np.empty((*radius.shape, 2))
                points[..., 0] = center[0] + scale * view[..., 0]
                points[..., 1] = center[1] - scale * view[..., 1]
                flat_points = points.reshape(-1, 2)
                flat_view = view.reshape(-1, 3)
                flat_radius = radius.ravel()
                depth = flat_view[faces, 2].mean(axis=1)
                order = np.argsort(depth)
                face_radius = flat_radius[faces].mean(axis=1)
                span = float(radius.max() - radius.min())
                level = (np.full_like(face_radius, 0.67) if span < 1e-7
                         else np.clip((face_radius - radius.min()) / span, 0, 1))
                midpoints = flat_view[faces].mean(axis=1)
                norm = np.maximum(np.linalg.norm(midpoints, axis=1), 1e-12)
                light = 0.54 + 0.48 * np.maximum(
                    (0.20 * midpoints[:, 0] - 0.55 * midpoints[:, 1]
                     + 0.81 * midpoints[:, 2]) / norm, 0,
                )
                colors = _canvas_surface_colors(level, light)
                axes.add_collection(PolyCollection(
                    flat_points[faces][order], facecolors=colors[order],
                    edgecolors="none", closed=True,
                ))

                # Draw the same visible latitude/longitude mesh as the live
                # canvas, omitting segments hidden on the back of the surface.
                mesh_segments = []
                for latitude in range(5, rows - 1, 5):
                    for longitude in range(columns - 1):
                        first = latitude * columns + longitude
                        second = first + 1
                        if flat_view[first, 2] > 0 and flat_view[second, 2] > 0:
                            mesh_segments.append(flat_points[[first, second]])
                for longitude in range(0, columns, 10):
                    for latitude in range(rows - 1):
                        first = latitude * columns + longitude
                        second = first + columns
                        if flat_view[first, 2] > 0 and flat_view[second, 2] > 0:
                            mesh_segments.append(flat_points[[first, second]])
                axes.add_collection(LineCollection(
                    mesh_segments, colors=[(105 / 255, 65 / 255, 12 / 255, 0.24)],
                    linewidths=0.7,
                ))

                axis_radii = (radius[rows // 2, 0],
                              radius[rows // 2, (columns - 1) // 4],
                              radius[0, 0])
                for index, (axis_radius, color, label) in enumerate(zip(
                    axis_radii, ("#a65050", "#56834d", "#4d69a5"), labels
                )):
                    direction = np.array([rotation[0, index], -rotation[1, index]])
                    start = center + scale * axis_radius * direction
                    tip = center + scale * 1.16 * limit * direction
                    axes.annotate(
                        "", xy=tip, xytext=start,
                        arrowprops={"arrowstyle": "-|>", "color": color,
                                    "lw": 2.0, "mutation_scale": 15},
                        annotation_clip=False,
                    )
                    axes.plot(*start, marker="o", markersize=3, color=color)
                    label_at = np.clip(tip + 8 * direction + (4, -4),
                                       (6, 38), (_CANVAS_WIDTH - 34, canvas_height - 8))
                    axes.text(*label_at, label, color=color, fontsize=22,
                              weight="bold", va="baseline")
                axes.text(18, 20,
                          f"F={selected_F:g}   cycle {frame // _FRAMES_PER_CYCLE + 1}/{_CYCLES}",
                          fontsize=10, color="#333")
                writer.grab_frame()
        return path.read_bytes()

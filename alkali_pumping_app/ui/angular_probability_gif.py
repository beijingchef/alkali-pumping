"""Export the selected weak-RF angular probability surface as a GIF."""

from math import pi
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from matplotlib.animation import PillowWriter
from matplotlib.collections import PolyCollection
from matplotlib.figure import Figure

from .angular_camera import angular_camera_matrix, normalized_angular_camera
from ..physics.spin_coherent import angular_probability_surface


_PALETTE_STOPS = np.array([0.0, 0.35, 0.70, 1.0])
_PALETTE_RGB = np.array([
    [210, 95, 0], [245, 135, 0], [255, 185, 10], [255, 225, 48],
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


def _visible_axis_intervals(start, tip, start_depth, tip_depth,
                            flat_points, flat_view, faces, limit):
    """Return ray intervals that are in front of every projected face."""
    triangles = flat_points[faces]
    depths = flat_view[faces, 2]
    a = triangles[:, 0]
    ab = triangles[:, 1] - a
    ac = triangles[:, 2] - a
    determinant = ab[:, 0] * ac[:, 1] - ab[:, 1] * ac[:, 0]
    valid = np.abs(determinant) >= 1e-10
    safe_determinant = np.where(valid, determinant, 1)

    def barycentric(point):
        offset = point - a
        second = (offset[:, 0] * ac[:, 1] - offset[:, 1] * ac[:, 0]) / safe_determinant
        third = (ab[:, 0] * offset[:, 1] - ab[:, 1] * offset[:, 0]) / safe_determinant
        return np.stack((1 - second - third, second, third), axis=-1)

    first = barycentric(start)
    last = barycentric(tip)
    lower = np.zeros(len(faces))
    upper = np.ones(len(faces))
    for coordinate in range(3):
        slope = last[:, coordinate] - first[:, coordinate]
        small = np.abs(slope) < 1e-12
        valid &= ~(small & (first[:, coordinate] < -1e-8))
        boundary = (-1e-8 - first[:, coordinate]) / np.where(small, 1, slope)
        lower = np.where(slope > 1e-12, np.maximum(lower, boundary), lower)
        upper = np.where(slope < -1e-12, np.minimum(upper, boundary), upper)

    difference = np.sum(first * depths, axis=1) - start_depth
    depth_slope = np.sum(last * depths, axis=1) - tip_depth - difference
    small = np.abs(depth_slope) < 1e-12
    epsilon = 1e-6 * limit
    valid &= ~(small & (difference <= epsilon))
    boundary = (epsilon - difference) / np.where(small, 1, depth_slope)
    lower = np.where(depth_slope > 1e-12, np.maximum(lower, boundary), lower)
    upper = np.where(depth_slope < -1e-12, np.minimum(upper, boundary), upper)
    hidden = np.column_stack((lower[valid & (upper > lower)],
                              upper[valid & (upper > lower)]))
    hidden = hidden[np.argsort(hidden[:, 0])]
    visible = []
    cursor = 0.0
    for begin, end in hidden:
        if begin > cursor:
            visible.append((cursor, float(begin)))
        cursor = max(cursor, float(end))
    if cursor < 1:
        visible.append((cursor, 1.0))
    return visible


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
                light = 0.74 + 0.32 * np.maximum(
                    (0.20 * midpoints[:, 0] - 0.55 * midpoints[:, 1]
                     + 0.81 * midpoints[:, 2]) / norm, 0,
                )
                colors = _canvas_surface_colors(level, light)
                axes.add_collection(PolyCollection(
                    flat_points[faces][order], facecolors=colors[order],
                    edgecolors="none", closed=True, zorder=1,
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
                    visible = _visible_axis_intervals(
                        start, tip, axis_radius * rotation[2, index],
                        1.16 * limit * rotation[2, index],
                        flat_points, flat_view, faces, limit,
                    )
                    delta = tip - start
                    for begin, end in visible:
                        segment = np.stack((start + begin * delta,
                                            start + end * delta))
                        axes.plot(segment[:, 0], segment[:, 1],
                                  color=color, lw=2.0, zorder=3)
                    if visible and visible[0][0] < 1e-8 and (
                        visible[0][1] * np.linalg.norm(delta) > 3
                    ):
                        axes.plot(*start, marker="o", markersize=3,
                                  color=color, zorder=3)
                    if not visible or visible[-1][1] < 1 - 1e-8:
                        continue
                    arrow_length = min(12, np.linalg.norm(delta))
                    if arrow_length > 0:
                        arrow_start = tip - arrow_length * delta / np.linalg.norm(delta)
                        axes.annotate(
                            "", xy=tip, xytext=arrow_start,
                            arrowprops={"arrowstyle": "-|>", "color": color,
                                        "lw": 2.0, "mutation_scale": 15},
                            annotation_clip=False, zorder=3,
                        )
                    label_at = np.clip(tip + 8 * direction + (4, -4),
                                       (6, 38), (_CANVAS_WIDTH - 34, canvas_height - 8))
                    axes.text(*label_at, label, color=color, fontsize=22,
                              weight="bold", va="baseline", zorder=3)
                axes.text(18, 20,
                          f"F={selected_F:g}   cycle {frame // _FRAMES_PER_CYCLE + 1}/{_CYCLES}",
                          fontsize=10, color="#333")
                writer.grab_frame()
        return path.read_bytes()

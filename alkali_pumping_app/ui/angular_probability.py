"""Interactive coherent-state angular probability surfaces."""

from math import pi

import numpy as np
import streamlit as st

from ..physics.spin_coherent import angular_probability_surface
from ..version import DISPLAY_VERSION
from .angular_camera import default_angular_camera, normalized_angular_camera
from .page_state import register_persistent_page_settings
from .angular_probability_renderer import SURFACE_JS


def _surface_component():
    # AppTest starts fresh sessions while keeping imported modules cached. Keep
    # one registration per release and session so timed redraws reuse the same
    # definition while a UI update replaces JavaScript cached by older sessions.
    component_key = f"_acc_angular_probability_component_{DISPLAY_VERSION}"
    if component_key in st.session_state:
        return st.session_state[component_key]
    component = st.components.v2.component(
    f"acc_angular_probability_surface_{DISPLAY_VERSION.replace('.', '_')}",
    html="""
<div class="surface-view">
  <canvas width="660" height="495" aria-label="Angular momentum probability surface; drag to rotate, double-click to center"></canvas>
</div>
""",
    css="""
.surface-view {
  display: flex; align-items: center; justify-content: center;
  width: 100%;
}
.surface-view canvas {
  display: block; box-sizing: border-box; max-width: 100%;
  width: auto; height: auto; aspect-ratio: 4 / 3; background: #fff;
  border: 1px solid #d8dce3; border-radius: 5px;
  cursor: grab; touch-action: none;
}
.surface-view canvas:active { cursor: grabbing; }
""",
    js=SURFACE_JS,
)
    st.session_state[component_key] = component
    return component


def render_angular_probability_surfaces(result, density_matrix, selected_F, *,
                                        key_prefix="acc_surface", controls_key=None):
    """Mount the selected manifold's interactive surface."""
    states = result["ground_states"]
    theta, phi = np.meshgrid(
        np.linspace(0.0, pi, 31), np.linspace(0.0, 2.0 * pi, 61),
        indexing="ij",
    )
    surface_component = _surface_component()
    manifold_population = sum(float(result["population"][i]) for i, state in enumerate(states)
                              if np.isclose(float(state["F"]), selected_F))
    probability = angular_probability_surface(density_matrix, states, selected_F, theta, phi)
    radius = 4.0 * pi * probability / manifold_population
    component_key = f"{key_prefix}_{selected_F:g}"
    register_persistent_page_settings([component_key])
    camera_state = st.session_state.get(component_key, {}).get("camera")
    camera = normalized_angular_camera(camera_state)
    surface_component(
        key=component_key,
        data={
            "n_theta": theta.shape[0], "n_phi": theta.shape[1],
            "radii": radius.ravel().tolist(),
            "radius_min": float(radius.min()), "radius_max": float(radius.max()),
            "limit": max(1.1, float(radius.max()) * 1.05),
            "camera": camera, "default_camera": default_angular_camera(),
            "camera_known": camera_state is not None,
            "camera_revision": st.session_state.get("_acc_camera_load_revision", 0),
            "controls_key": controls_key,
            "axis_labels": {
                "z": ["x", "y", "z"],
                "x": ["y", "z", "x"],
                "y": ["z", "x", "y"],
            }[result["q_axis"]],
        },
    )
    return float(radius.min()), float(radius.max()), camera

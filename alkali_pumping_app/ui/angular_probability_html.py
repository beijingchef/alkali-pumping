"""Self-contained interactive HTML export for one AMPS RF cycle."""

from html import escape
import json
from math import pi

import numpy as np

from ..physics.spin_coherent import angular_probability_surface
from .angular_camera import default_angular_camera, normalized_angular_camera
from .angular_probability_renderer import SURFACE_JS


_FRAME_COUNT = 36


def angular_probability_html(result, selected_F, phasor, amplitude_nT,
                             omega_per_nT, *, camera=None, phase_deg=0):
    """Embed the current camera, calculated cycle, and canvas renderer in HTML."""
    states = result["ground_states"]
    populations = np.asarray(result["population"], dtype=float)
    manifold_population = sum(
        populations[index] for index, state in enumerate(states)
        if np.isclose(float(state["F"]), selected_F)
    )
    if manifold_population <= 0:
        raise ValueError("The selected manifold has no population.")
    theta, phi = np.meshgrid(
        np.linspace(0, pi, 31), np.linspace(0, 2 * pi, 61), indexing="ij"
    )
    base_density = np.diag(populations.astype(complex))
    phasor = np.asarray(phasor, dtype=complex)
    drive = float(amplitude_nT) * float(omega_per_nT)
    frames = []
    for index in range(_FRAME_COUNT):
        phase = np.deg2rad(phase_deg) + 2 * pi * index / _FRAME_COUNT
        oscillation = phasor * np.exp(-1j * phase)
        density = base_density + drive * (oscillation + oscillation.conj().T)
        if np.min(np.linalg.eigvalsh(density)) < -1e-9:
            raise ValueError(
                "This RF amplitude exceeds the physical range during the cycle. "
                "Reduce it before saving the HTML."
            )
        probability = angular_probability_surface(
            density, states, selected_F, theta, phi
        )
        radius = 4 * pi * probability / manifold_population
        frames.append({
            "radii": radius.ravel().tolist(),
            "radius_min": float(radius.min()),
            "radius_max": float(radius.max()),
            "limit": max(1.1, float(radius.max()) * 1.05),
        })
    base = {
        "n_theta": theta.shape[0], "n_phi": theta.shape[1],
        "camera": normalized_angular_camera(camera),
        "default_camera": default_angular_camera(),
        "camera_known": True, "camera_revision": 0,
        "controls_key": None, "standalone": True,
        "axis_labels": {
            "z": ["x", "y", "z"],
            "x": ["y", "z", "x"],
            "y": ["z", "x", "y"],
        }[result["q_axis"]],
    }
    payload = json.dumps({
        "base": base, "frames": frames,
        "selected_F": float(selected_F),
        "population": float(manifold_population),
        "phase_deg": float(phase_deg),
    }, allow_nan=False, separators=(",", ":")).replace("<", "\\u003c")
    renderer = SURFACE_JS.replace(
        "export default function renderSurface(",
        "function renderSurface(", 1,
    )
    title = escape(f"F={selected_F:g} angular momentum probability surface")
    template = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
  body { margin: 0; padding: 16px; font: 14px system-ui, sans-serif; color: #222; }
  main { max-width: 820px; margin: auto; }
  .toolbar { display: flex; align-items: center; gap: 14px; flex-wrap: wrap; margin-bottom: 10px; }
  button { padding: 5px 14px; border: 1px solid #aaa; border-radius: 5px; background: white; cursor: pointer; }
  input[type="range"] { width: min(300px, 45vw); vertical-align: middle; }
  #surface-root { width: 100%; }
  .surface-view { display: flex; justify-content: center; }
  .surface-view canvas { display: block; width: min(100%, 660px); height: auto; aspect-ratio: 4 / 3;
    border: 1px solid #d8dce3; border-radius: 5px; background: white; cursor: grab; touch-action: none; }
  .surface-view canvas:active { cursor: grabbing; }
  .hint { color: #555; margin: 8px 0; }
</style>
</head>
<body>
<main>
  <div class="toolbar">
    <button id="play" type="button">Start</button>
    <strong id="manifold"></strong>
    <label>RF phase <input id="phase" type="range" min="0" max="35" step="1" value="0"></label>
    <span id="phase-value"></span>
  </div>
  <div id="surface-root"><div class="surface-view">
    <canvas width="660" height="495" aria-label="Interactive angular momentum probability surface"></canvas>
  </div></div>
  <p class="hint">Drag to rotate · Shift+drag to roll · Ctrl/middle-drag to pan · Scroll to zoom · Double-click to center</p>
</main>
<script type="module">
__RENDERER__
const payload = __PAYLOAD__;
const root = document.getElementById("surface-root");
const play = document.getElementById("play");
const phase = document.getElementById("phase");
const phaseValue = document.getElementById("phase-value");
document.getElementById("manifold").textContent = `F=${payload.selected_F}  (P_F=${payload.population.toPrecision(3)})`;
let frameIndex = 0;
let timer = null;
function drawFrame() {
  phase.value = String(frameIndex);
  phaseValue.textContent = `${(payload.phase_deg + frameIndex * 10) % 360}°`;
  renderSurface({
    data: { ...payload.base, ...payload.frames[frameIndex] },
    key: "standalone", parentElement: root,
    setStateValue: (name, value) => { if (name === "camera") root._camera = value; },
  });
}
function stop() { if (timer !== null) clearInterval(timer); timer = null; play.textContent = "Start"; }
play.onclick = () => {
  if (timer !== null) { stop(); return; }
  play.textContent = "Stop";
  timer = setInterval(() => { frameIndex = (frameIndex + 1) % payload.frames.length; drawFrame(); }, 4000 / payload.frames.length);
};
phase.oninput = () => { stop(); frameIndex = Number(phase.value); drawFrame(); };
drawFrame();
</script>
</body>
</html>
"""
    return (template.replace("__TITLE__", title)
            .replace("__RENDERER__", renderer)
            .replace("__PAYLOAD__", payload)).encode("utf-8")

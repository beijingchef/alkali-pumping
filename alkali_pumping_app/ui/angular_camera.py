"""Camera convention shared by the AMPS canvas and its GIF export."""

from math import cos, isfinite, sin, sqrt

import numpy as np


# Looking toward the quantization axis gives the reference's upward z arrow,
# left-down x arrow, right-down y arrow, and visible toroidal opening.
DEFAULT_YAW = -2.35
DEFAULT_PITCH = -0.68


def default_angular_camera():
    half_pitch, half_yaw = DEFAULT_PITCH / 2, DEFAULT_YAW / 2
    cp, sp = cos(half_pitch), sin(half_pitch)
    cy, sy = cos(half_yaw), sin(half_yaw)
    return {
        "orientation": [cp * cy, sp * cy, -sp * sy, cp * sy],
        "zoom": 1.0, "panX": 0.0, "panY": 0.0,
    }


def normalized_angular_camera(value):
    """Accept a finite unit quaternion and bounded zoom from component state."""
    camera = default_angular_camera()
    if not isinstance(value, dict):
        return camera
    try:
        orientation = [float(part) for part in value["orientation"]]
        norm = sqrt(sum(part * part for part in orientation))
        if len(orientation) != 4 or not all(map(isfinite, orientation)) or norm < 1e-12:
            return camera
        zoom = float(value.get("zoom", 1.0))
        pan_x = float(value.get("panX", 0.0))
        pan_y = float(value.get("panY", 0.0))
        viewport_height = float(value.get("viewportHeight", 660))
        if not all(map(isfinite, (zoom, pan_x, pan_y, viewport_height))):
            return camera
    except (KeyError, TypeError, ValueError, OverflowError):
        return camera
    camera["orientation"] = [part / norm for part in orientation]
    camera["zoom"] = min(2.5, max(0.5, zoom))
    camera["panX"] = pan_x
    camera["panY"] = pan_y
    if "viewportHeight" in value:
        camera["viewportHeight"] = int(min(4000, max(200, round(viewport_height))))
    return camera


def angular_camera_matrix(camera):
    """Map local x/y/z vectors to screen-right/up/depth coordinates."""
    w, x, y, z = normalized_angular_camera(camera)["orientation"]
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
        [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
    ])

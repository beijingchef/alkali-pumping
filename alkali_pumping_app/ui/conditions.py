"""Condition-file serialization and Streamlit session-state helpers."""

import json
import re
from datetime import datetime
from math import isfinite
from pathlib import Path

import streamlit as st
from .magnetic_field import validate_field_conditions
from .angular_camera import normalized_angular_camera
from .page_state import register_persistent_page_settings
from .tables import ZEEMAN_OPTIONAL_COLUMN_KEYS, ZEEMAN_DEFAULT_VISIBLE_COLUMN_KEYS

from ..version import CONDITION_SCHEMA_VERSION, PHYSICS_MODEL_VERSION


RF_FIELDS = (
    "axis",
    "observable",
    "manifold",
    "frequency_lower_hz",
    "frequency_upper_hz",
    "show_amplitude",
    "show_in_phase",
    "add_pi_in_phase",
    "show_quadrature",
    "add_pi_quadrature",
    "relaxation_normalized",
    "density_factor",
)


def _rf_condition_keys(label):
    return tuple(f"rf_{field}_{label}" for field in RF_FIELDS)


RF_CONDITION_KEYS = (*_rf_condition_keys("A"), *_rf_condition_keys("B"))

PROBE_FIELDS = (
    "source",
    "line",
    "transition",
    "det_rel",
    "k",
    "azimuth_deg",
    "ellipticity_deg",
    "path_length_cm",
    "signal",
    "response_component",
    "show_decomposition",
    "manifold",
    "show_manifold_decomposition",
    "show_amplitude",
    "show_in_phase",
    "add_pi_in_phase",
    "show_quadrature",
    "add_pi_quadrature",
)


def _probe_condition_keys(label):
    return tuple(f"probe_{field}_{label}" for field in PROBE_FIELDS)


PROBE_CONDITION_KEYS = (
    *_probe_condition_keys("A"),
    *_probe_condition_keys("B"),
)


def _pump_condition_keys(prefix):
    return tuple(
        f"{field}_{prefix}"
        for field in ("line", "transition", "det_rel", "intensity", "k", "pol")
    )


PUMP_CONDITION_KEYS = (
    *_pump_condition_keys("A1"),
    *_pump_condition_keys("A2"),
    *_pump_condition_keys("A3"),
    *_pump_condition_keys("B1"),
    *_pump_condition_keys("B2"),
    *_pump_condition_keys("B3"),
)

CONDITION_KEYS = (
    "condition_name",
    "atom_A_name",
    "atom_B_name",
    "density_mode",
    "density_ratio_B_to_A",
    "gamma_ER_A",
    "gamma_ER_B",
    "gamma_u_A",
    "gamma_u_B",
    "static_field_theta_deg",
    "static_field_phi_deg",
    "static_field_nT",
    "q_axis_A",
    "q_axis_B",
    "temperature_C_for_table",
    "n2_pressure_torr",
    "D1_width_A",
    "D2_width_A",
    "D1_shift_A",
    "D2_shift_A",
    "D1_width_B",
    "D2_width_B",
    "D1_shift_B",
    "D2_shift_B",
    *PUMP_CONDITION_KEYS,
    *RF_CONDITION_KEYS,
    *PROBE_CONDITION_KEYS,
)

DEFAULT_STARTUP_CONDITION = {
    "condition_name": "default-dual-alkali",
    "atom_A_name": "Rb87",
    "atom_B_name": "None",
    "density_mode": "Independent saturated-vapor curves",
    "density_ratio_B_to_A": 1.0,
    "gamma_ER_A": 10.0,
    "gamma_ER_B": 10.0,
    "gamma_u_A": 1.0,
    "gamma_u_B": 1.0,
    "static_field_theta_deg": 0,
    "static_field_phi_deg": 0,
    "static_field_nT": 0.0,
    "q_axis_A": "z",
    "q_axis_B": "z",
    "temperature_C_for_table": 23.0,
    "n2_pressure_torr": 0.0,
    "D1_width_A": 17.8,
    "D2_width_A": 18.1,
    "D1_shift_A": -8.25,
    "D2_shift_A": -5.9,
    "D1_width_B": 17.8,
    "D2_width_B": 18.1,
    "D1_shift_B": -8.25,
    "D2_shift_B": -5.9,
    "line_A1": "D1",
    "transition_A1": "2→2",
    "det_rel_A1": 450.0,
    "intensity_A1": 10.0,
    "k_A1": "x",
    "pol_A1": "linear z",
    "line_A2": "D1",
    "transition_A2": "1→2",
    "det_rel_A2": 0.0,
    "intensity_A2": 10.0,
    "k_A2": "x",
    "pol_A2": "linear z",
    "line_A3": "D1",
    "transition_A3": "2→2",
    "det_rel_A3": 0.0,
    "intensity_A3": 0.0,
    "k_A3": "x",
    "pol_A3": "linear z",
    "line_B1": "D1",
    "transition_B1": "2→2",
    "det_rel_B1": 450.0,
    "intensity_B1": 10.0,
    "k_B1": "x",
    "pol_B1": "linear z",
    "line_B2": "D1",
    "transition_B2": "1→2",
    "det_rel_B2": 0.0,
    "intensity_B2": 10.0,
    "k_B2": "x",
    "pol_B2": "linear z",
    "line_B3": "D1",
    "transition_B3": "2→2",
    "det_rel_B3": 0.0,
    "intensity_B3": 0.0,
    "k_B3": "x",
    "pol_B3": "linear z",
    "rf_axis_A": "x",
    "rf_observable_A": "Fx",
    "rf_manifold_A": "Both",
    "rf_frequency_lower_hz_A": 0.0,
    "rf_frequency_upper_hz_A": 100.0,
    "rf_show_amplitude_A": True,
    "rf_show_in_phase_A": False,
    "rf_add_pi_in_phase_A": False,
    "rf_show_quadrature_A": False,
    "rf_add_pi_quadrature_A": False,
    "rf_relaxation_normalized_A": False,
    "rf_density_factor_A": False,
    "rf_axis_B": "x",
    "rf_observable_B": "Fx",
    "rf_manifold_B": "Both",
    "rf_frequency_lower_hz_B": 0.0,
    "rf_frequency_upper_hz_B": 100.0,
    "rf_show_amplitude_B": True,
    "rf_show_in_phase_B": False,
    "rf_add_pi_in_phase_B": False,
    "rf_show_quadrature_B": False,
    "rf_add_pi_quadrature_B": False,
    "rf_relaxation_normalized_B": False,
    "rf_density_factor_B": False,
    "probe_source_A": "PumpA1 weak",
    "probe_line_A": "D1",
    "probe_transition_A": "2→2",
    "probe_det_rel_A": 1000.0,
    "probe_k_A": "x",
    "probe_azimuth_deg_A": 45.0,
    "probe_ellipticity_deg_A": 0.0,
    "probe_path_length_cm_A": 1.0,
    "probe_signal_A": "rotation",
    "probe_response_component_A": "Total",
    "probe_show_decomposition_A": False,
    "probe_manifold_A": "Total",
    "probe_show_manifold_decomposition_A": False,
    "probe_show_amplitude_A": True,
    "probe_show_in_phase_A": False,
    "probe_add_pi_in_phase_A": False,
    "probe_show_quadrature_A": False,
    "probe_add_pi_quadrature_A": False,
    "probe_source_B": "PumpB1 weak",
    "probe_line_B": "D1",
    "probe_transition_B": "2→2",
    "probe_det_rel_B": 1000.0,
    "probe_k_B": "x",
    "probe_azimuth_deg_B": 45.0,
    "probe_ellipticity_deg_B": 0.0,
    "probe_path_length_cm_B": 1.0,
    "probe_signal_B": "rotation",
    "probe_response_component_B": "Total",
    "probe_show_decomposition_B": False,
    "probe_manifold_B": "Total",
    "probe_show_manifold_decomposition_B": False,
    "probe_show_amplitude_B": True,
    "probe_show_in_phase_B": False,
    "probe_add_pi_in_phase_B": False,
    "probe_show_quadrature_B": False,
    "probe_add_pi_quadrature_B": False,
}

PREVIOUS_CONDITION_SCHEMA_VERSION = "6.16"
MAIN_PANEL_DEFAULTS = {
    **{f"zeeman_visible_columns_{label}": list(ZEEMAN_DEFAULT_VISIBLE_COLUMN_KEYS)
       for label in ("A", "B")},
    **{f"acc_surface_manifold_F_{label}": None for label in ("A", "B")},
    **{f"acc_surface_frequency_hz_{label}": None for label in ("A", "B")},
    **{f"acc_surface_amplitude_nT_{label}": 0.1 for label in ("A", "B")},
    **{f"acc_surface_phase_deg_{label}": 0 for label in ("A", "B")},
    **{f"surface_cameras_{label}": {} for label in ("A", "B")},
}


def _validated_main_panel(values, conditions):
    if not isinstance(values, dict):
        raise ValueError("The condition file needs a main_panel object.")
    missing = [key for key in MAIN_PANEL_DEFAULTS if key not in values]
    unknown = [key for key in values if key not in MAIN_PANEL_DEFAULTS]
    if missing or unknown:
        raise ValueError("Invalid main_panel fields: " + ", ".join(missing + unknown))
    result = {}
    for label in ("A", "B"):
        visible_key = f"zeeman_visible_columns_{label}"
        visible = values[visible_key]
        if (not isinstance(visible, list) or any(not isinstance(key, str) for key in visible)
                or len(visible) != len(set(visible))
                or any(key not in ZEEMAN_OPTIONAL_COLUMN_KEYS for key in visible)):
            raise ValueError(f"Invalid {visible_key} selection.")
        result[visible_key] = list(visible)
        f_key = f"acc_surface_manifold_F_{label}"
        selected_f = values[f_key]
        if selected_f is not None and (isinstance(selected_f, bool)
                                       or not isinstance(selected_f, (int, float))
                                       or not isfinite(selected_f) or selected_f < 0):
            raise ValueError(f"Invalid {f_key}.")
        result[f_key] = selected_f
        frequency_key = f"acc_surface_frequency_hz_{label}"
        frequency = values[frequency_key]
        if frequency is not None and (isinstance(frequency, bool)
                                      or not isinstance(frequency, (int, float))
                                      or not isfinite(frequency) or frequency <= 0):
            raise ValueError(f"Invalid {frequency_key}.")
        result[frequency_key] = frequency
        amplitude_key = f"acc_surface_amplitude_nT_{label}"
        amplitude = values[amplitude_key]
        if (isinstance(amplitude, bool) or not isinstance(amplitude, (int, float))
                or not isfinite(amplitude) or amplitude < 0):
            raise ValueError(f"Invalid {amplitude_key}.")
        result[amplitude_key] = amplitude
        phase_key = f"acc_surface_phase_deg_{label}"
        phase = values[phase_key]
        if type(phase) is not int or phase < 0 or phase > 360 or phase % 10:
            raise ValueError(f"Invalid {phase_key}.")
        result[phase_key] = phase
        cameras_key = f"surface_cameras_{label}"
        cameras = values[cameras_key]
        if not isinstance(cameras, dict):
            raise ValueError(f"Invalid {cameras_key}.")
        result[cameras_key] = {}
        for manifold, camera in cameras.items():
            if not isinstance(manifold, str) or not re.fullmatch(r"\d+(?:\.5)?", manifold):
                raise ValueError(f"Invalid camera manifold in {cameras_key}.")
            if (not isinstance(camera, dict) or not isinstance(camera.get("orientation"), list)
                    or len(camera["orientation"]) != 4):
                raise ValueError(f"Invalid camera in {cameras_key}.")
            try:
                numbers = [*camera["orientation"], camera["zoom"], camera["panX"], camera["panY"]]
                if "viewportHeight" in camera:
                    numbers.append(camera["viewportHeight"])
                if any(isinstance(value, bool) or not isinstance(value, (int, float))
                       or not isfinite(value) for value in numbers):
                    raise ValueError
                if sum(value * value for value in camera["orientation"]) < 1e-24:
                    raise ValueError
                if not 0.5 <= camera["zoom"] <= 2.5:
                    raise ValueError
                if "viewportHeight" in camera and not 200 <= camera["viewportHeight"] <= 4000:
                    raise ValueError
            except (KeyError, ValueError, TypeError):
                raise ValueError(f"Invalid camera in {cameras_key}.") from None
            result[cameras_key][manifold] = normalized_angular_camera(camera)
    return result


def current_main_panel_values():
    values = {key: st.session_state.get(key, default)
              for key, default in MAIN_PANEL_DEFAULTS.items()}
    for label in ("A", "B"):
        cameras = {}
        pattern = re.compile(rf"acc_surface_{label}_(\d+(?:\.5)?)$")
        for key in st.session_state:
            match = pattern.fullmatch(key)
            if match:
                state = st.session_state[key]
                if isinstance(state, dict) and isinstance(state.get("camera"), dict):
                    cameras[match.group(1)] = state["camera"]
        values[f"surface_cameras_{label}"] = cameras
    return values


def clean_condition_name(value):
    name = str(value or "").strip()
    if name.lower().endswith(".json"):
        name = name[:-5].rstrip()
    return name or "default"


def sync_condition_save_name():
    """Synchronize the download filename with the visible condition field."""
    save_name = clean_condition_name(st.session_state.get("condition_name"))
    st.session_state["_condition_save_name"] = save_name
    return save_name


def build_condition_payload(values, main_panel=None):
    conditions = {key: values.get(key) for key in CONDITION_KEYS}
    validate_field_conditions(conditions)
    conditions["condition_name"] = clean_condition_name(conditions.get("condition_name"))
    if main_panel is None:
        main_panel = MAIN_PANEL_DEFAULTS
    return {
        "app": "alkali_pumping",
        "format": "alkali_pumping_conditions",
        "version": CONDITION_SCHEMA_VERSION,
        "physics_model": PHYSICS_MODEL_VERSION,
        "saved_at": datetime.now().isoformat(timespec="seconds"),
        "conditions": conditions,
        "main_panel": _validated_main_panel(main_panel, conditions),
    }


def current_condition_values(condition_name=None):
    values = {key: st.session_state.get(key) for key in CONDITION_KEYS}
    if condition_name is not None:
        values["condition_name"] = condition_name
    return values


def prepare_condition_download():
    """Snapshot current ACC settings after pending widget callbacks finish."""
    name = sync_condition_save_name()
    payload = build_condition_payload(current_condition_values(name), current_main_panel_values())
    return json.dumps(payload, indent=2), f"{name}.json"


def normalize_rf_frequency_bounds(label="A", prefer="lower"):
    lower_key = f"rf_frequency_lower_hz_{label}"
    upper_key = f"rf_frequency_upper_hz_{label}"
    lower = max(0.0, float(st.session_state.get(lower_key, 0.0)))
    upper = max(0.0, float(st.session_state.get(upper_key, lower)))
    if lower > upper:
        if prefer == "upper":
            lower = upper
        else:
            upper = lower
    st.session_state[lower_key] = lower
    st.session_state[upper_key] = upper


def apply_loaded_condition_dict(payload, *, source_name=None):
    if not isinstance(payload, dict):
        raise ValueError("The loaded file is not a JSON object.")
    if payload.get("app") != "alkali_pumping":
        raise ValueError("This is not an alkali_pumping condition file.")
    if payload.get("format") != "alkali_pumping_conditions":
        raise ValueError("The JSON file is not an alkali_pumping condition file.")
    conditions = payload.get("conditions")
    if not isinstance(conditions, dict):
        raise ValueError("The JSON file does not contain a conditions object.")

    version = payload.get("version")
    if version not in (CONDITION_SCHEMA_VERSION, PREVIOUS_CONDITION_SCHEMA_VERSION):
        raise ValueError(
            f"Unsupported condition-file version; expected {CONDITION_SCHEMA_VERSION} or {PREVIOUS_CONDITION_SCHEMA_VERSION}."
        )
    loaded_conditions = dict(conditions)
    missing = [key for key in CONDITION_KEYS if key not in loaded_conditions]
    if missing:
        raise ValueError("The condition file is missing required fields: " + ", ".join(missing))
    unknown = [key for key in loaded_conditions if key not in CONDITION_KEYS]
    if unknown:
        raise ValueError("The condition file contains unknown fields: " + ", ".join(unknown))
    validate_field_conditions(loaded_conditions)
    for field in ('static_field_theta_deg', 'static_field_phi_deg'):
        loaded_conditions[field] = int(loaded_conditions[field])
    for label in ("A", "B"):
        uniform = loaded_conditions[f"gamma_u_{label}"]
        if (isinstance(uniform, bool) or not isinstance(uniform, (int, float))
                or not isfinite(uniform) or uniform < 0):
            raise ValueError(f"Invalid uniform relaxation rate for Alkali {label}.")
        if loaded_conditions[f"rf_manifold_{label}"] not in ("Fa", "Fb", "Both"):
            raise ValueError(f"Invalid RF manifold for Alkali {label}.")
        if loaded_conditions[f"probe_manifold_{label}"] not in ("Total", "Fa", "Fb"):
            raise ValueError(f"Invalid probe manifold for Alkali {label}.")

    main_panel = (_validated_main_panel(payload.get("main_panel"), loaded_conditions)
                  if version == CONDITION_SCHEMA_VERSION
                  else _validated_main_panel(MAIN_PANEL_DEFAULTS, loaded_conditions))

    loaded_name = clean_condition_name(
        Path(source_name).name if source_name else loaded_conditions["condition_name"]
    )
    loaded_conditions["condition_name"] = loaded_name
    for key in CONDITION_KEYS:
        value = loaded_conditions.get(key)
        if value is not None:
            st.session_state[key] = value
    for key, value in main_panel.items():
        if not key.startswith("surface_cameras_"):
            st.session_state[key] = value
    for label in ("A", "B"):
        pattern = re.compile(rf"acc_surface_{label}_\d+(?:\.5)?$")
        for key in list(st.session_state):
            if pattern.fullmatch(key):
                del st.session_state[key]
        for manifold, camera in main_panel[f"surface_cameras_{label}"].items():
            st.session_state[f"acc_surface_{label}_{manifold}"] = {"camera": camera}
        register_persistent_page_settings(
            f"acc_surface_{label}_{manifold}"
            for manifold in main_panel[f"surface_cameras_{label}"]
        )
    st.session_state["_acc_camera_load_revision"] = st.session_state.get("_acc_camera_load_revision", 0) + 1
    st.session_state["_condition_save_name"] = loaded_name
    normalize_rf_frequency_bounds("A")
    normalize_rf_frequency_bounds("B")
    st.session_state["_last_atom_names_for_defaults"] = {
        "A": loaded_conditions["atom_A_name"],
        "B": loaded_conditions["atom_B_name"],
    }
    return loaded_name


def load_condition_callback():
    uploaded = st.session_state.get("condition_file_uploader")
    if uploaded is None:
        return
    st.session_state.pop("_condition_load_message", None)
    try:
        payload = json.loads(uploaded.getvalue().decode("utf-8"))
        apply_loaded_condition_dict(payload, source_name=getattr(uploaded, "name", None))
        st.session_state.pop("_condition_load_error", None)
    except Exception as exc:
        st.session_state["_condition_load_error"] = str(exc)

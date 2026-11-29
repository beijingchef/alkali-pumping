"""ACC-Magnetometer analysis page for the Alkali Pumping application."""

from hashlib import sha256
import pickle
from time import monotonic

import numpy as np
import pandas as pd
import streamlit as st

from alkali_pumping_app.physics import *
from alkali_pumping_app.ui.conditions import *
from alkali_pumping_app.ui.downloads import save_button_with_immediate_download, update_settings_download_snapshot
from alkali_pumping_app.ui.exports import (
    dataframe_to_csv_bytes,
    weak_probe_export_dataframe,
    manifold_rf_export_dataframe,
)
from alkali_pumping_app.ui.population_plot import render_population_plot as _render_population_plot
from alkali_pumping_app.ui.angular_probability import render_angular_probability_surfaces
from alkali_pumping_app.ui.angular_probability_gif import angular_probability_gif
from alkali_pumping_app.ui.angular_probability_html import angular_probability_html
from alkali_pumping_app.ui.hover_response_plot import render_hover_response_plot
from alkali_pumping_app.ui.magnetic_field import render_field_controls
from alkali_pumping_app.ui.page_state import register_persistent_page_settings, preserve_persistent_page_settings
from alkali_pumping_app.physics.field_geometry import static_field_vector_nT
from alkali_pumping_app.ui.magnetometry_cache import (
    models_cached, equilibrium_cached, contexts_cached, atomic_cached, optical_cached,
)
from alkali_pumping_app.physics.rf_response import weak_rf_density_phasor
from alkali_pumping_app.ui.rf_display import (
    prepare_weak_rf_plot_values,
    rf_component_legend_label,
)
from alkali_pumping_app.ui.tables import (
    ZEEMAN_COLUMN_LABELS,
    ZEEMAN_DEFAULT_VISIBLE_COLUMN_KEYS,
    ZEEMAN_OPTIONAL_COLUMN_KEYS,
    render_transition_table_html,
    render_zeeman_properties_table_html,
)
from alkali_pumping_app.ui.text import (
    accent_caption,
    inactive_aware_label,
    line_center_detuning_caption,
    pump_rate_caption,
)
from alkali_pumping_app.ui.uploads import open_file_button
from alkali_pumping_app.version import CONDITION_SCHEMA_VERSION


register_persistent_page_settings(
    (
        *CONDITION_KEYS,
        "pump_configuration_tab",
        "probe_configuration_tab",
        "result_species_tab",
        *(f"acc_field_response_open_{label}" for label in ("A", "B")),
        "zeeman_visible_columns_A",
        "zeeman_visible_columns_B",
        *(f"acc_surface_manifold_F_{label}" for label in ("A", "B")),
        "acc_auto_update",
        *(f"acc_surface_{field}_{label}" for field in ("open", "frequency_hz", "amplitude_nT", "phase_deg")
          for label in ("A", "B")),
        *(f"acc_{section}_open_{label}" for label in ("A", "B")
          for section in ("zeeman", "atomic", "optical", "transitions", "rate_matrices")),
    )
)

st.html(
    """
    <style>
    [data-testid="stMainBlockContainer"] {
        max-width: none;
        padding-left: 2rem;
        padding-right: 2rem;
    }
    @media (max-width: 700px) {
        [data-testid="stMainBlockContainer"] {
            padding-left: 1rem;
            padding-right: 1rem;
        }
    }
    /* Open response sections must contribute their full content height to
       page scrolling, even after neighboring expanders have collapsed. */
    [data-testid="stExpander"] details[open] {
        height: auto !important;
        overflow: visible !important;
    }
    div[data-testid="stPopoverBody"]:has(.st-key-zeeman_column_options_A),
    div[data-testid="stPopoverBody"]:has(.st-key-zeeman_column_options_B) {
        max-height: calc(100vh - 2rem);
    }
    div[role="listbox"] {
        max-height: calc(100vh - 8rem);
    }
    </style>
    """
)


for _key, _value in DEFAULT_STARTUP_CONDITION.items():
    st.session_state.setdefault(_key, _value)
st.session_state.setdefault(
    "_condition_save_name",
    clean_condition_name(st.session_state["condition_name"]),
)


def _translate_transitions_for_alkali_change(label):
    """Keep each pump on the same relative hyperfine branch."""
    previous_atom_name = st.session_state["_last_atom_names_for_defaults"].get(label)
    new_atom_name = st.session_state[f"atom_{label}_name"]
    old_atom = ATOMS.get(previous_atom_name)
    new_atom = ATOMS.get(new_atom_name)
    for pump_number in (1, 2, 3):
        prefix = f"{label}{pump_number}"
        transition_key = f"transition_{prefix}"
        st.session_state[transition_key] = relative_hyperfine_transition_label(
            old_atom,
            new_atom,
            st.session_state.get(f"line_{prefix}", "D1"),
            st.session_state.get(transition_key),
            allowed_only=True,
        )
    probe_transition_key = f"probe_transition_{label}"
    st.session_state[probe_transition_key] = relative_hyperfine_transition_label(
        old_atom,
        new_atom,
        st.session_state.get(f"probe_line_{label}", "D1"),
        st.session_state.get(probe_transition_key),
        allowed_only=True,
    )
for _key in ("q_axis_A", "q_axis_B", *RF_CONDITION_KEYS):
    # These condition keys were widget-bound before v6.1.6. Reassigning them
    # protects existing sessions from Streamlit's lazy-widget cleanup.
    st.session_state[_key] = st.session_state[_key]
st.session_state.setdefault(
    "_last_atom_names_for_defaults",
    {
        "A": DEFAULT_STARTUP_CONDITION["atom_A_name"],
        "B": DEFAULT_STARTUP_CONDITION["atom_B_name"],
    },
)

def _n2_coefficients(label):
    return {
        "D1": {
            "width": float(st.session_state[f"D1_width_{label}"]),
            "shift": float(st.session_state[f"D1_shift_{label}"]),
        },
        "D2": {
            "width": float(st.session_state[f"D2_width_{label}"]),
            "shift": float(st.session_state[f"D2_shift_{label}"]),
        },
    }


def _initialize_atom_coefficients(label, atom_name):
    """Apply atom defaults only when a real selector changes manually."""
    previous = st.session_state["_last_atom_names_for_defaults"].get(label)
    if previous == atom_name:
        return
    if atom_name == "None":
        st.session_state["_last_atom_names_for_defaults"][label] = atom_name
        return
    for line in ("D1", "D2"):
        st.session_state[f"{line}_width_{label}"] = DEFAULT_N2_COEFFS[atom_name][line]["width"]
        st.session_state[f"{line}_shift_{label}"] = DEFAULT_N2_COEFFS[atom_name][line]["shift"]
    st.session_state["_last_atom_names_for_defaults"][label] = atom_name


def _prepare_beam_state(prefix, atom_name, n2_coeffs, default_Fg, q_axis_value):
    """Normalize a pump's state before any tab-local widgets are instantiated."""
    atom = ATOMS[atom_name]
    line_key = f"line_{prefix}"
    if st.session_state.get(line_key) not in ("D1", "D2"):
        st.session_state[line_key] = "D1"
    line = st.session_state[line_key]

    k_key = f"k_{prefix}"
    if st.session_state.get(k_key) not in ("z", "x", "y"):
        st.session_state[k_key] = "x"
    pol_key = f"pol_{prefix}"
    pol_options = allowed_polarizations(st.session_state[k_key])
    if st.session_state.get(pol_key) not in pol_options:
        st.session_state[pol_key] = pol_options[0]

    transition_options = transition_choice_labels(
        atom, line, n2_pressure_torr, n2_coeffs, allowed_only=True
    )
    transition_key = f"transition_{prefix}"
    if st.session_state.get(transition_key) not in transition_options:
        st.session_state[transition_key] = default_transition_label(
            atom,
            line,
            n2_pressure_torr,
            n2_coeffs,
            default_Fg,
            default_Fg,
            allowed_only=True,
        )
    # These keys were widget-bound before v6.1.2. Reassigning them detaches
    # existing sessions from Streamlit's stale-widget cleanup during upgrade.
    for field in ("line", "transition", "det_rel", "intensity", "k", "pol"):
        state_key = f"{field}_{prefix}"
        st.session_state[state_key] = st.session_state[state_key]


def _beam_from_state(
    prefix, target_label, atom_name, n2_coeffs, active, q_axis_value, placeholder=None
):
    atom = ATOMS[atom_name]
    line = st.session_state[f"line_{prefix}"]
    transition = st.session_state[f"transition_{prefix}"]
    det_rel = float(st.session_state[f"det_rel_{prefix}"])
    detuning, selected = absolute_detuning_from_transition_choice(
        atom=atom,
        line=line,
        transition_label=transition,
        relative_detuning_MHz=det_rel,
        n2_pressure_torr=n2_pressure_torr,
        n2_coeffs=n2_coeffs,
        allowed_only=True,
    )
    return {
        "name": f"Pump{prefix}",
        "target_label": target_label,
        "target_atom": atom_name,
        "line": line,
        "transition_label": transition,
        "selected_transition": selected,
        "detuning_relative": det_rel,
        "detuning": float(detuning),
        "absolute_frequency_MHz": line_center_frequency_MHz(atom, line) + float(detuning),
        "intensity": float(st.session_state[f"intensity_{prefix}"]),
        "k_axis": st.session_state[f"k_{prefix}"],
        "pol": st.session_state[f"pol_{prefix}"],
        "q_axis": q_axis_value,
        "rate_placeholder": placeholder,
        "active": active,
    }


def _pump_widget_key(prefix, field):
    return f"_pump_widget_{field}_{prefix}"


def _store_pump_widget_value(prefix, field):
    """Copy a visible pump widget value into its persistent condition state."""
    previous_intensity = float(st.session_state[f"intensity_{prefix}"])
    st.session_state[f"{field}_{prefix}"] = st.session_state[
        _pump_widget_key(prefix, field)
    ]
    if field == "intensity" or previous_intensity > 0.0:
        st.session_state["_pump_requires_app_rerun"] = True


def _prime_pump_widget(prefix, field):
    """Restore a lazy tab widget from persistent state before it is rendered."""
    widget_key = _pump_widget_key(prefix, field)
    st.session_state[widget_key] = st.session_state[f"{field}_{prefix}"]
    return widget_key


def _beam_config_ui(
    prefix, target_label, atom_name, n2_coeffs, active, default_Fg, q_axis_value
):
    st.markdown(f"#### Pump{prefix}")
    k_axis = st.selectbox(
        "Beam direction",
        ["z", "x", "y"],
        key=_prime_pump_widget(prefix, "k"),
        on_change=_store_pump_widget_value,
        args=(prefix, "k"),
    )
    pol_options = allowed_polarizations(k_axis)
    st.selectbox(
        "Polarization",
        pol_options,
        key=_prime_pump_widget(prefix, "pol"),
        on_change=_store_pump_widget_value,
        args=(prefix, "pol"),
    )
    line = st.selectbox(
        "Reference line",
        ["D1", "D2"],
        key=_prime_pump_widget(prefix, "line"),
        on_change=_store_pump_widget_value,
        args=(prefix, "line"),
    )
    transition_options = transition_choice_labels(
        ATOMS[atom_name], line, n2_pressure_torr, n2_coeffs,
        allowed_only=True,
    )
    transition = st.selectbox(
        "F→F′",
        transition_options,
        key=_prime_pump_widget(prefix, "transition"),
        on_change=_store_pump_widget_value,
        args=(prefix, "transition"),
    )
    relative_detuning_MHz = st.number_input(
        "Detuning (MHz)",
        step=10.0,
        format="%g",
        key=_prime_pump_widget(prefix, "det_rel"),
        on_change=_store_pump_widget_value,
        args=(prefix, "det_rel"),
        help="Detuning relative to the selected pressure-shifted hyperfine transition.",
    )
    line_center_detuning_MHz, _selected_transition = (
        absolute_detuning_from_transition_choice(
            atom=ATOMS[atom_name],
            line=line,
            transition_label=transition,
            relative_detuning_MHz=relative_detuning_MHz,
            n2_pressure_torr=n2_pressure_torr,
            n2_coeffs=n2_coeffs,
            allowed_only=True,
        )
    )
    st.caption(line_center_detuning_caption(line, line_center_detuning_MHz, pump=True))
    st.number_input(
        "I (µW/cm²)",
        min_value=0.0,
        step=1.0,
        format="%.1f",
        key=_prime_pump_widget(prefix, "intensity"),
        on_change=_store_pump_widget_value,
        args=(prefix, "intensity"),
    )
    rate_placeholder = st.empty()
    if active:
        saved_caption = st.session_state.get(f"_pump_rate_caption_{prefix}")
        if saved_caption:
            rate_placeholder.caption(accent_caption(saved_caption))
    return _beam_from_state(
        prefix, target_label, atom_name, n2_coeffs, active, q_axis_value,
        rate_placeholder,
    )


@st.fragment
def _pump_configuration_ui(
    atom_A_name,
    atom_B_name,
    active_B,
    n2_coeffs_A,
    n2_coeffs_B,
    q_axis_A,
    q_axis_B,
):
    """Render pump controls independently until a physical beam changes."""
    pump_B_atom_name = atom_B_name if atom_B_name != "None" else atom_A_name
    pump_B_coeffs = n2_coeffs_B if atom_B_name != "None" else n2_coeffs_A
    for prep_args in (
        ("A1", atom_A_name, n2_coeffs_A, 1, q_axis_A),
        ("A2", atom_A_name, n2_coeffs_A, 2, q_axis_A),
        ("A3", atom_A_name, n2_coeffs_A, 2, q_axis_A),
        ("B1", pump_B_atom_name, pump_B_coeffs, 1, q_axis_B),
        ("B2", pump_B_atom_name, pump_B_coeffs, 2, q_axis_B),
        ("B3", pump_B_atom_name, pump_B_coeffs, 2, q_axis_B),
    ):
        _prepare_beam_state(*prep_args)

    st.header("Pump configuration")
    pump_tab_A, pump_tab_B = st.tabs(
        ["Alkali A", "Alkali B"],
        key="pump_configuration_tab",
        on_change="rerun",
    )
    beam_A1 = _beam_from_state("A1", "A", atom_A_name, n2_coeffs_A, True, q_axis_A)
    beam_A2 = _beam_from_state("A2", "A", atom_A_name, n2_coeffs_A, True, q_axis_A)
    beam_A3 = _beam_from_state("A3", "A", atom_A_name, n2_coeffs_A, True, q_axis_A)
    beam_B1 = _beam_from_state(
        "B1", "B", pump_B_atom_name, pump_B_coeffs, active_B, q_axis_B
    )
    beam_B2 = _beam_from_state(
        "B2", "B", pump_B_atom_name, pump_B_coeffs, active_B, q_axis_B
    )
    beam_B3 = _beam_from_state(
        "B3", "B", pump_B_atom_name, pump_B_coeffs, active_B, q_axis_B
    )
    if pump_tab_A.open:
        with pump_tab_A:
            pump_A_col_1, pump_A_col_2, pump_A_col_3 = st.columns(3, gap="xsmall")
            with pump_A_col_1:
                beam_A1 = _beam_config_ui(
                    "A1", "A", atom_A_name, n2_coeffs_A, True, 1, q_axis_A
                )
            with pump_A_col_2:
                beam_A2 = _beam_config_ui(
                    "A2", "A", atom_A_name, n2_coeffs_A, True, 2, q_axis_A
                )
            with pump_A_col_3:
                beam_A3 = _beam_config_ui(
                    "A3", "A", atom_A_name, n2_coeffs_A, True, 2, q_axis_A
                )
    elif pump_tab_B.open:
        with pump_tab_B:
            pump_B_col_1, pump_B_col_2, pump_B_col_3 = st.columns(3, gap="xsmall")
            with pump_B_col_1:
                beam_B1 = _beam_config_ui(
                    "B1", "B", pump_B_atom_name, pump_B_coeffs, active_B, 1, q_axis_B
                )
            with pump_B_col_2:
                beam_B2 = _beam_config_ui(
                    "B2", "B", pump_B_atom_name, pump_B_coeffs, active_B, 2, q_axis_B
                )
            with pump_B_col_3:
                beam_B3 = _beam_config_ui(
                    "B3", "B", pump_B_atom_name, pump_B_coeffs, active_B, 2, q_axis_B
                )
    if st.session_state.pop("_pump_requires_app_rerun", False):
        st.rerun()
    # Inactive-pump edits can commit in this fragment without a full rerun.
    snapshot, _ = prepare_condition_download()
    update_settings_download_snapshot("save_condition_button", snapshot)
    return beam_A1, beam_A2, beam_A3, beam_B1, beam_B2, beam_B3


def _probe_source_options(label):
    options = ["Custom"]
    for number in (1, 2, 3):
        pump_name = f"Pump{label}{number}"
        options.extend((f"{pump_name} weak", pump_name))
    return options


def _probe_source_spec(label, source):
    """Return the linked pump name and readout mode for one source value."""
    if source == "Custom":
        return {"pump_name": None, "mode": "weak"}
    pump_name = source.removesuffix(" weak")
    allowed = {f"Pump{label}{number}" for number in (1, 2, 3)}
    if pump_name not in allowed:
        return {"pump_name": None, "mode": "weak"}
    return {
        "pump_name": pump_name,
        "mode": "weak" if source.endswith(" weak") else "physical",
    }


def _probe_widget_key(state_key):
    return f"_probe_widget_{state_key}"


def _store_probe_widget_value(state_key):
    """Copy a tab-local probe widget into persistent condition state."""
    st.session_state[state_key] = st.session_state[_probe_widget_key(state_key)]


def _prime_probe_widget(state_key):
    """Restore a tab-local probe widget from persistent condition state."""
    widget_key = _probe_widget_key(state_key)
    st.session_state[widget_key] = st.session_state[state_key]
    return widget_key


def _copy_selected_pump_to_probe(label):
    """Synchronize probe beam geometry/spectrum from its selected pump."""
    source_key = f"probe_source_{label}"
    source = st.session_state.get(source_key, "Custom")
    options = _probe_source_options(label)
    if source not in options:
        source = "Custom"
        st.session_state[source_key] = source
    source_spec = _probe_source_spec(label, source)
    if source_spec["pump_name"] is None:
        return
    prefix = source_spec["pump_name"].removeprefix("Pump")
    for probe_field, pump_field in (
        ("line", "line"),
        ("transition", "transition"),
        ("det_rel", "det_rel"),
        ("k", "k"),
    ):
        st.session_state[f"probe_{probe_field}_{label}"] = st.session_state[
            f"{pump_field}_{prefix}"
        ]
    azimuth, ellipticity = preset_ellipse_parameters(
        st.session_state[f"k_{prefix}"], st.session_state[f"pol_{prefix}"]
    )
    st.session_state[f"probe_azimuth_deg_{label}"] = float(azimuth)
    st.session_state[f"probe_ellipticity_deg_{label}"] = float(ellipticity)


def _store_probe_source(label):
    source_key = f"probe_source_{label}"
    _store_probe_widget_value(source_key)
    _copy_selected_pump_to_probe(label)


def _prepare_probe_state(label, atom_name, n2_coeffs):
    _copy_selected_pump_to_probe(label)
    atom = ATOMS[atom_name]
    line_key = f"probe_line_{label}"
    if st.session_state.get(line_key) not in ("D1", "D2"):
        st.session_state[line_key] = "D1"
    line = st.session_state[line_key]
    transition_options = transition_choice_labels(
        atom, line, n2_pressure_torr, n2_coeffs, allowed_only=True
    )
    transition_key = f"probe_transition_{label}"
    if st.session_state.get(transition_key) not in transition_options:
        upper_F = int(round(float(atom["I"]) + 0.5))
        st.session_state[transition_key] = default_transition_label(
            atom,
            line,
            n2_pressure_torr,
            n2_coeffs,
            upper_F,
            upper_F,
            allowed_only=True,
        )
    if st.session_state.get(f"probe_k_{label}") not in ("z", "x", "y"):
        st.session_state[f"probe_k_{label}"] = "x"


def _probe_from_state(label, atom_name, n2_coeffs):
    line = st.session_state[f"probe_line_{label}"]
    transition = st.session_state[f"probe_transition_{label}"]
    det_rel = float(st.session_state[f"probe_det_rel_{label}"])
    detuning, selected = absolute_detuning_from_transition_choice(
        atom=ATOMS[atom_name],
        line=line,
        transition_label=transition,
        relative_detuning_MHz=det_rel,
        n2_pressure_torr=n2_pressure_torr,
        n2_coeffs=n2_coeffs,
        allowed_only=True,
    )
    source = st.session_state[f"probe_source_{label}"]
    source_spec = _probe_source_spec(label, source)
    pump_name = source_spec["pump_name"]
    pump_prefix = pump_name.removeprefix("Pump") if pump_name is not None else None
    return {
        "source": source,
        "mode": source_spec["mode"],
        "pump_name": pump_name,
        "pump_intensity_uW_cm2": (
            float(st.session_state[f"intensity_{pump_prefix}"])
            if pump_prefix is not None
            else 0.0
        ),
        "line": line,
        "transition_label": transition,
        "selected_transition": selected,
        "detuning_MHz": float(detuning),
        "detuning_relative_MHz": det_rel,
        "k_axis": st.session_state[f"probe_k_{label}"],
        "azimuth_deg": float(st.session_state[f"probe_azimuth_deg_{label}"]),
        "ellipticity_deg": float(
            st.session_state[f"probe_ellipticity_deg_{label}"]
        ),
        "path_length_cm": float(st.session_state[f"probe_path_length_cm_{label}"]),
        # Both dynamic ranks are computed once. The result-panel selector
        # chooses either contribution or their coherent complex total.
        "include_scalar": False,
        "include_orientation": True,
        "include_alignment": True,
    }


def _render_probe_config(label, atom_name, n2_coeffs, disabled=False):
    source_key = f"probe_source_{label}"
    source_col, direction_col, path_col = st.columns([0.45, 0.20, 0.35], gap="xsmall")
    with source_col:
        source = st.selectbox(
            "Probe source",
            _probe_source_options(label),
            format_func=lambda value: "Custom Weak" if value == "Custom" else value,
            key=_prime_probe_widget(source_key),
            on_change=_store_probe_source,
            args=(label,),
            disabled=disabled,
            help=(
                "Custom Weak enables an independent weak probe. A 'weak' pump source "
                "copies that pump's optical settings but ignores intensity. A "
                "plain pump source detects with the physical pump using one "
                "cell-wide density matrix driven by the path-averaged Stokes "
                "change. The configured pump intensity is not rescaled."
            ),
        )
    source_spec = _probe_source_spec(label, source)
    linked = source_spec["pump_name"] is not None
    with direction_col:
        direction_key = f"probe_k_{label}"
        st.selectbox(
            "Direction", ["z", "x", "y"],
            key=_prime_probe_widget(direction_key),
            on_change=_store_probe_widget_value, args=(direction_key,),
            disabled=disabled or linked,
        )
    with path_col:
        path_length_key = f"probe_path_length_cm_{label}"
        st.number_input(
            "Path length (cm)",
            min_value=0.0,
            step=0.1,
            format="%.3g",
            key=_prime_probe_widget(path_length_key),
            on_change=_store_probe_widget_value, args=(path_length_key,),
            disabled=disabled,
        )
    spectral_line_col, transition_col = st.columns(2, gap="xsmall")
    with spectral_line_col:
        line_key = f"probe_line_{label}"
        line = st.selectbox(
            "Reference line", ["D1", "D2"], key=_prime_probe_widget(line_key),
            on_change=_store_probe_widget_value, args=(line_key,),
            disabled=disabled or linked,
        )
    transition_options = transition_choice_labels(
        ATOMS[atom_name], line, n2_pressure_torr, n2_coeffs,
        allowed_only=True,
    )
    with transition_col:
        transition_key = f"probe_transition_{label}"
        transition = st.selectbox(
            "F→F′",
            transition_options,
            key=_prime_probe_widget(transition_key),
            on_change=_store_probe_widget_value,
            args=(transition_key,),
            disabled=disabled or linked,
        )
    detuning_key = f"probe_det_rel_{label}"
    detuning_col, center_caption_col = st.columns(
        2, gap="xsmall", vertical_alignment="bottom"
    )
    with detuning_col:
        det_rel = st.number_input(
            "Detuning (MHz)",
            step=10.0,
            format="%g",
            key=_prime_probe_widget(detuning_key),
            on_change=_store_probe_widget_value,
            args=(detuning_key,),
            disabled=disabled or linked,
            help="Detuning relative to the selected pressure-shifted transition.",
        )
    detuning, _ = absolute_detuning_from_transition_choice(
        atom=ATOMS[atom_name],
        line=line,
        transition_label=transition,
        relative_detuning_MHz=det_rel,
        n2_pressure_torr=n2_pressure_torr,
        n2_coeffs=n2_coeffs,
        allowed_only=True,
    )
    with center_caption_col:
        st.caption(line_center_detuning_caption(line, detuning))
    polarization_col, ellipticity_col = st.columns(2, gap="xsmall")
    with polarization_col:
        azimuth_key = f"probe_azimuth_deg_{label}"
        st.number_input(
            "Azimuth (°)",
            min_value=-90.0,
            max_value=90.0,
            step=5.0,
            key=_prime_probe_widget(azimuth_key),
            on_change=_store_probe_widget_value, args=(azimuth_key,),
            disabled=disabled or linked,
        )
    with ellipticity_col:
        ellipticity_key = f"probe_ellipticity_deg_{label}"
        st.number_input(
            "Ellipticity angle (°)",
            min_value=-45.0,
            max_value=45.0,
            step=5.0,
            key=_prime_probe_widget(ellipticity_key),
            on_change=_store_probe_widget_value, args=(ellipticity_key,),
            disabled=disabled or linked,
        )
    if linked:
        if source_spec["mode"] == "weak":
            message = (
                f"Using {source_spec['pump_name']} optical settings as a weak "
                "probe; pump intensity is ignored and path length remains independent."
            )
        else:
            prefix = source_spec["pump_name"].removeprefix("Pump")
            intensity = float(st.session_state[f"intensity_{prefix}"])
            message = (
                f"Using physical {source_spec['pump_name']} with intensity "
                f"{intensity:g} µW/cm² and spatially uniform CBOR+LDOR "
                "feedback."
            )
        st.caption(accent_caption(message))
    else:
        st.caption(
            accent_caption(
                f"Probe-{label} is a weak, non-perturbing detector for Alkali {label}."
            )
        )


def _probe_configuration_ui(
    atom_A_name, atom_B_name, active_B, n2_coeffs_A, n2_coeffs_B
):
    probe_B_atom = atom_B_name if active_B else atom_A_name
    probe_B_coeffs = n2_coeffs_B if active_B else n2_coeffs_A
    _prepare_probe_state("A", atom_A_name, n2_coeffs_A)
    _prepare_probe_state("B", probe_B_atom, probe_B_coeffs)
    st.header("Probe configuration")
    tab_A, tab_B = st.tabs(
        ["Probe-A", "Probe-B"], key="probe_configuration_tab", on_change="rerun"
    )
    if tab_A.open:
        with tab_A:
            _render_probe_config("A", atom_A_name, n2_coeffs_A)
    elif tab_B.open:
        with tab_B:
            _render_probe_config(
                "B", probe_B_atom, probe_B_coeffs, disabled=not active_B
            )
    return (
        _probe_from_state("A", atom_A_name, n2_coeffs_A),
        _probe_from_state("B", probe_B_atom, probe_B_coeffs),
    )


with st.sidebar:
    condition_controls_placeholder = st.empty()

    st.header("Atom / cell")
    atom_col_A, atom_col_B = st.columns(2, gap="xsmall")
    with atom_col_A:
        atom_A_name = st.selectbox(
            "Alkali A",
            list(ATOMS),
            key="atom_A_name",
            on_change=_translate_transitions_for_alkali_change,
            args=("A",),
        )
    with atom_col_B:
        atom_B_name = st.selectbox(
            inactive_aware_label(
                "Alkali B",
                st.session_state.get("atom_B_name", "None") == "None",
            ),
            ["None", *list(ATOMS)],
            key="atom_B_name",
            on_change=_translate_transitions_for_alkali_change,
            args=("B",),
        )
    active_B = atom_B_name != "None" and atom_B_name != atom_A_name
    if atom_B_name == atom_A_name:
        st.caption(
            accent_caption(
                "Alkali B matches Alkali A, so its physical effects are ignored.",
                color="orange",
            )
        )

    _initialize_atom_coefficients("A", atom_A_name)
    _initialize_atom_coefficients("B", atom_B_name)
    n2_coeffs_A = _n2_coefficients("A")
    n2_coeffs_B = _n2_coefficients("B")

    density_model_col, density_ratio_col = st.columns(2, gap="xsmall")
    with density_model_col:
        density_mode = st.selectbox(
            "Mixture density model",
            ["Independent saturated-vapor curves", "Relative concentration"],
            format_func=lambda mode: (
                "Independent"
                if mode == "Independent saturated-vapor curves"
                else "Mixed"
            ),
            key="density_mode",
        )
    with density_ratio_col:
        density_ratio = st.number_input(
            "Molar ratio B/A",
            min_value=0.0,
            step=0.1,
            format="%.3g",
            key="density_ratio_B_to_A",
            disabled=(not active_B or density_mode != "Relative concentration"),
            help=(
                "Condensed-phase mole ratio B/A. Under Raoult's law, each "
                "pure saturated-vapor density is multiplied by that alkali's "
                "liquid mole fraction."
            ),
        )

    cell_col_1, cell_col_2 = st.columns(2, gap="xsmall")
    with cell_col_1:
        n2_pressure_torr = st.number_input(
            "N₂ pressure (Torr)", min_value=0.0, step=10.0, format="%.1f", key="n2_pressure_torr"
        )
    with cell_col_2:
        temperature_C = st.number_input(
            "Temperature (°C)", step=1.0, format="%.1f", key="temperature_C_for_table"
        )

    density_A, density_B = resolve_alkali_densities(
        atom_A_name, atom_B_name, temperature_C, density_mode, density_ratio
    )
    er_col_A, er_col_B = st.columns(2, gap="xsmall")
    with er_col_A:
        R_ER_A = st.number_input(
            r"$R_{\mathrm{ER},A}$ (s⁻¹)", min_value=0.0, step=1.0, format="%.1f", key="gamma_ER_A",
            help="Electron spin randomization rate: relaxes the electron spin toward an unpolarized state while preserving nuclear polarization."
        )
    with er_col_B:
        R_ER_B = st.number_input(
            r"$R_{\mathrm{ER},B}$ (s⁻¹)", min_value=0.0, step=1.0, format="%.1f", key="gamma_ER_B",
            help="Electron spin randomization rate: relaxes the electron spin toward an unpolarized state while preserving nuclear polarization."
        )
    uniform_col_A, uniform_col_B = st.columns(2, gap="xsmall")
    with uniform_col_A:
        R_u_A = st.number_input(
            r"$R_{u,A}$ (s⁻¹)", min_value=0.0, step=1.0, format="%.1f", key="gamma_u_A",
            help="Relaxes all ground-state populations toward equal probabilities and damps every coherence at this rate.",
        )
    with uniform_col_B:
        R_u_B = st.number_input(
            r"$R_{u,B}$ (s⁻¹)", min_value=0.0, step=1.0, format="%.1f", key="gamma_u_B",
            help="Uniform ground-state relaxation for Alkali B, including nuclear polarization.",
        )
    static_field_theta_deg, static_field_phi_deg, static_field_nT = render_field_controls()

    q_axis_A = st.session_state["q_axis_A"]
    q_axis_B = st.session_state["q_axis_B"]

    beam_A1, beam_A2, beam_A3, beam_B1, beam_B2, beam_B3 = _pump_configuration_ui(
        atom_A_name,
        atom_B_name,
        active_B,
        n2_coeffs_A,
        n2_coeffs_B,
        q_axis_A,
        q_axis_B,
    )

    probe_A, probe_B = _probe_configuration_ui(
        atom_A_name, atom_B_name, active_B, n2_coeffs_A, n2_coeffs_B
    )

    with condition_controls_placeholder.container():
        load_col, save_col, name_col = st.columns([0.20, 0.20, 0.60], gap="xsmall", vertical_alignment="bottom")
        with load_col:
            open_file_button(
                type=["json"],
                key="condition_file_uploader",
                help=f"Load ACC condition files in v{CONDITION_SCHEMA_VERSION} or v6.16 format.",
                on_change=load_condition_callback,
            )
        with save_col:
            save_placeholder = st.empty()
        with name_col:
            st.text_input(
                "Setting name",
                key="condition_name",
                on_change=sync_condition_save_name,
            )
        condition_save_name = sync_condition_save_name()
        save_button_with_immediate_download(
            save_placeholder,
            prepare=prepare_condition_download,
            mime="application/json",
            key="save_condition_button",
        )
        if st.session_state.get("_condition_load_error"):
            st.error("Could not load condition file: " + st.session_state.pop("_condition_load_error"))


def _rf_frequency_samples(label):
    normalize_rf_frequency_bounds(label)
    lower = float(st.session_state[f"rf_frequency_lower_hz_{label}"])
    upper = float(st.session_state[f"rf_frequency_upper_hz_{label}"])
    if np.isclose(lower, upper):
        return np.array([lower], dtype=float)
    return np.linspace(lower, upper, 1201)


rf_frequencies_A = _rf_frequency_samples("A")
rf_frequencies_B = _rf_frequency_samples("B")

all_beams = [beam_A1, beam_A2, beam_A3]
if active_B:
    all_beams.extend([beam_B1, beam_B2, beam_B3])


def _physical_beam_config(beam):
    """Strip UI-only objects from an active beam before solver caching."""
    return {
        key: beam[key]
        for key in (
            "name",
            "target_label",
            "absolute_frequency_MHz",
            "intensity",
            "k_axis",
            "pol",
            "selected_transition",
            "transition_label",
        )
    }


species_A_config = {
    "label": "A",
    "atom_name": atom_A_name,
    "density_cm3": density_A,
    "R_ER": R_ER_A,
    "R_u": R_u_A,
    "n2_coeffs": n2_coeffs_A,
    "q_axis": q_axis_A,
}
species_B_config = None
if active_B:
    species_B_config = {
        "label": "B",
        "atom_name": atom_B_name,
        "density_cm3": density_B,
        "R_ER": R_ER_B,
        "R_u": R_u_B,
        "n2_coeffs": n2_coeffs_B,
        "q_axis": q_axis_B,
    }
common = {
    "temperature_C": temperature_C,
    "n2_pressure_torr": n2_pressure_torr,
    "static_field_theta_deg": static_field_theta_deg,
    "static_field_phi_deg": static_field_phi_deg,
    "static_field_nT": static_field_nT,
}
physical_beams = [
    _physical_beam_config(beam)
    for beam in all_beams
    if float(beam["intensity"]) > 0.0
]
# Execution preferences are session-local, as on the Time evolution page.
st.session_state.setdefault("acc_auto_update", True)
physical_signature = sha256(pickle.dumps(
    (species_A_config, species_B_config, physical_beams, common)
)).hexdigest()
with st.bottom:
    with st.container(horizontal=True, wrap=False, vertical_alignment="center"):
        auto_update = st.checkbox("Auto update", key="acc_auto_update", width="content")
        apply_changes = st.button("Apply", key="acc_apply_conditions", disabled=auto_update, width="content")
if auto_update or apply_changes:
    st.session_state["acc_applied_physics"] = physical_signature
physics_ready = st.session_state.get("acc_applied_physics") == physical_signature
if not physics_ready:
    st.info("Pending condition changes. Press Apply to update the opened sections.")

# Sidebar pump rates use optical models without solving an equilibrium. Defer
# even these models while manual physical-condition edits await Apply.
models = (models_cached(species_A_config, species_B_config, physical_beams, common)
          if physics_ready else None)
system = None
_page_rendering = True


def _physics_view_ready():
    if not physics_ready:
        st.info("Press Apply to calculate this section for the current conditions.")
    return physics_ready


def _equilibrium_result():
    global system
    if system is None:
        system = equilibrium_cached(models, common)
    solve = system["solve"]
    if not solve.get("converged", True):
        st.warning(
            "The nonlinear spin-exchange fixed-point iteration did not fully converge "
            f"(residual={solve.get('residual', float('nan')):.3g})."
        )
    return system


def _rf_configuration(label, *, atomic=False):
    response = {
        "rf_axis": st.session_state[f"rf_axis_{label}"],
        "rf_frequencies_hz": _rf_frequency_samples(label),
    }
    if atomic:
        response["rf_observable"] = st.session_state[f"rf_observable_{label}"]
    return response


def _begin_result_fragment():
    # Full-page navigation cleanup does not run during a fragment interaction.
    if not _page_rendering:
        preserve_persistent_page_settings()
        snapshot, _name = prepare_condition_download()
        update_settings_download_snapshot("save_condition_button", snapshot)


def _populate_rate_captions():
    for beam in (beam_A1, beam_A2, beam_A3, beam_B1, beam_B2, beam_B3):
        if not beam["active"]:
            continue
        if models is None:
            caption = r"$R_{\mathrm{OP}}$: pending Apply"
            st.session_state[f"_pump_rate_caption_{beam['name'][4:]}"] = caption
            if beam["rate_placeholder"] is not None:
                beam["rate_placeholder"].caption(accent_caption(caption))
            continue
        result = models[beam["target_label"]]
        diagnostic = next(
            ((candidate, info) for candidate, info in result["diagnostics"] if candidate["name"] == beam["name"]),
            None,
        )
        if diagnostic is None:
            caption = pump_rate_caption(0)
            st.session_state[f"_pump_rate_caption_{beam['name'][4:]}"] = caption
            if beam["rate_placeholder"] is not None:
                beam["rate_placeholder"].caption(accent_caption(caption))
            continue
        _, info = diagnostic
        selected_rows = info["reference_ground_indices"]
        selected_rate = float(info["R_ge"][selected_rows, :].sum())
        caption = pump_rate_caption(selected_rate)
        st.session_state[f"_pump_rate_caption_{beam['name'][4:]}"] = caption
        if beam["rate_placeholder"] is not None:
            beam["rate_placeholder"].caption(accent_caption(caption))


_populate_rate_captions()


def _zeeman_display_dataframe(result):
    renamed = result["df_pop"].rename(columns={
        "hyperfine_population": "P_F",
        "population": "Pₘ",
        "population_difference": "Dₘ",
        "nu_VS": "ν^{VS} (Hz)",
        "nu_TS": "ν^{TS} (Hz)",
        "nu_LS": "ν^{LS} (Hz)",
        "nu_B": "ν^{B} (Hz)",
        "nu_m": "ν_m (Hz)",
        "Lambda": "Λ (s⁻¹)",
        "G_OP": "G^{OP} (s^-1)",
        "Gamma_OP": "Γ^{OP} (s^-1)",
        "G_ER": "G^{ER} (s^-1)",
        "Gamma_ER": "Γ^{ER} (s^-1)",
        "G_u": "G^{u} (s^-1)",
        "Gamma_u": "Γ^{u} (s^-1)",
        "G_SE_self": "G^{SE,self} (s^-1)",
        "Gamma_SE_self": "Γ^{SE,self} (s^-1)",
        "G_SE_cross": "G^{SE,cross} (s^-1)",
        "Gamma_SE_cross": "Γ^{SE,cross} (s^-1)",
        "G_SE": "G^{SE} (s^-1)",
        "Gamma_SE": "Γ^{SE} (s^-1)",
        "G_total": "G (s^-1)",
        "Gamma_total": "Γ (s^-1)",
        "Gamma_total_over_2pi": "Γ/2π (Hz)",
    })
    columns = [
        "F", "m", "P_F", "Pₘ", "Dₘ", "ν^{VS} (Hz)", "ν^{TS} (Hz)",
        "ν^{LS} (Hz)", "ν^{B} (Hz)", "ν_m (Hz)", "Λ (s⁻¹)",
        "G^{OP} (s^-1)", "Γ^{OP} (s^-1)",
        "G^{ER} (s^-1)", "Γ^{ER} (s^-1)",
        "G^{u} (s^-1)", "Γ^{u} (s^-1)",
        "G^{SE,self} (s^-1)", "Γ^{SE,self} (s^-1)",
        "G^{SE,cross} (s^-1)", "Γ^{SE,cross} (s^-1)",
        "G^{SE} (s^-1)", "Γ^{SE} (s^-1)", "G (s^-1)",
        "Γ (s^-1)", "Γ/2π (Hz)",
    ]
    return renamed[columns].sort_values(["F", "m"], ascending=[False, False], kind="stable").reset_index(drop=True)


def _compact_title(text):
    st.markdown(
        f"<div style='text-align:center;font-size:1.25rem;font-weight:600;margin:.25rem 0 .45rem'>{text}</div>",
        unsafe_allow_html=True,
    )




def _compact_scientific_notation(formatted):
    """Convert e notation to compact LaTeX scientific notation."""
    if "e" not in formatted.lower():
        return formatted
    mantissa, exponent = formatted.lower().split("e", maxsplit=1)
    return rf"{mantissa}\!\times\!10^{{{int(exponent)}}}"


def _format_two_significant(value):
    """Format a finite value with two significant figures and useful zeros."""
    value = float(value)
    if not np.isfinite(value):
        return f"{value:g}"
    if np.isclose(value, 0.0, atol=5e-13):
        return "0"
    exponent = int(np.floor(np.log10(abs(value))))
    if -3 <= exponent < 2:
        decimal_places = max(0, 1 - exponent)
        return f"{value:.{decimal_places}f}"
    return _compact_scientific_notation(f"{value:.1e}")


def _render_population_and_rate_summary(result):
    """Show species moments and the full A/B density and collision summary."""
    states = result["ground_states"]
    population = result["population"]
    result_B = system["B"]
    R_SE_B = result_B["R_SE_self"] if result_B is not None else 0.0
    R_B_from_A = result_B["R_SE_cross"] if result_B is not None else 0.0
    mean_m = _format_two_significant(expectation_m(states, population))
    mean_m2 = _format_two_significant(expectation_m2(states, population))
    formatted_density_A = _format_two_significant(density_A)
    formatted_density_B = _format_two_significant(density_B)
    formatted_R_ER_A = _compact_scientific_notation(f"{R_ER_A:.3g}")
    formatted_R_ER_B = _compact_scientific_notation(f"{R_ER_B:.3g}")
    formatted_R_SE_A = _compact_scientific_notation(
        f"{system['A']['R_SE_self']:.3g}"
    )
    formatted_R_SE_B = _compact_scientific_notation(f"{R_SE_B:.3g}")
    formatted_R_A_from_B = _compact_scientific_notation(
        f"{system['A']['R_SE_cross']:.3g}"
    )
    formatted_R_B_from_A = _compact_scientific_notation(f"{R_B_from_A:.3g}")
    density_A_label = rf"$n_A={formatted_density_A}\ \mathrm{{cm^{{-3}}}}$"
    density_B_label = rf"$n_B={formatted_density_B}\ \mathrm{{cm^{{-3}}}}$"
    if result_B is not None and density_mode == "Relative concentration":
        saturated_A = alkali_vapor_density_cm3(atom_A_name, temperature_C)
        saturated_B = alkali_vapor_density_cm3(atom_B_name, temperature_C)
        fraction_A = density_A / saturated_A if saturated_A > 0.0 else 0.0
        fraction_B = density_B / saturated_B if saturated_B > 0.0 else 0.0
        density_A_label = (
            rf"$n_A={formatted_density_A}\ \mathrm{{cm^{{-3}}}}"
            rf"={_format_two_significant(fraction_A)}\,n_A^{{\mathrm{{sat}}}}$"
        )
        density_B_label = (
            rf"$n_B={formatted_density_B}\ \mathrm{{cm^{{-3}}}}"
            rf"={_format_two_significant(fraction_B)}\,n_B^{{\mathrm{{sat}}}}$"
        )
    summary_caption = (
        rf"$\langle m\rangle={mean_m}$, "
        rf"$\langle m^2\rangle={mean_m2}$, "
        f"{density_A_label}, {density_B_label}, "
        rf"$R_{{\mathrm{{ER}},A}}={formatted_R_ER_A}\ \mathrm{{s^{{-1}}}}$, "
        rf"$R_{{\mathrm{{ER}},B}}={formatted_R_ER_B}\ \mathrm{{s^{{-1}}}}$, "
        rf"$R_{{u,A}}={R_u_A:g}\ \mathrm{{s^{{-1}}}}$, "
        rf"$R_{{u,B}}={R_u_B:g}\ \mathrm{{s^{{-1}}}}$, "
        rf"$R_{{\mathrm{{SE}},A}}={formatted_R_SE_A}\ \mathrm{{s^{{-1}}}}$, "
        rf"$R_{{\mathrm{{SE}},B}}={formatted_R_SE_B}\ \mathrm{{s^{{-1}}}}$, "
        rf"$R_{{A\leftarrow B}}={formatted_R_A_from_B}\ \mathrm{{s^{{-1}}}}$, "
        rf"$R_{{B\leftarrow A}}={formatted_R_B_from_A}\ \mathrm{{s^{{-1}}}}$"
    )
    st.caption(accent_caption(summary_caption))


def _result_widget_key(state_key):
    return f"_result_widget_{state_key}"


def _store_result_widget_value(state_key):
    """Copy a lazy result-tab widget into persistent condition state."""
    st.session_state[state_key] = st.session_state[_result_widget_key(state_key)]


def _prime_result_widget(state_key):
    """Restore a result-tab widget from persistent state before rendering."""
    widget_key = _result_widget_key(state_key)
    st.session_state[widget_key] = st.session_state[state_key]
    return widget_key


def _result_selectbox_row(caption, options, state_key, *, format_func=None,
                          proportions=(0.54, 0.46)):
    label_col, selector_col = st.columns(proportions, gap="xsmall", vertical_alignment="center")
    with label_col:
        st.markdown(caption)
    with selector_col:
        kwargs = {"format_func": format_func} if format_func is not None else {}
        st.selectbox(
            caption, options, key=_prime_result_widget(state_key),
            label_visibility="collapsed", width="stretch",
            on_change=_store_result_widget_value, args=(state_key,), **kwargs,
        )


def _store_rf_manifold_checkboxes(label, changed_manifold):
    selected = [manifold for manifold in ("Fa", "Fb")
                if st.session_state[f"_result_widget_rf_manifold_{label}_{manifold}"]]
    if not selected:
        # The RF plot needs at least one manifold; restore the last unchecked box.
        st.session_state[f"_result_widget_rf_manifold_{label}_{changed_manifold}"] = True
        selected = [changed_manifold]
    st.session_state[f"rf_manifold_{label}"] = "Both" if len(selected) == 2 else selected[0]


def _store_zeeman_column_visibility(label, column_key, widget_key):
    """Update a species' ordered visible-column list from one checkbox."""
    state_key = f"zeeman_visible_columns_{label}"
    selected = set(st.session_state[state_key])
    if st.session_state[widget_key]:
        selected.add(column_key)
    else:
        selected.discard(column_key)
    st.session_state[state_key] = [
        key for key in ZEEMAN_OPTIONAL_COLUMN_KEYS if key in selected
    ]


def _rf_resonances_in_sweep(result, label):
    lower = float(st.session_state[f"rf_frequency_lower_hz_{label}"])
    upper = float(st.session_state[f"rf_frequency_upper_hz_{label}"])
    frame = result["df_pop"]
    mask = np.isfinite(frame["nu_m"].to_numpy(dtype=float))
    selected = frame.loc[mask, ["F", "m", "nu_m", "population_difference", "Gamma_total"]].copy()
    selected["manifold"] = np.where(np.isclose(selected["F"], result["rf_upper_F"]), "Fa", "Fb")
    selected["resonance_Hz"] = np.abs(selected["nu_m"].to_numpy(dtype=float))
    selected = selected.loc[
        (selected["resonance_Hz"] >= lower) & (selected["resonance_Hz"] <= upper)
    ]
    if selected.empty:
        return selected
    selected["Transition"] = selected.apply(
        lambda row: f"{row['manifold']} (F={row['F']:g}): m={row['m']:g}→{row['m'] - 1:g}", axis=1
    )
    selected["linewidth_Hz"] = selected["Gamma_total"] / (2.0 * np.pi)
    return selected


def _render_shared_rf_controls(label):
    axis_col, lower_col, upper_col = st.columns(3, gap="xsmall")
    with axis_col:
        key = f"rf_axis_{label}"
        st.selectbox(
            "RF axis", ["x", "y", "z"], key=_prime_result_widget(key),
            on_change=_store_result_widget_value, args=(key,),
        )
    with lower_col:
        key = f"rf_frequency_lower_hz_{label}"
        st.number_input(
            "Lower RF (Hz)", min_value=0.0, step=1.0, format="%g",
            key=_prime_result_widget(key), on_change=_store_result_widget_value,
            args=(key,),
        )
    with upper_col:
        key = f"rf_frequency_upper_hz_{label}"
        st.number_input(
            "Upper RF (Hz)", min_value=0.0, step=1.0, format="%g",
            key=_prime_result_widget(key), on_change=_store_result_widget_value,
            args=(key,),
        )
    st.caption(
        accent_caption(
            f"These RF-{label} settings are shared by the atomic-moment and Probe-{label} plots."
        )
    )


def _render_rf(result, label):
    rf_axis = result["rf_axis"]
    observable = result["rf_observable"]
    symbol = rf_observable_display_label(observable, rf_axis)
    choice = st.session_state[f"rf_manifold_{label}"]
    selected_manifolds = ("Fa", "Fb") if choice == "Both" else (choice,)
    flip_x = bool(st.session_state[f"rf_add_pi_in_phase_{label}"])
    flip_y = bool(st.session_state[f"rf_add_pi_quadrature_{label}"])
    reference = result["rf_relaxation_reference"]
    gamma = (reference.get("Gamma_m") if st.session_state[f"rf_relaxation_normalized_{label}"]
             and reference.get("available", False) else None)
    density = result["density_cm3"] if st.session_state[f"rf_density_factor_{label}"] else None
    plotted = {
        manifold: prepare_weak_rf_plot_values(
            response["amplitude"], response["in_phase"], response["quadrature"],
            flip_in_phase=flip_x, flip_quadrature=flip_y,
            relaxation_gamma_s_inv=gamma, density_cm3=density,
        ) for manifold, response in result["rf_response"].items()
    }
    export = manifold_rf_export_dataframe(
        result, plotted, selected_manifolds,
        in_phase_plot_factor=-1.0 if flip_x else 1.0,
        quadrature_plot_factor=-1.0 if flip_y else 1.0,
        relaxation_normalized=gamma is not None, normalization_gamma_s_inv=gamma,
        density_factored=density is not None, density_cm3=density,
    )
    title_col, download_col, help_col = st.columns([0.74, 0.18, 0.08], gap="small")
    with title_col:
        _compact_title(f"Alkali {label} ⟨{symbol}⟩ weak-RF susceptibility")
    with download_col:
        with st.container(horizontal_alignment="right"):
            st.download_button(
                ":material/download:", dataframe_to_csv_bytes(export),
                file_name=f"{condition_save_name}_alkali-{label}_weak-rf.csv",
                mime="text/csv; charset=utf-8", on_click="ignore", key=f"download_rf_{label}",
                help="Download weak-RF susceptibility CSV", width=40,
            )
    with help_col:
        with st.popover("❓"):
            st.markdown(r"""
The same RF magnetic field drives both ground manifolds:
$H_{\mathrm{rf}}/\hbar=\Omega_a[F_{a,i}+(g_b/g_a)F_{b,i}]\cos\omega t$,
where $\Omega_a=g_a\mu_B B_{\mathrm{rf}}/\hbar$.
Fa and Fb are detected separately from the same coupled atomic response.
Changing the displayed manifold does not change the drive or populations.

X is in phase with the cosine drive, Y multiplies sine, and amplitude is
$\sqrt{X^2+Y^2}$. The signed transition frequencies and both rotating terms
are retained. Populations are normalized per total atom, not per manifold.
Spin moments are in units of $\hbar$ and quadrupoles in $\hbar^2$.
The quadrupole is $Q_{yz}$ for RF-x, $Q_{zx}$ for RF-y, and $Q_{xy}$ for RF-z.

Relaxation normalized multiplies both manifolds by one common $\Gamma_m$,
chosen at the largest $|P_m-P_{m-1}|$ across both manifolds. Density factor
multiplies by the species density. Add π changes only the displayed sign.
The CSV includes both manifolds, their raw and plotted values, and the common
normalization and phase factors. Vertical markers are bare adjacent-transition
frequencies; coupling can move the response peaks away from those markers.
""")
    control_col, plot_col = st.columns([0.23, 0.77], gap="small")
    with control_col:
        st.caption(accent_caption(f"RF-{label} drives Fa and Fb; the other RF drive is zero."))
        manifold_label_col, manifold_checks_col = st.columns(
            [0.44, 0.56], gap="xsmall", vertical_alignment="center"
        )
        with manifold_label_col:
            st.markdown("Hyperfine manifold:")
        with manifold_checks_col:
            for manifold, checkbox_col in zip(("Fa", "Fb"), st.columns(2, gap="xxsmall")):
                with checkbox_col:
                    checkbox_key = f"_result_widget_rf_manifold_{label}_{manifold}"
                    st.session_state[checkbox_key] = choice in ("Both", manifold)
                    st.checkbox(
                        f"F={result['rf_manifolds'][manifold]:g}",
                        key=checkbox_key,
                        on_change=_store_rf_manifold_checkboxes,
                        args=(label, manifold),
                    )
        key = f"rf_observable_{label}"
        _result_selectbox_row(
            "Observable:", ["Fx", "Fy", "Fz", "Q_ij"], key,
            format_func=lambda value: rf_observable_display_label(value, rf_axis),
            proportions=(0.38, 0.62),
        )
        key = f"rf_show_amplitude_{label}"
        st.checkbox("Amplitude", key=_prime_result_widget(key),
                    on_change=_store_result_widget_value, args=(key,))
        for caption, show_field, pi_field in (
            ("In phase", "show_in_phase", "add_pi_in_phase"),
            ("Quadrature", "show_quadrature", "add_pi_quadrature"),
        ):
            curve_col, phase_col = st.columns([0.62, 0.38], gap="xxsmall")
            key = f"rf_{show_field}_{label}"
            pi_key = f"rf_{pi_field}_{label}"
            with curve_col:
                st.checkbox(caption, key=_prime_result_widget(key),
                            on_change=_store_result_widget_value, args=(key,))
            with phase_col:
                st.checkbox("Add π", key=_prime_result_widget(pi_key),
                            on_change=_store_result_widget_value, args=(pi_key,))
        for caption, field in (("Relaxation normalized", "relaxation_normalized"),
                               ("Density factor", "density_factor")):
            key = f"rf_{field}_{label}"
            st.checkbox(caption, key=_prime_result_widget(key),
                        on_change=_store_result_widget_value, args=(key,))
        if gamma is not None:
            st.caption(f"Common Γ = {gamma:.4g} s⁻¹, F={reference['F']:g}, m={reference['m']:g}.")
    with plot_col:
        if not result["static_field_aligned"] and abs(static_field_nT) > 0.0:
            st.warning("The static field has a transverse component relative to the quantization axis; this secular response is unavailable.")
        elif not result["rf_available"]:
            st.warning("RF response is unavailable because an active species has a non-diagonal light shift or unsupported static-field direction.")
        else:
            curves = []
            if st.session_state[f"rf_show_amplitude_{label}"]:
                curves.append((0, "Amplitude", "-"))
            if st.session_state[f"rf_show_in_phase_{label}"]:
                curves.append((1, rf_component_legend_label("X", flip_x), "--"))
            if st.session_state[f"rf_show_quadrature_{label}"]:
                curves.append((2, rf_component_legend_label("Y", flip_y), ":"))
            if not curves:
                st.info("Select at least one RF curve.")
                return
            plot_curves = []
            for manifold in selected_manifolds:
                for index, caption, linestyle in curves:
                    plot_curves.append(dict(
                        name=f"{manifold} (F={result['rf_manifolds'][manifold]:g}) {caption}",
                        values=plotted[manifold][index],
                        color={"Fa": "#1f77b4", "Fb": "#ff7f0e"}[manifold],
                        linestyle=linestyle,
                    ))
            prefactor = ("n " if density is not None else "")
            prefactor += ("Γref " if gamma is not None else "")
            render_hover_response_plot(
                result["rf_frequencies_hz"], plot_curves,
                _rf_resonances_in_sweep(result, label), label=label,
                y_title=f"{prefactor}d⟨{symbol}⟩/dΩa ({export['plotted_units'].iloc[0]})",
            )


def _render_probe_response(result, label):
    signal_labels = {
        "rotation": "Optical rotation ψ",
        "ellipticity": "Ellipticity χ",
        "s1": "Normalized Stokes s₁",
        "s2": "Normalized Stokes s₂",
        "s3": "Normalized Stokes s₃",
        "transmission": "Fractional transmission",
    }
    signal = st.session_state[f"probe_signal_{label}"]
    plot_scale = 1000.0 if signal in ("rotation", "ellipticity") else 1.0
    physical_pump = (
        result["probe_info"].get("mode") == "uniform-state physical pump"
    )
    pump_name = result["probe_info"].get("pump_name")
    manifold_choice = st.session_state[f"probe_manifold_{label}"]
    response = (result["probe_response"] if manifold_choice == "Total"
                else result["probe_manifold_response"][manifold_choice])
    manifold_label = "Fa + Fb" if manifold_choice == "Total" else manifold_choice
    response_choice = st.session_state[f"probe_response_component_{label}"]
    response_key = {
        "Orientation induced": "orientation",
        "Alignment induced": "alignment",
        "Total": "total",
    }[response_choice]
    selected_response = response[response_key][signal]
    rf_rabi_rad_s_per_nT = 2.0 * np.pi * upper_larmor_frequency_from_field_nT(
        result["atom_name"], 1.0
    )
    add_pi_x = bool(st.session_state[f"probe_add_pi_in_phase_{label}"])
    add_pi_y = bool(st.session_state[f"probe_add_pi_quadrature_{label}"])
    plotted_total = prepare_weak_rf_plot_values(
        selected_response["amplitude"],
        selected_response["in_phase"],
        selected_response["quadrature"],
        flip_in_phase=add_pi_x, flip_quadrature=add_pi_y,
    )
    plotted_total = tuple(
        values * rf_rabi_rad_s_per_nT for values in plotted_total
    )
    export = weak_probe_export_dataframe(
        result["rf_frequencies_hz"], result["probe_response"], signal,
        rf_rabi_rad_s_per_nT=rf_rabi_rad_s_per_nT,
        manifold_response=result["probe_manifold_response"],
        manifold_F=result["rf_manifolds"], displayed_manifold=manifold_choice,
        in_phase_plot_factor=-1.0 if add_pi_x else 1.0,
        quadrature_plot_factor=-1.0 if add_pi_y else 1.0,
        drive_info=result["rf_drive_info"],
        uniform_relaxation_rate_s=result["R_u"],
    )
    export["selected_component"] = response_key
    for field, values in zip(("amplitude", "in_phase", "quadrature"), plotted_total):
        export[f"selected_{field}_plotted_per_nT"] = values * plot_scale
    export["readout_mode"] = (
        "uniform-state physical pump" if physical_pump else "weak probe"
    )
    export["physical_pump"] = pump_name or ""
    title_col, download_col, help_col = st.columns([0.74, 0.18, 0.08], gap="small")
    with title_col:
        readout_title = (
            f"{pump_name} uniform-state optical readout"
            if physical_pump
            else f"Probe-{label} weak optical readout"
        )
        _compact_title(f"{readout_title} — {signal_labels[signal]} ({manifold_label})")
    with download_col:
        with st.container(horizontal_alignment="right"):
            st.download_button(
                ":material/download:",
                dataframe_to_csv_bytes(export),
                file_name=f"{condition_save_name}_probe-{label}-{signal}.csv",
                mime="text/csv; charset=utf-8",
                key=f"download_probe_{label}", on_click="ignore",
                help="Download probe-readout CSV", width=40,
            )
    with help_col:
        with st.popover("❓"):
            if physical_pump:
                st.markdown(
                    r"""
The selected physical pump is both the perturbing beam and its own detector.
All configured pumps first determine one steady atomic polarization. The RF
response then uses one additional density-matrix perturbation shared by the
entire cell, driven self-consistently by the optical-path average of the
generated intensity and Stokes changes. There are no independently repumped
longitudinal slices, and the configured pump intensity is used without a
beam-area or cell-area rescaling.

Orientation induced and Alignment induced are the rank-1 and rank-2 readouts
with their own counterfactual closures. Total closes the full rank-1 plus
rank-2 response together, so it need not equal the sum of the two separately
closed curves. Optical rotation, ellipticity, normalized Stokes signals, and
fractional transmission all use the same spatially uniform approximation.
Both Fa and Fb participate in each closure. The Fa/Fb detection contributions
are projections of that same closed response, so they add as complex signals.
"""
                )
            else:
                st.markdown(
                    r"""
Probe-A detects Alkali A and Probe-B detects Alkali B. Each probe is treated as
a weak, non-perturbing detector: it does not pump the atoms, add light shift,
or broaden the magnetic resonance. The result is linear in both the probe
polarizability and the RF-induced density-matrix response.

The response selector shows the orientation-induced rank-1 signal, the
alignment-induced rank-2 signal, or their coherent total. For Total, the two
complex responses add before amplitude is calculated. The Mathur rank-2
coefficient is converted to the raw Cartesian Qᵢⱼ convention used by the
atomic-moment solver.

The same RF field excites Fa and Fb with signed g-factor weights. Each
manifold has its own optical coefficients at the same probe laser frequency.
The two complex manifold responses add before their amplitude is calculated;
their amplitudes need not add. Detected manifold changes only the readout.

Optical rotation and ellipticity are derived from the normalized transmitted
Stokes vector. X, Y, and amplitude use the same RF phase convention and the
same RF-axis/frequency sweep as the atomic-moment plot above. Responses are
reported per RF magnetic-field amplitude using
$d\Omega_{\mathrm{rf}}/dB_{\mathrm{rf}}=2\pi\nu_L(1\,\mathrm{nT})$.
The plot and CSV report rotation and ellipticity in mrad/nT.
"""
                )

    control_col, plot_col = st.columns([0.23, 0.77], gap="small")
    with control_col:
        key = f"probe_manifold_{label}"
        _result_selectbox_row(
            "Detected manifold:", ["Total", "Fa", "Fb"], key,
            format_func=lambda value: "Total" if value == "Total"
            else f"{value} (F={result['rf_manifolds'][value]:g})",
            proportions=(0.44, 0.56),
        )
        if manifold_choice == "Total":
            key = f"probe_show_manifold_decomposition_{label}"
            st.checkbox("Show manifold decomposition", key=_prime_result_widget(key),
                        on_change=_store_result_widget_value, args=(key,))
        key = f"probe_signal_{label}"
        _result_selectbox_row(
            "Probe signal:", list(signal_labels), key,
            format_func=signal_labels.get, proportions=(0.40, 0.60),
        )
        key = f"probe_response_component_{label}"
        _result_selectbox_row(
            "multipole contribution:",
            ["Orientation induced", "Alignment induced", "Total"], key,
            format_func=lambda value: value.replace(" induced", ""),
            proportions=(0.53, 0.47),
        )
        if response_choice == "Total":
            key = f"probe_show_decomposition_{label}"
            st.checkbox(
                "Show rank decomposition",
                key=_prime_result_widget(key),
                on_change=_store_result_widget_value,
                args=(key,),
            )
        key = f"probe_show_amplitude_{label}"
        st.checkbox(
            "Amplitude", key=_prime_result_widget(key),
            on_change=_store_result_widget_value, args=(key,),
        )
        for curve_label, field, pi_field in (
            ("In phase", "show_in_phase", "add_pi_in_phase"),
            ("Quadrature", "show_quadrature", "add_pi_quadrature"),
        ):
            curve_col, phase_col = st.columns([0.62, 0.38], gap="xxsmall")
            key = f"probe_{field}_{label}"
            pi_key = f"probe_{pi_field}_{label}"
            with curve_col:
                st.checkbox(
                    curve_label, key=_prime_result_widget(key),
                    on_change=_store_result_widget_value, args=(key,),
                )
            with phase_col:
                st.checkbox(
                    "Add π", key=_prime_result_widget(pi_key),
                    on_change=_store_result_widget_value, args=(pi_key,),
                )
    with plot_col:
        availability = result["probe_info"]["signal_availability"]
        if signal == "rotation" and not availability["rotation_available"]:
            st.info("Optical rotation is undefined for a purely circular input probe.")
            return
        if signal == "ellipticity" and not availability["ellipticity_available"]:
            st.info("Ellipticity is undefined at a purely circular input state.")
            return
        if not result["rf_available"]:
            st.warning("Probe response is unavailable because the RF atomic response is unavailable.")
            return
        if physical_pump and not result["probe_info"].get(
            "physical_pump_available", False
        ):
            st.warning(result["probe_info"].get(
                "physical_pump_reason", "The physical-pump response is unavailable."
            ))
            return
        show_amplitude = bool(st.session_state[f"probe_show_amplitude_{label}"])
        show_x = bool(st.session_state[f"probe_show_in_phase_{label}"])
        show_y = bool(st.session_state[f"probe_show_quadrature_{label}"])
        selected = []
        if show_amplitude:
            selected.append((0, "Amplitude", "-"))
        if show_x:
            selected.append((
                1,
                f"In phase ({rf_component_legend_label('X', add_pi_x)})",
                "--",
            ))
        if show_y:
            selected.append((
                2,
                f"Quadrature ({rf_component_legend_label('Y', add_pi_y)})",
                ":",
            ))
        if not selected:
            st.info("Select at least one probe curve.")
            return
        plot_curves = []
        for index, component_label, linestyle in selected:
            plot_curves.append(dict(
                name=f"{manifold_label} {response_choice.replace(' induced', '')} {component_label}",
                values=plotted_total[index] * plot_scale,
                color="#000000", linestyle=linestyle,
            ))
        if (
            response_choice == "Total"
            and st.session_state[f"probe_show_decomposition_{label}"]
        ):
            for rank in ("orientation", "alignment"):
                rank_result = response[rank][signal]
                plotted_rank = prepare_weak_rf_plot_values(
                    rank_result["amplitude"], rank_result["in_phase"],
                    rank_result["quadrature"], flip_in_phase=add_pi_x,
                    flip_quadrature=add_pi_y,
                )
                plotted_rank = tuple(
                    values * rf_rabi_rad_s_per_nT for values in plotted_rank
                )
                for index, component_label, linestyle in selected:
                    plot_curves.append(dict(
                        name=f"{rank.title()} {component_label}",
                        values=plotted_rank[index] * plot_scale,
                        color={"orientation": "#2ca02c", "alignment": "#9467bd"}[rank],
                        linestyle=linestyle, alpha=0.75,
                    ))
        show_manifolds = (
            manifold_choice == "Total"
            and st.session_state[f"probe_show_manifold_decomposition_{label}"]
        )
        if show_manifolds:
            for manifold in ("Fa", "Fb"):
                values = result["probe_manifold_response"][manifold][response_key][signal]
                projected = prepare_weak_rf_plot_values(
                    values["amplitude"], values["in_phase"], values["quadrature"],
                    flip_in_phase=add_pi_x, flip_quadrature=add_pi_y,
                )
                for index, component_label, linestyle in selected:
                    plot_curves.append(dict(
                        name=f"{manifold} {component_label}",
                        values=projected[index] * rf_rabi_rad_s_per_nT * plot_scale,
                        color={"Fa": "#1f77b4", "Fb": "#ff7f0e"}[manifold],
                        linestyle=linestyle, alpha=0.8,
                    ))
        signal_axis_labels = {
            "rotation": "dψ/dB_rf (mrad/nT)",
            "ellipticity": "dχ/dB_rf (mrad/nT)",
            "s1": "ds₁/dB_rf (nT⁻¹)",
            "s2": "ds₂/dB_rf (nT⁻¹)",
            "s3": "ds₃/dB_rf (nT⁻¹)",
            "transmission": "dT/dB_rf (nT⁻¹)",
        }
        render_hover_response_plot(
            result["rf_frequencies_hz"], plot_curves,
            _rf_resonances_in_sweep(result, label), label=label,
            y_title=signal_axis_labels[signal],
        )


def _matrix_dataframe(matrix, result, prefix=""):
    labels = [f"{prefix}{state['label']}" for state in result["ground_states"]]
    return pd.DataFrame(matrix, index=labels, columns=labels)


@st.fragment
def _render_zeeman_section(label, atom_name):
    _begin_result_fragment()
    section = st.expander("Zeeman properties and populations", expanded=True,
                          key=f"acc_zeeman_open_{label}", on_change="rerun")
    if not section.open:
        return
    with section:
        if not _physics_view_ready():
            return
        result = _equilibrium_result()[label]
        display_df = _zeeman_display_dataframe(result)
        visible_columns_key = f"zeeman_visible_columns_{label}"
        existing_visible_columns = st.session_state.get(
            visible_columns_key, list(ZEEMAN_DEFAULT_VISIBLE_COLUMN_KEYS)
        )
        st.session_state[visible_columns_key] = [
            key for key in ZEEMAN_OPTIONAL_COLUMN_KEYS if key in existing_visible_columns
        ]
        left, right = st.columns([1, 3], gap="small")
        with left:
            _compact_title("Populations")
            _render_population_plot(result)
        with right:
            columns_col, _spacer_col, download_col, help_col = st.columns(
                [0.17, 0.55, 0.20, 0.08], gap="small"
            )
            with columns_col:
                with st.popover("Columns"):
                    st.caption("F and m are always visible.")
                    with st.container(key=f"zeeman_column_options_{label}", gap=None):
                        option_columns = st.columns(2, gap="medium")
                        for index, column_key in enumerate(ZEEMAN_OPTIONAL_COLUMN_KEYS):
                            widget_key = f"_zeeman_column_{label}_{index}"
                            st.session_state[widget_key] = (
                                column_key in st.session_state[visible_columns_key]
                            )
                            with option_columns[index % 2]:
                                st.checkbox(
                                    ZEEMAN_COLUMN_LABELS[column_key],
                                    key=widget_key,
                                    on_change=_store_zeeman_column_visibility,
                                    args=(label, column_key, widget_key),
                                )
            with download_col:
                with st.container(horizontal_alignment="right"):
                    st.download_button(
                        ":material/download:", dataframe_to_csv_bytes(display_df),
                        file_name=f"{condition_save_name}_alkali-{label}_zeeman.csv",
                        mime="text/csv; charset=utf-8", on_click="ignore", key=f"download_zeeman_{label}",
                        help="Download Zeeman table CSV", width=40,
                    )
            with help_col:
                with st.popover("❓"):
                    st.markdown(
                        r"""
$F$ and $m$ label the ground-state hyperfine manifold and its Zeeman sublevel.

$P_F=\sum_{m=-F}^{F}P_m$ is the total population of manifold $F$; $P_m$ is the population of $|F,m\rangle$; and $D_m=P_m-P_{m-1}$ is the adjacent-sublevel population difference.

$\nu_{F,m}^{\mathrm{VS}}$ and $\nu_{F,m}^{\mathrm{TS}}$ are the vector and tensor contributions to the light shift of the state $|F,m\rangle$. The total state light shift is
$\nu_{F,m}^{\mathrm{LS}}=\nu_F^{\mathrm{SS}}+\nu_{F,m}^{\mathrm{VS}}+\nu_{F,m}^{\mathrm{TS}}+\nu_{F,m}^{\mathrm{res}}$, where $\nu_F^{\mathrm{SS}}$ is the scalar contribution and $\nu_{F,m}^{\mathrm{res}}$ is any residual left by the scalar-vector-tensor fit. The scalar contribution contains both a common-mode shift shared by the ground hyperfine manifolds and a manifold-dependent hyperfine shift. A common scalar shift cancels from every transition frequency; the scalar shift within one manifold also cancels from its adjacent-Zeeman transition frequencies.

$\nu_{F,m}^{B}=m(g_F/g_{F_+})\nu_{B,+}$ is the static-field Zeeman shift, and
$\nu_m=[\nu_{F,m}^{\mathrm{LS}}+\nu_{F,m}^B]-[\nu_{F,m-1}^{\mathrm{LS}}+\nu_{F,m-1}^B]$
is the total adjacent-sublevel resonance frequency.

$\Lambda_m$ is the total repopulation rate into $|F,m\rangle$, divided by its steady-state population.

$G_m^{\mathrm{OP}}$, $G_m^{\mathrm{ER}}$, and $G_m^{\mathrm{SE}}$ are signed fractional population-loss rates due to optical pumping, electron randomization, and spin exchange. Positive values mean net loss. $\mathrm{SE,self}$ means same-species spin exchange, while $\mathrm{SE,cross}$ means exchange with the other active alkali.

$\Gamma_m^{\mathrm{OP}}$, $\Gamma_m^{\mathrm{ER}}$, and $\Gamma_m^{\mathrm{SE}}$ are the corresponding self-decay rates of the adjacent coherence $\rho_{m,m-1}$. In particular,
$\Gamma_m^{\mathrm{OP}}=(G_m^{\mathrm{OP}}+G_{m-1}^{\mathrm{OP}})/2$.

Uniform relaxation acts as $\dot\rho=R_u[\mathrm{Tr}(\rho)I/N-\rho]$.
Its signed fractional population rate is $G_m^u=R_u[1-1/(N p_m)]$ for
normalized populations, and its adjacent-coherence decay rate is
$\Gamma_m^u=R_u$. It relaxes both hyperfine manifolds toward their
degeneracy-weighted unpolarized populations and is included in the totals.

$G_m$ and $\Gamma_m$ are the sums of all displayed population-loss and adjacent-coherence relaxation mechanisms. $\Gamma_m/(2\pi)$ expresses the total angular decay rate as an ordinary linewidth in hertz.
"""
                    )
            st.markdown(
                render_zeeman_properties_table_html(
                    display_df, st.session_state[visible_columns_key]
                ),
                unsafe_allow_html=True,
            )
        _render_population_and_rate_summary(result)
        _render_rate_matrices(result, label)


def _render_rate_matrices(result, label):
    section = st.expander("Rate matrices", expanded=False,
                          key=f"acc_rate_matrices_open_{label}", on_change="rerun")
    if not section.open:
        return
    with section:
        st.markdown("**Optical population generator**")
        st.dataframe(_matrix_dataframe(result["L_optical"], result), width="stretch")
        st.markdown("**Electron-randomization map**")
        st.dataframe(_matrix_dataframe(result["M_ER"], result), width="stretch")
        st.markdown("**Uniform-relaxation population generator (s⁻¹)**")
        st.dataframe(_matrix_dataframe(result["L_uniform"], result), width="stretch")
        st.markdown("**Self spin-exchange map**")
        st.dataframe(_matrix_dataframe(result["self_map"], result), width="stretch")
        st.markdown("**Cross spin-exchange map**")
        st.dataframe(_matrix_dataframe(result["cross_map"], result), width="stretch")
        st.markdown("**Local small-signal population Jacobian block**")
        st.dataframe(_matrix_dataframe(result["J_population"], result), width="stretch")
        if active_B:
            equilibrium = _equilibrium_result()
            st.markdown("**Coupled A/B population Jacobian**")
            labels = [f"{species}:{state['label']}" for species in ("A", "B")
                      for state in equilibrium[species]["ground_states"]]
            st.dataframe(pd.DataFrame(equilibrium["J_coupled"], index=labels, columns=labels), width="stretch")
            st.caption(accent_caption(
                "Block order: J_AA, J_AB; J_BA, J_BB. "
                "Off-diagonal blocks are cross-species spin-exchange feedback."
            ))


def _render_angular_probability_section(label):
    section = st.expander("Steady state time evolution of angular momentum probability surface (AMPS)",
                          expanded=False, key=f"acc_surface_open_{label}", on_change="rerun")
    if not section.open:
        st.session_state[f"acc_surface_playing_{label}"] = False
        return
    with section:
        _render_angular_probability_content(label)


@st.fragment(run_every=0.5)
def _render_angular_probability_content(label):
    _begin_result_fragment()
    with st.container():
        if not _physics_view_ready():
            return
        equilibrium = _equilibrium_result()
        result = dict(equilibrium[label], rf_axis=st.session_state[f"rf_axis_{label}"])
        if not result["light_shift_available"] or (
            not result["static_field_aligned"] and abs(common["static_field_nT"]) > 0.0
        ):
            st.info("The weak RF coherence response is unavailable for these field and light-shift conditions.")
            return
        frequency_key = f"acc_surface_frequency_hz_{label}"
        if st.session_state.get(frequency_key) is None:
            st.session_state[frequency_key] = max(
                1.0, abs(upper_larmor_frequency_from_field_nT(
                    result["atom_name"], result["field_parallel_nT"]
                )))
        st.session_state.setdefault(f"acc_surface_amplitude_nT_{label}", 0.1)
        phase_key = f"acc_surface_phase_deg_{label}"
        playing_key = f"acc_surface_playing_{label}"
        st.session_state.setdefault(phase_key, 0)
        st.session_state.setdefault(playing_key, False)
        if st.session_state[playing_key]:
            elapsed = monotonic() - st.session_state[f"acc_surface_play_start_s_{label}"]
            origin = st.session_state[f"acc_surface_play_origin_deg_{label}"]
            # Playback is intentionally visual time, not physical RF time.
            st.session_state[phase_key] = int(round((origin + 90.0 * elapsed) / 10.0)) * 10 % 360
        manifolds = sorted({float(state["F"]) for state in result["ground_states"]}, reverse=True)
        selected_F_key = f"acc_surface_manifold_F_{label}"
        if st.session_state.get(selected_F_key) not in manifolds:
            st.session_state[selected_F_key] = manifolds[0]
        selected_F = st.session_state[selected_F_key]
        manifold_population = sum(
            float(result["population"][index])
            for index, state in enumerate(result["ground_states"])
            if np.isclose(float(state["F"]), selected_F)
        )
        phase_deg = st.session_state[phase_key]
        playback_col, label_col, actions_col = st.columns(
            [1, 1, 1], gap="small", vertical_alignment="center"
        )
        with playback_col:
            playing = st.session_state[playing_key]
            if st.button("Stop" if playing else "Start",
                         key=f"acc_surface_play_toggle_{label}", width=90,
                         help="Freeze the current phase" if playing else "Play one RF cycle repeatedly"):
                st.session_state[playing_key] = not playing
                if not playing:
                    _reset_surface_playback_origin(label)
        with label_col:
            with st.container(horizontal=True, horizontal_alignment="center"):
                st.markdown(f"**F={selected_F:g}**  ($P_F$={manifold_population:.3g})",
                            width="content")
        local_frame = {
            "z": "(x, y, z)", "x": "(y, z, x)", "y": "(z, x, y)",
        }[result["q_axis"]]
        with actions_col:
            actions = st.container(horizontal=True, horizontal_alignment="right", wrap=False)
        with actions:
            with st.popover("❓"):
                st.markdown(r"""
**Physics.** For the selected hyperfine manifold $F$, define
$Q_F(\theta,\varphi,t)$ as $(2F+1)/(4\pi)$ times
$\langle F,F(\theta,\varphi)|\rho(t)|F,F(\theta,\varphi)\rangle$.
Here $\rho(t)$ is the atomic density matrix at that phase, and
$|F,F(\theta,\varphi)\rangle$ has the maximum spin projection $F$ along
direction $(\theta,\varphi)$. Thus $Q_F$ is the coherent-state angular
probability density. Integrating $Q_F$ over all directions gives the manifold
population $P_F$. Distance from the
origin is $4\pi Q_F/P_F$, so an isotropic manifold appears as a unit sphere.
Amber color follows this relative probability; lighting shows its shape.
At each phase, the app adds the first-order RF coherence response
$\chi_\omega$ to the steady-state density matrix $\rho_0$, with
$\omega=2\pi f_{\rm RF}$. RF-induced population changes are second order.
""")
                st.caption(accent_caption(
                    rf"Current RF phase: ${phase_deg}^\circ$ "
                    f"($t/T={phase_deg / 360.0:.3f}$). "
                    f"Local axes $(x',y',z')={local_frame}$ in laboratory coordinates."
                ))
                st.markdown(r"""
**Mouse gestures.** Drag to rotate, Shift+drag to roll, Ctrl+drag or middle-drag
to pan, and scroll to zoom. Double-click the plot to center the current shape
without changing its rotation or zoom. Each labeled axis begins where it exits
the surface.

**Playback and saving.** Start loops through one RF cycle in four seconds;
Stop freezes the phase. Moving the RF phase slider also stops playback at the
selected phase. Playback speed is independent of $f_{\rm RF}$. Save as
offers a self-contained interactive HTML file and a one-cycle GIF from the current phase and
viewing angle, zoom, and pan.
""")
        controls_col, surface_col = st.columns([2, 8], gap="small", vertical_alignment="top")
        controls_key = f"acc_surface_controls_{label}"
        with controls_col:
            with st.container(width="stretch", key=controls_key):
                selected_F = st.selectbox(
                    "Hyperfine manifold", manifolds, format_func=lambda F: f"F={F:g}",
                    key=selected_F_key,
                )
                frequency = st.number_input("RF frequency (Hz)", min_value=0.001,
                                            key=frequency_key, format="%.3f")
                amplitude_nT = st.number_input("RF amplitude (nT)", min_value=0.0,
                                               step=0.01, format="%.4f",
                                               key=f"acc_surface_amplitude_nT_{label}")
                phase_deg = st.slider("RF phase (°)", 0, 360, step=10,
                                      key=phase_key, on_change=_select_surface_phase,
                                      args=(label,))
        context = contexts_cached(equilibrium, common).get(label)
        if context is None:
            st.info("The weak RF coherence response is unavailable for these conditions.")
            return
        phasor = weak_rf_density_phasor(result, frequency, context=context)
        omega_per_nT = 2.0 * np.pi * upper_larmor_frequency_from_field_nT(
            result["atom_name"], 1.0
        )
        phase = np.deg2rad(phase_deg)
        oscillation = phasor * np.exp(-1j * phase)
        density = (np.diag(np.asarray(result["population"], dtype=complex))
                   + amplitude_nT * omega_per_nT * (oscillation + oscillation.conj().T))
        if np.min(np.linalg.eigvalsh(density)) < -1e-9:
            st.warning("This RF amplitude exceeds the physical range of the first-order response. Reduce it to view the probability surface.")
            return
        with surface_col:
            _, _, camera_view = render_angular_probability_surfaces(
                result, density, selected_F, key_prefix=f"acc_surface_{label}",
                controls_key=controls_key,
            )
        with actions:
            save_as = st.popover(
                "Save as", icon=":material/save_as:",
                key=f"acc_surface_save_as_{label}", on_change="rerun",
            )
            snapshot_key = f"_acc_surface_export_snapshot_{label}"
            if save_as.open:
                with save_as:
                    if snapshot_key not in st.session_state:
                        with st.spinner("Preparing AMPS files..."):
                            try:
                                html_data = angular_probability_html(
                                    result, selected_F, phasor, amplitude_nT, omega_per_nT,
                                    camera=camera_view, phase_deg=phase_deg,
                                )
                                gif_data = angular_probability_gif(
                                    result, selected_F, phasor, amplitude_nT, omega_per_nT,
                                    camera=camera_view, phase_deg=phase_deg,
                                )
                                st.session_state[snapshot_key] = (html_data, gif_data)
                            except ValueError as exc:
                                st.session_state[snapshot_key] = str(exc)
                    snapshot = st.session_state.get(snapshot_key)
                    if isinstance(snapshot, str):
                        st.error(snapshot)
                    elif snapshot is not None:
                        html_data, gif_data = snapshot
                        stem = f"{condition_save_name}_alkali-{label}_F{selected_F:g}_angular-probability"
                        st.download_button(
                            "Self-contained html", data=html_data,
                            file_name=f"{stem}.html", mime="text/html",
                            on_click="ignore", key=f"download_angular_probability_html_{label}",
                            help="Save an interactive, offline HTML file with one RF cycle",
                        )
                        st.download_button(
                            "GIF animation (1 cycle)", data=gif_data,
                            file_name=f"{stem}_1-cycle.gif", mime="image/gif",
                            on_click="ignore", key=f"download_angular_probability_gif_{label}",
                            help="Save one RF cycle from the current phase and view",
                        )
                        st.caption("Files capture the phase and view when Save as opens.")
            else:
                st.session_state.pop(snapshot_key, None)


def _reset_surface_playback_origin(label):
    st.session_state[f"acc_surface_play_start_s_{label}"] = monotonic()
    st.session_state[f"acc_surface_play_origin_deg_{label}"] = (
        st.session_state[f"acc_surface_phase_deg_{label}"] % 360
    )


def _select_surface_phase(label):
    st.session_state[f"acc_surface_playing_{label}"] = False
    _reset_surface_playback_origin(label)


@st.fragment
def _render_atomic_section(label, atom_name):
    _begin_result_fragment()
    section = st.expander("Atomic field response", expanded=False,
                          key=f"acc_atomic_open_{label}", on_change="rerun")
    if section.open:
        with section:
            if not _physics_view_ready():
                return
            result = atomic_cached(_equilibrium_result(), label, _rf_configuration(label, atomic=True), common)
            _render_rf(result, label)


@st.fragment
def _render_optical_section(label, atom_name):
    _begin_result_fragment()
    section = st.expander("Optical field response", expanded=True,
                          key=f"acc_optical_open_{label}", on_change="rerun")
    if section.open:
        with section:
            if not _physics_view_ready():
                return
            probe = probe_A if label == "A" else probe_B
            result = optical_cached(_equilibrium_result(), label, _rf_configuration(label), probe, common)
            _render_probe_response(result, label)


@st.fragment
def _render_transition_section(label, atom_name):
    _begin_result_fragment()
    section = st.expander("Optical transition frequencies", expanded=False,
                          key=f"acc_transitions_open_{label}", on_change="rerun")
    if section.open:
        with section:
            if not _physics_view_ready():
                return
            transition_df = hyperfine_transition_table(
                atom=ATOMS[atom_name], n2_pressure_torr=n2_pressure_torr,
                n2_coeffs=n2_coeffs_A if label == "A" else n2_coeffs_B, allowed_only=True,
                pump_beams=[beam for beam in all_beams if beam["target_label"] == label],
                temperature_C=temperature_C,
            )
            st.markdown(render_transition_table_html(transition_df), unsafe_allow_html=True)


def _render_species_result(label):
    atom_name = atom_A_name if label == "A" else atom_B_name
    q_control, q_caption = st.columns([0.22, 0.78], gap="small")
    with q_control:
        q_axis_key = f"q_axis_{label}"
        st.selectbox(
            f"Alkali {label} quantization axis", ["z", "x", "y"],
            key=_prime_result_widget(q_axis_key), on_change=_store_result_widget_value,
            args=(q_axis_key,),
        )
    with q_caption:
        field_parallel = static_field_vector_nT(common)["xyz".index(st.session_state[q_axis_key])]
        larmor_hz = upper_larmor_frequency_from_field_nT(atom_name, field_parallel)
        st.caption(accent_caption(
            f"Shared static field: {static_field_nT:g} nT, θ={static_field_theta_deg:d}°, φ={static_field_phi_deg:d}°; "
            f"Alkali {label} upper-manifold Larmor frequency: {larmor_hz:.6g} Hz."
        ))
    _render_zeeman_section(label, atom_name)
    response = st.expander("Field response", expanded=True,
                           key=f"acc_field_response_open_{label}", on_change="rerun")
    if response.open:
        with response:
            _render_shared_rf_controls(label)
            _render_angular_probability_section(label)
            _render_atomic_section(label, atom_name)
            _render_optical_section(label, atom_name)
    _render_transition_section(label, atom_name)


if active_B:
    result_labels = [f"Alkali A — {atom_A_name}", f"Alkali B — {atom_B_name}"]
    if st.session_state.get("result_species_tab") not in result_labels:
        st.session_state["result_species_tab"] = result_labels[0]
    result_tab_A, result_tab_B = st.tabs(
        result_labels,
        key="result_species_tab",
        on_change="rerun",
    )
    if result_tab_A.open:
        with result_tab_A:
            _render_species_result("A")
    elif result_tab_B.open:
        with result_tab_B:
            _render_species_result("B")
else:
    _render_species_result("A")

_page_rendering = False

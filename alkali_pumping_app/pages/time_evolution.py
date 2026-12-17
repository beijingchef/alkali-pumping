"""Coherent pumping transients and pump-on steady-state probe spectra."""

import altair as alt
import plotly.graph_objects as go
from contextvars import copy_context
from hashlib import sha256
import pickle
import numpy as np
import streamlit as st

from alkali_pumping_app.physics.constants import ATOMS
from alkali_pumping_app.ui.orientation_stability import render_stability
from alkali_pumping_app.physics.scan_basis import SCAN_POPULATION_AXES, scan_axis_direction
from alkali_pumping_app.ui.time_evolution_cache import (
    evolution_cached as _evolution_cached, display_cached as _display_cached,
    scan_display_cached as _scan_display_cached,
    steady_cached as _steady_cached, spectrum_cached as _spectrum_cached, probe_cached as _probe_cached,
)
from alkali_pumping_app.ui.live_probe import LiveProbe
from alkali_pumping_app.ui.live_probe_chart import mount_live_probe_chart, update_live_probe_chart
from alkali_pumping_app.ui.page_state import register_persistent_page_settings, preserve_persistent_page_settings
from alkali_pumping_app.ui.population_plot import render_population_plot
from alkali_pumping_app.ui.plot_style import style_altair_text
from alkali_pumping_app.ui.exports import dataframe_to_csv_bytes
from alkali_pumping_app.ui.time_evolution_conditions import PLOTTED_MOMENTS, PLOTTED_PROBE_SIGNALS, PLOTTED_SCAN_SIGNALS
from alkali_pumping_app.ui.time_evolution_data import (
    probe_scan_export_dataframe, section_export_dataframe, series_frame, zeeman_plot_frame,
    steady_density_matrix_export_dataframe,
)
from alkali_pumping_app.ui.time_evolution_settings import (
    key, perturbing_probe_beam, render_sidebar, refresh_settings_download,
)


st.set_page_config(initial_sidebar_state=420)
species_A, species_B, beams, common, probes = render_sidebar()
t2 = st.session_state[key("t2_s")]
t1 = max((beam["start_s"] + beam["duration_s"] for beam in beams
          if beam["intensity"] > 0 and beam["duration_s"] > 0), default=0.0)
probe_start = st.session_state[key("probe_start_s")]
probe_duration = st.session_state[key("probe_duration_s")]
field_start = st.session_state[key("field_start_s")]
field_duration = st.session_state[key("field_duration_s")]
field_window = (field_start, field_duration)
SECTION_CONTROL_WIDTH = 56
SCAN_AXIS_WIDTH = 125
POPULATION_SELECTOR_WIDTH = 130
POPULATION_SNAPSHOTS = ("Steady state", "End of pump")

# Native bordered containers have symmetric padding. Limit this exception to
# plot panels so their lower margin can be reduced independently.
st.html("""
<style>
[class*="st-key-te_plot_panel_"] { padding-bottom: 0.25rem !important; }
[class*="st-key-te_axis_label_"] {
    position: relative;
    height: 270px;
    min-height: 270px;
    overflow: visible !important;
}
[class*="st-key-te_axis_label_"] [data-testid="stElementContainer"],
[class*="st-key-te_axis_label_"] [data-testid="stMarkdown"] {
    position: static;
}
[class*="st-key-te_axis_label_"] [data-testid="stMarkdownContainer"] {
    position: absolute;
    left: 50%;
    top: 50%;
    width: max-content;
    white-space: nowrap;
    transform: translate(-50%, -50%) rotate(-90deg);
    font-size: 12px;
}
[class*="st-key-te_axis_label_"] p { margin: 0; }
[class*="st-key-te_axis_label_"],
[class*="st-key-te_axis_label_"] .katex { color: #000000 !important; }
[class*="st-key-te_scan_axis_control_label_"] [data-testid="stMarkdownContainer"],
[class*="st-key-te_scan_axis_control_label_"] [data-testid="stMarkdownContainer"] *,
[class*="st-key-te_scan_population_control_label_"] [data-testid="stMarkdownContainer"],
[class*="st-key-te_scan_population_control_label_"] [data-testid="stMarkdownContainer"] *,
[class*="st-key-te_scan_range_label_"] [data-testid="stMarkdownContainer"],
[class*="st-key-te_scan_range_label_"] [data-testid="stMarkdownContainer"] * {
    color: #000000 !important;
    opacity: 1 !important;
}
</style>
""")

def _render_page_help():
    with st.popover("❓", help="About Time evolution", key=key("page_help")):
        st.markdown(r"""
Initially unpolarized atoms have equal probability in every ground Zeeman
state. Each pump is active during its own start-time and duration window.
The configured magnetic field acts only during its start-time and duration window.
Electron randomization, uniform relaxation,
and self/cross spin exchange remain active throughout. RF is off.

Time-domain graphs span zero to the total time. Dashed vertical lines mark
beam, probe and field event boundaries; populations remain continuous there.

The density-matrix model retains all Zeeman coherences within each ground
hyperfine level, with magnetic precession and pump AC-Stark evolution. Each
species has independent population and moment axes. The Zeeman selector is
in its section's top row; the moment selector is before its checkboxes.
The steady-state scan has its own independent population axis before its signal checkboxes.
Neither needs to align with the magnetic field.
The Zeeman axis defines populations and exported coherences. Electron
polarization and $Q_{qq}$ use the atomic-moment axis.
$F_x,F_y,F_z$ use laboratory axes. The alignment frame
$(\hat{\mathbf u},\hat{\mathbf v},\hat{\mathbf q})$ is right-handed:
$(y,z,x)$ for $q=x$, $(z,x,y)$ for $q=y$, and $(x,y,z)$ for $q=z$.
Inter-hyperfine coherences are averaged out. Magnetic-field shifts are omitted
from optical detunings. A **Weak** fixed probe reads the density matrix during
its configured window without changing the evolution. With **Weak** unchecked,
its absorption, repopulation and light shift act during that window.

Each section places help and download at the right end of its top control row.
The plots below use the full section width.
Section CSVs contain all displayed curves in the plotted units,
with timing and species metadata.

Steady-state weak probe signal scanning separately converges the pump-on steady state and scans
the selected probe D line. The left 30% shows both Zeeman-population manifolds
for either that steady state or the exact pump turn-off sample as two taller,
framed panels with a compact gap and wider bars.
The right 70% contains three signal checkboxes in one row before the detuning slider.
Only optical rotation starts checked; ellipticity and absorption are optional.
Selected signals appear one per row;
their dashed lines mark allowed hyperfine transitions. Scan results do
not depend on the transient pump, field or probe timing windows.

Zeeman populations, Atomic moments and Steady-state weak probe signal scanning start collapsed.
Only open sections create plots and controls or refresh them after sidebar
changes. Closing all time-domain sections defers transient integration until
one is opened. Turn off Auto update to edit several physical conditions, then
press Apply once. Pending curves and downloads are hidden until applied.
Atomic moments default to hyperfine polarization and $\langle F_z\rangle$.
Probe signal checkboxes select absorption, optical rotation and ellipticity;
only optical rotation starts checked. Each species has its own probe
selection. The scan offers the same three signals and calculates its steady
state only while open.
Selected plots start in default checkbox order. Newly checked plots append at
the end; unchecking removes a plot, and checking it again appends it at the end.
Plot order is retained in saved settings and section CSV columns.
""")


def _store_scan_range(label):
    widget_key = "_scan_widget_" + key(f"probe_scan_range_MHz_{label}")
    lower, upper = st.session_state[widget_key]
    low, high = key(f"probe_scan_min_MHz_{label}"), key(f"probe_scan_max_MHz_{label}")
    # Native range handles may meet; keep a nonzero interval for the spectrum.
    if upper - lower < 10.:
        if lower != st.session_state[low]:
            lower = max(-10000., upper - 10.)
            upper = max(upper, lower + 10.)
        else:
            upper = min(10000., lower + 10.)
            lower = min(lower, upper - 10.)
    st.session_state[low], st.session_state[high] = float(lower), float(upper)
    st.session_state[widget_key] = (float(lower), float(upper))


def _scan_range_slider(label):
    widget_key = "_scan_widget_" + key(f"probe_scan_range_MHz_{label}")
    st.session_state[widget_key] = (
        st.session_state[key(f"probe_scan_min_MHz_{label}")],
        st.session_state[key(f"probe_scan_max_MHz_{label}")],
    )
    st.slider("Scan range (MHz)", min_value=-10000., max_value=10000.,
              step=10., key=widget_key, on_change=_store_scan_range, args=(label,),
              label_visibility="collapsed")



def _scan_transition_ticks(label, transition_centers):
    # Native sliders have no custom tick API. Anchor marks to the actual track
    # so they keep its domain and horizontal padding when the layout resizes.
    positions = [(float(center) + 10000.) / 20000. * 100.
                 for center in transition_centers.values() if -10000. <= center <= 10000.]
    if not positions:
        return
    backgrounds = ", ".join("linear-gradient(#000000, #000000)" for _ in positions)
    offsets = ", ".join(f"{position:.8f}% 0" for position in positions)
    st.html(f"""<style>
.st-key-{key(f"scan_detuning_{label}")} [data-testid="stSlider"] [role="group"]
> [data-orientation="horizontal"] > div:first-child::after {{
    content: "";
    position: absolute;
    top: calc(100% + 2px);
    left: 0;
    width: 100%;
    height: 5px;
    background-image: {backgrounds};
    background-position: {offsets};
    background-size: 1px 5px;
    background-repeat: no-repeat;
    opacity: 1;
    pointer-events: none;
}}
</style>""")


def _moment_expression(name, q):
    u, v = {"x": ("y", "z"), "y": ("z", "x"), "z": ("x", "y")}[q]
    if name == "Q_uu-Q_vv":
        return rf"Q_{{{u}{u}}}-Q_{{{v}{v}}}"
    if name == "Q_qq":
        return rf"Q_{{{q}{q}}}"
    if name == "Q_uv":
        return rf"Q_{{{u}{v}}}"
    if name.startswith(("F_", "Q_")):
        symbol, indices = name.split("_", 1)
        return f"{symbol}_{{{indices}}}"
    return None


def _request_display_refresh():
    st.session_state[key("refresh_shared_display")] = True


def _store_plot_choice(selection_name, name, option_key):
    # Update only the toggled choice so the remaining plots keep their order.
    selected = list(st.session_state[key(selection_name)])
    if st.session_state[option_key]:
        if name not in selected:
            selected.append(name)
    else:
        selected = [item for item in selected if item != name]
    st.session_state[key(selection_name)] = selected
    if selection_name == "plotted_moments":
        _request_display_refresh()


def _population_snapshot_control(label, *, label_visibility="collapsed"):
    return st.selectbox(
        "Population", POPULATION_SNAPSHOTS,
        key=key(f"probe_scan_population_snapshot_{label}"),
        width=POPULATION_SELECTOR_WIDTH, label_visibility=label_visibility,
        format_func=str.lower,
        help="Switches the Zeeman bars and their population/density-matrix exports. "
             "The probe spectrum remains a pump-on steady-state scan.",
    )


def _section_controls(plots, *, species, label, section_id, title, export_frame=None,
                      help_text=None, horizontal=True):
    control_width = 40 if section_id == 'probe_scan' else SECTION_CONTROL_WIDTH
    export_species = dict(species, q_axis=species["moment_axis"]) if section_id == "atomic_moments" else species
    export = export_frame if export_frame is not None else section_export_dataframe(
        plots, species=export_species, label=label, section=title, t1_s=t1, t2_s=t2,
        beam_windows=[(beam["name"], beam["start_s"], beam["duration_s"]) for beam in physical_beams],
        probe_window=(probe_start, probe_duration), field_window=field_window,
        field_nT=common["static_field_nT"],
    )
    if not export.empty:
        export["hfs_interference"] = common["hfs_interference"]
        export["probe_feedback_enabled"] = common["probe_feedback"]
    if section_id == "probe_signal" and live.status in ("paused", "stopped") and not export.empty:
        export["trace_status"] = live.status
        export["last_sample_s"] = live.prefix[0][-1]
    # Streamlit permits disabling wrapping only for horizontal containers.
    with st.container(horizontal=horizontal, wrap=not horizontal, gap="xsmall",
                      horizontal_alignment="right" if horizontal else "center"):
        with st.popover("❓", help=f"About {title}", key=key(f"help_section_{label}_{section_id}"), width=SECTION_CONTROL_WIDTH):
            for plot in plots:
                st.markdown(f"${plot['math_title']}$" if plot["math_title"] else f"**{plot['title']}**")
                st.markdown(plot["explanation"])
            if not plots and section_id == "atomic_moments":
                st.markdown("Select moment checkboxes to display and download atomic-moment curves.")
            if not plots and section_id == "probe_signal":
                st.markdown("Select probe checkboxes to display and download probe-signal curves.")
            st.markdown(help_text or (
                "Dashed vertical lines mark beam, probe and field event boundaries. The CSV contains all displayed "
                "curves in this section, one column per curve, with plot names and plotted units "
                "in the column labels, time in seconds, and timing/species/axis metadata."
            ))
        st.download_button(
            ":material/download:", dataframe_to_csv_bytes(export),
            file_name=f"time_evolution_{label}_{species['atom_name']}_{section_id}.csv",
            mime="text/csv; charset=utf-8", key=key(f"download_section_{label}_{section_id}"),
            help=f"Download {title} CSV", disabled=not plots and (export_frame is None or export_frame.empty),
            on_click="ignore", width=control_width,
        )


def _plot(frame, y_label, title, *, species, label, plot_id, value_unit, explanation, section_plots,
          show_legend=True, math_title=None, x_label="Time (s)", x_domain=None,
          show_switch=True, reference_lines=None):
    section_plots.append(dict(frame=frame, y_label=y_label, title=title,
                              value_unit=value_unit, explanation=explanation, math_title=math_title))
    with st.container(border=True, key=key(f"plot_panel_{label}_{plot_id}")):
        st.markdown(f"${math_title}$" if math_title else f"**{title}**")
        if not np.isfinite(frame[y_label]).any():
            st.info(f"{title} is undefined for this input polarization or extinguished output.")
            return
        # Choose precision once for the graph's complete vertical extent,
        # including all displayed curves and zero, rather than per sample.
        values = frame[y_label].to_numpy(dtype=float)
        small_range = np.max(np.abs(values[np.isfinite(values)])) < 0.01
        quantity_axis = alt.Axis(
            format=".2e", labelExpr="datum.value === 0 ? '0' : format(datum.value, '.2e')",
        ) if small_range else alt.Axis()
        quantity_format = ".2e" if small_range else ".6g"
        # Vega axis titles are plain text. Reserve a narrow native Streamlit
        # label beside the chart so KaTeX can typeset subscripts and powers.
        axis_math = {
            "⟨S·I⟩/ℏ²": r"\langle\mathbf S\cdot\mathbf I\rangle/\hbar^2",
            "2⟨S_q⟩/ℏ": r"2\langle S_q\rangle/\hbar",
            **{f"⟨F_{axis}⟩/ℏ": rf"\langle F_{{{axis}}}\rangle/\hbar" for axis in "xyz"},
            "Absorption 1 − I_out/I_in": r"1-I_{\mathrm{out}}/I_{\mathrm{in}}",
        }.get(y_label)
        if y_label.startswith("⟨Q_") and math_title:
            axis_math = math_title + r"/\hbar^2"
        curve = alt.Chart(frame).mark_line().encode(
            x=alt.X(f"{x_label}:Q", scale=alt.Scale(domain=x_domain if x_domain is not None else [0, t2])),
            y=alt.Y(f"{y_label}:Q", title=None if axis_math else y_label,
                    scale=alt.Scale(zero=True), axis=quantity_axis),
            color=alt.Color("Series:N", sort=list(frame["Series"].drop_duplicates()), legend=alt.Legend(
                orient="top-right", direction="vertical", title=None, padding=5, offset=5,
            ) if show_legend else None),
            tooltip=[alt.Tooltip(f"{x_label}:Q", format=".6g"), "Series:N",
                     alt.Tooltip(f"{y_label}:Q", format=quantity_format)],
        )
        chart = alt.layer(curve)
        if show_switch:
            switch = alt.Chart({"values": [{"switch": value} for value in event_times]}).mark_rule(
                color="#666666", strokeDash=[5, 4]
            ).encode(x=alt.X("switch:Q", title=x_label))
            chart += switch
        if reference_lines:
            markers = alt.Chart({"values": reference_lines}).mark_rule(
                color="#555555", opacity=.7, strokeWidth=1, strokeDash=[2, 3],
            ).encode(x=alt.X("center:Q", title=x_label),
                     tooltip=["transition:N", alt.Tooltip("center:Q", format=".6g", title="Detuning (MHz)")])
            chart += markers
        chart = style_altair_text(chart.properties(
            description=title, height=260,
            padding={"left": 5, "right": 5, "top": 5, "bottom": 5},
        ))
        if axis_math:
            with st.container(horizontal=True, vertical_alignment="top", gap=None, wrap=False):
                with st.container(width=36, border=False,
                                  key=key(f"axis_label_{label}_{plot_id}")):
                    st.markdown(f"${axis_math}$")
                st.altair_chart(chart, width="stretch")
        else:
            st.altair_chart(chart, width="stretch")


# Execution controls are session UI preferences, independent of saved conditions.
st.session_state.setdefault(key("auto_update"), True)
register_persistent_page_settings([key("auto_update")])
register_persistent_page_settings([
    key(f"{section}_open_{label}") for label in ("A", "B")
    for section in ("zeeman_populations", "atomic_moments", "probe_signal", "probe_scan", "stability")
])
for label in ("A", "B"):
    st.session_state.setdefault(key(f"probe_scan_population_snapshot_{label}"), POPULATION_SNAPSHOTS[0])
register_persistent_page_settings([
    key(f"probe_scan_population_snapshot_{label}") for label in ("A", "B")
])
physical_beams = [beam for beam in beams if beam["intensity"] > 0]
active_labels = ("A", "B") if species_B is not None else ("A",)
continuous_probe_beams = [beam for label in active_labels
                          if (beam := perturbing_probe_beam(label, probes[label])) is not None]
evolution_beams = [*physical_beams, *continuous_probe_beams]
beam_windows = [(beam["start_s"], beam["duration_s"]) for beam in physical_beams]
beam_windows += [(probe_start, probe_duration) for _ in continuous_probe_beams]
event_times = sorted({value for start, duration in beam_windows if duration > 0
                      for value in (start, start + duration) if 0 < value < t2}
                     | ({probe_start, probe_start + probe_duration} - {0.0, t2}
                        if probe_duration > 0 else set())
                     | ({field_start, field_start + field_duration} - {0.0, t2}
                        if field_duration > 0 else set()))
scan_probes = {
    label: {name: probes[label][name] for name in (
        "line", "k_axis", "azimuth_deg", "ellipticity_deg", "path_length_cm"
    )}
    for label in active_labels
}
pump_signature = sha256(pickle.dumps((species_A, species_B, physical_beams, common))).hexdigest()
scan_signature = sha256(pickle.dumps((pump_signature, scan_probes))).hexdigest()
transient_signature = sha256(pickle.dumps((species_A, species_B, evolution_beams, common,
                                            probes, t1, t2, beam_windows, probe_start,
                                            probe_duration, field_window))).hexdigest()
with st.bottom:
    with st.container(horizontal=True, wrap=False, vertical_alignment="center"):
        auto_update = st.checkbox("Auto update", key=key("auto_update"), width="content")
        apply_changes = st.button("Apply", key=key("apply_conditions"), disabled=auto_update, width="content")
        _render_page_help()
if auto_update or apply_changes:
    st.session_state[key("applied_transient")] = transient_signature
    st.session_state[key("applied_steady")] = scan_signature
time_ready = st.session_state.get(key("applied_transient")) == transient_signature
scan_ready = st.session_state.get(key("applied_steady")) == scan_signature
if not time_ready or not scan_ready:
    st.info("Pending condition changes. Press Apply to update the opened sections.")

# One transient object is shared by all sections during this page render and
# its later fragment interactions. Cached solvers remain keyed by conditions.
evolution = None
labels = ["A", "B"] if species_B is not None else ["A"]
configs = {"A": species_A, "B": species_B}
_page_rendering = True
live = st.session_state.get(key("live_probe"))
if live is None or live.signature != transient_signature or (apply_changes and live.status == "stopped"):
    live = LiveProbe(transient_signature)
    st.session_state[key("live_probe")] = live
probe_views = {}
refresh_key = key("probe_refresh_hz")
st.session_state.setdefault(refresh_key, 4.0)


PROBE_PLOTS = (
    ("rotation_rad", 1000, "Rotation (mrad)", "Optical rotation", "mrad",
     "Rotation is relative to the input azimuth, in mrad. It is undefined for circular input "
     "polarization or effectively extinguished output."),
    ("ellipticity_rad", 1000, "Ellipticity (mrad)", "Ellipticity", "mrad",
     "Ellipticity is the transmitted ellipse angle in mrad, rather than its change from the "
     "input angle. It is undefined at effectively extinguished output."),
    ("absorption", 1, "Absorption 1 − I_out/I_in", "Absorption", "1",
     r"Absorption is the lost intensity fraction $1-I_{\mathrm{out}}/I_{\mathrm{in}}$, including scalar absorption. "
     "Zero means no loss and one means complete attenuation. It is not logarithmic absorbance."),
)


def _transient_result(run_live=None):
    global evolution
    if evolution is None:
        with st.spinner("Calculating pumping and relaxation…"):
            try:
                evolution = _evolution_cached(species_A, species_B, evolution_beams, common,
                                              t1, t2, beam_windows, field_window, _run_live=run_live,
                                              _refresh_interval=live.refresh_interval)
            except (ValueError, RuntimeError) as exc:
                live.stop()
                st.error(str(exc))
                st.stop()
        if evolution["sampling_limited"]:
            st.warning("The output is limited to 20,001 samples. Fast Larmor oscillations may be "
                       "undersampled; reduce total time or magnetic field to resolve them.")
    return evolution


def _pump_turn_off_species(transient, label):
    """Return one compact density sample at the exact pump turn-off time."""
    indices = np.flatnonzero(np.asarray(transient["time_s"]) == transient["t1_s"])
    if len(indices) != 1:
        raise RuntimeError("The transient trajectory has no unique pump turn-off sample.")
    physical_species = transient[label]
    snapshot = {name: value for name, value in physical_species.items()
                if name not in ("density_matrix", "population", "moments")}
    snapshot["density_matrix"] = physical_species["density_matrix"][indices[0]:indices[0] + 1]
    return snapshot


def _add_probe_replay(figure, times, signal, title):
    # Each frame contains a prefix of the original samples. Limit the number
    # of frames for long traces to bound the data sent to the browser.
    frame_count = min(48, max(16, 320_000 // len(times)))
    endpoints = np.unique(np.r_[
        times.searchsorted(np.linspace(times[0], times[-1], frame_count), side="right"),
        len(times),
    ])
    figure.frames = [
        go.Frame(name=str(end), traces=[0],
                 data=[go.Scatter(x=times[:end], y=signal[:end])])
        for end in endpoints
    ]
    playback = dict(mode="immediate", frame=dict(duration=75, redraw=False),
                    transition=dict(duration=0))
    figure.update_layout(
        height=310, margin=dict(t=60),
        annotations=[dict(text=f"<b>{title}</b>", showarrow=False, xref="paper", yref="paper",
                          x=0, xanchor="left", y=1.1, yanchor="middle",
                          font=dict(size=16, color="black"))],
        updatemenus=[dict(
            type="buttons", direction="right", showactive=False,
            x=1, xanchor="right", y=1.1, yanchor="middle",
            buttons=[
                dict(label="Play", method="animate", args=[None, dict(playback, fromcurrent=True)]),
                dict(label="Pause", method="animate", args=[[None], playback]),
                dict(label="Replay", method="animate", args=[None, dict(playback, fromcurrent=False)]),
            ],
        )],
    )


def _probe_view(label, species):
    config = configs[label]
    refresh_widget = key(f"probe_refresh_hz_{label}")

    def set_refresh_rate():
        st.session_state[refresh_key] = st.session_state[refresh_widget]
        st.session_state[key("refresh_shared_display")] = True

    with st.container(horizontal=True, gap="small", wrap=False, vertical_alignment="center"):
        with st.container(horizontal=True, width="stretch", gap="small"):
            for name in PLOTTED_PROBE_SIGNALS:
                option_key = key(f"probe_option_{label}_{name}")
                st.session_state[option_key] = name in st.session_state[key(f"plotted_probe_signals_{label}")]
                st.checkbox(name, key=option_key, on_change=_store_plot_choice,
                            args=(f"plotted_probe_signals_{label}", name, option_key), width="content")
        pause_slot = st.container(width="content").empty()
        stop_slot = st.container(width="content").empty()
        st.markdown("Refresh (Hz)", width="content")
        st.session_state[refresh_widget] = st.session_state[refresh_key]
        st.number_input("Probe refresh rate (Hz)", min_value=0.5, max_value=30.0,
                        step=0.5, format="%.1f", width=108, label_visibility="collapsed",
                        key=refresh_widget, on_change=set_refresh_rate,
                        help="Target chart updates per second during the live solve.")
        probe_controls = st.container(width=120, horizontal_alignment="right")
    probe_plot_specs = {plot[3]: plot for plot in PROBE_PLOTS}
    selected_plots = [probe_plot_specs[name]
                      for name in st.session_state[key(f"plotted_probe_signals_{label}")]]
    columns = st.columns(2, gap="small")
    slots = [columns[i % 2].empty() for i in range(len(selected_plots))]
    status = st.empty()
    active_controls = False

    def buttons(active):
        nonlocal active_controls
        if active and active_controls:
            return
        active_controls = active
        paused = live.status == "paused"
        stopped = live.status == "stopped"

        def restart():
            st.session_state[key("live_probe")] = LiveProbe(transient_signature)

        pause_slot.button("Restart" if stopped else "Continue" if paused else "Pause",
                          key=key(f"trace_toggle_{label}_{live.status if not active else 'active'}"),
                          disabled=not (active or paused or stopped),
                          on_click=restart if stopped else live.pause_or_continue)
        stop_slot.button("Stop", key=key(f"trace_stop_{label}_{'active' if active else live.status}"),
                         disabled=not (active or paused), on_click=live.stop)

    live_charts = {}

    def draw(transient=None, *, preview=False):
        probe_plots = []
        signals = None
        if selected_plots:
            try:
                if transient is None:
                    if live.prefix is not None:
                        times, signals = live.read(label, probes[label], common, config["n2_coeffs"])
                else:
                    times = transient["time_s"]
                    signals = _probe_cached(transient[label], probes[label], common, config["n2_coeffs"])
            except (ValueError, RuntimeError) as exc:
                status.error(f"Probe readout failed: {exc}")
                buttons(preview)
                return
        if signals is not None:
            for index, (signal, scale, y_label, title, value_unit, explanation) in enumerate(selected_plots):
                if preview and signal in live_charts:
                    handle, count = live_charts[signal]
                    if len(times) == count:
                        continue
                active_probe = ((probe_duration > 0) & (times >= probe_start)
                                & ((times < probe_start + probe_duration)
                                   | ((probe_start + probe_duration == t2) & (times == t2))))
                plotted_signal = np.where(active_probe, signals[signal] * scale, np.nan)
                if preview and signal in live_charts:
                    update_live_probe_chart(handle, times, plotted_signal)
                    live_charts[signal] = handle, len(times)
                    continue
                if not preview:
                    frame = series_frame(times, {title: plotted_signal}, y_label)
                    interaction = ("The weak probe reads the evolving state without perturbing it."
                                   if probes[label]["weak"] else
                                   "The probe also drives the atoms during its configured window.")
                    probe_plots.append(dict(frame=frame, y_label=y_label, title=title, value_unit=value_unit,
                                            explanation=f"{explanation} Uniform-path Jones propagation. {interaction}",
                                            math_title=None))
                with slots[index].container():
                    with st.container(border=True):
                        finite = plotted_signal[np.isfinite(plotted_signal)]
                        can_replay = transient is not None and finite.size > 1
                        heading = st.empty()
                        if not can_replay:
                            heading.markdown(f"**{title}**")
                        if not preview and not finite.size:
                            st.info(f"{title} is undefined for this input polarization or extinguished output.")
                            continue
                        small = not preview and finite.size and np.max(np.abs(finite)) < .01
                        fmt = ".2e" if small else ".6g"
                        figure = go.Figure(go.Scatter(
                            x=times, y=plotted_signal, mode="markers" if len(times) == 1 else "lines",
                            name=title, connectgaps=False,
                            hovertemplate=f"Time: %{{x:.6g}} s<br>{y_label}: %{{y:{fmt}}}<extra></extra>",
                        ))
                        figure.update_layout(
                            height=260, meta=title, showlegend=False, font_color="black",
                            margin=dict(l=8, r=8, t=8, b=8),
                            xaxis=dict(title="Time (s)", range=[0, t2], automargin=True),
                            yaxis=dict(title=y_label, rangemode="tozero", automargin=True,
                                       tickformat=".2e" if small else None),
                        )
                        for boundary in event_times:
                            figure.add_vline(x=boundary, line_dash="dash", line_width=1, line_color="#666")
                        if can_replay:
                            _add_probe_replay(figure, times, plotted_signal, title)
                        if preview:
                            figure.update_layout(template="plotly_white", autosize=True)
                            figure.update_traces(line_color="#0068c9")
                            live_charts[signal] = mount_live_probe_chart(figure), len(times)
                        else:
                            st.plotly_chart(figure, width="stretch", key=key(f"probe_chart_{label}_{signal}_result"))
                            st.empty()
        if preview:
            buttons(True)
            status.caption(f"Solving · {live.prefix[0][-1]:.6g} / {t2:g} s")
        else:
            buttons(False)
            if transient is None and live.prefix is not None:
                status.caption(f"{live.status.capitalize()} at {live.prefix[0][-1]:.6g} s")
            else:
                status.empty()
            with probe_controls:
                _section_controls(probe_plots, species=species, label=label,
                                  section_id="probe_signal", title="Probe signal")
    return draw


def _update_probes(views):
    if not views:
        return
    def preview():
        for draw in views.values():
            draw(preview=True)

    result = None
    if live.status not in ("paused", "stopped"):
        live.refresh_hz = st.session_state[refresh_key]
        # Keep transient UI messages outside the trajectory cache's replay context.
        ui = copy_context()
        result = _transient_result(lambda steps: ui.run(live.advance, steps, preview))
        live.finish()
    for draw in views.values():
        draw(result)


@st.fragment
def _render_section(label, section_id):
    # Fragment reruns also need to preserve widgets hidden by a collapsed
    # section; the navigation entry point only runs on full page reruns.
    if not _page_rendering:
        if live.status in ("running", "paused", "stopped", "ready") and live.prefix is not None:
            st.rerun()
        preserve_persistent_page_settings()
        if st.session_state.pop(key("refresh_shared_display"), False):
            # Shared display preferences affect both species' open views.
            st.rerun()
        refresh_settings_download()
    config = configs[label]
    species = dict(atom_name=config["atom_name"],
                   q_axis=st.session_state[key(f"zeeman_axis_{label}")],
                   zeeman_axis=st.session_state[key(f"zeeman_axis_{label}")],
                   moment_axis=st.session_state[key(f"moment_axis_{label}")])
    upper_F = ATOMS[config["atom_name"]]["I"] + .5
    Fs = [upper_F - 1, upper_F]
    manifold_labels = {"Fa": f"F = {Fs[-1]:g}", "Fb": f"F = {Fs[0]:g}"}
    titles = {"zeeman_populations": "Zeeman populations", "atomic_moments": "Atomic moments",
              "probe_signal": "Probe signal", "probe_scan": "Steady-state weak probe signal scanning"}
    section = st.expander(titles[section_id], expanded=section_id == "probe_signal",
                          key=key(f"{section_id}_open_{label}"), on_change="rerun")
    if not section.open:
        return
    with section:
        population_snapshot = st.session_state[key(f"probe_scan_population_snapshot_{label}")]
        ready = scan_ready if section_id == "probe_scan" else time_ready
        if section_id == "probe_scan" and population_snapshot == "End of pump":
            ready = ready and time_ready
        if not ready:
            if section_id == "probe_scan" and scan_ready:
                st.info("Press Apply to calculate the end-of-pump population snapshot for the current timing conditions.")
                _population_snapshot_control(label, label_visibility="visible")
            else:
                st.info("Press Apply to calculate the scan for the current conditions." if section_id == "probe_scan"
                        else "Press Apply to calculate these curves for the current conditions.")
            return
        plots = PROBE_PLOTS
        needs_transient = section_id in ("zeeman_populations", "atomic_moments")
        if (needs_transient or (section_id == "probe_scan" and population_snapshot == "End of pump")) and live.status in ("paused", "stopped"):
            st.info(f"The time evolution is {live.status}.")
            return
        if needs_transient:
            transient = _transient_result()
            physical_species, times = transient[label], transient["time_s"]
            species = _display_cached(physical_species, species["zeeman_axis"], species["moment_axis"])
        if section_id == "zeeman_populations":
            with st.container(horizontal=True, wrap=False, gap="small", vertical_alignment="center"):
                st.markdown("Axis", width="content")
                st.selectbox("Axis", ["z", "x", "y"], width=SECTION_CONTROL_WIDTH,
                             label_visibility="collapsed", key=key(f"zeeman_axis_{label}"))
                zeeman_controls = st.container(width="stretch", horizontal_alignment="right")
            zeeman_columns = st.columns(2, gap="small")
            zeeman_plots = []
            for name, F, column in zip(("Fa", "Fb"), reversed(Fs), zeeman_columns[:2]):
                with column:
                    _plot(zeeman_plot_frame(times, species, name), "Population", f"F = {F:g}",
                          species=species, label=label, plot_id=f"zeeman_{name}", value_unit="1",
                          section_plots=zeeman_plots, math_title=rf"F={F:g}",
                          explanation=rf"Individual Zeeman populations in $F={F:g}$ along the "
                          "selected quantization axis. Values are probabilities per total atom, "
                          "without renormalizing within the manifold.")
            with zeeman_controls:
                _section_controls(zeeman_plots, species=species, label=label,
                                  section_id="zeeman_populations", title="Zeeman populations")
        elif section_id == "atomic_moments":
            moments = species["moments"]
            moment_plots = []
            q = species["moment_axis"]
            u, v = {"x": ("y", "z"), "y": ("z", "x"), "z": ("x", "y")}[q]
            # Shared A/B display choices live only on the dynamics page.
            with st.container(horizontal=True, vertical_alignment="center", wrap=False, gap="xsmall"):
                st.markdown("Axis", width="content")
                st.selectbox("Axis", ["z", "x", "y"], width=SECTION_CONTROL_WIDTH, label_visibility="collapsed",
                             key=key(f"moment_axis_{label}"))
                st.space(20)
                with st.container(horizontal=True, width="stretch", gap="small"):
                    if label == "A":
                        for name in PLOTTED_MOMENTS:
                            option_key = key(f"moment_option_{name}")
                            st.session_state[option_key] = name in st.session_state[key("plotted_moments")]
                            expression = _moment_expression(name, q)
                            if name == "Hyperfine polarization":
                                caption = r"$\langle\mathbf S\cdot\mathbf I\rangle/\hbar^2$"
                            elif name == "Electron polarization":
                                caption = r"$2\langle S_q\rangle/\hbar$"
                            else:
                                caption = rf"$\langle {expression}\rangle$"
                            st.checkbox(caption, key=option_key, on_change=_store_plot_choice,
                                        args=("plotted_moments", name, option_key), width="content")
                moment_controls = st.container(width=120, horizontal_alignment="right")
            selected_moments = st.session_state[key("plotted_moments")]
            frame_explanation = (
                rf"The right-handed frame is $(\hat{{\mathbf u}},\hat{{\mathbf v}},\hat{{\mathbf q}})"
                rf"=(\hat{{\mathbf {u}}},\hat{{\mathbf {v}}},\hat{{\mathbf {q}}})$. "
            )
            plot_specs = {
                "Hyperfine polarization": ("hyperfine_polarization", "⟨S·I⟩/ℏ²", "Hyperfine polarization",
                    "Hyperfine polarization is the electron–nuclear spin correlation "
                    r"$\langle\mathbf S\cdot\mathbf I\rangle/\hbar^2"
                    r"=[\langle\mathbf F^2\rangle/\hbar^2-I(I+1)-3/4]/2$. "
                    r"It equals $(I/2)P(F_a)-[(I+1)/2]P(F_b)$, per total atom. "
                    "It is initially zero and independent of quantization axis."),
                "Electron polarization": ("electron_polarization", "2⟨S_q⟩/ℏ", "Electron polarization",
                    rf"Electron polarization is $2\langle S_q\rangle/\hbar$ along $q={q}$, including both ground "
                    "hyperfine manifolds. It ranges from −1 to +1."),
                **{f"F_{axis}": (f"orientation_{axis}", f"⟨F_{axis}⟩/ℏ", f"⟨F_{axis}⟩",
                    rf"Orientation $\langle F_{axis}\rangle/\hbar$ along the laboratory ${axis}$ axis, "
                    "including density-matrix coherences. ")
                   for axis in "xyz"},
                "Q_qq": ("alignment", f"⟨Q_{q}{q}⟩/ℏ²", f"⟨Q_{q}{q}⟩",
                    rf"Longitudinal alignment is $Q_{{{q}{q}}}=F_{q}^2-F(F+1)\hbar^2/3$. " + frame_explanation),
                "Q_uv": ("alignment_uv", f"⟨Q_{u}{v}⟩/ℏ²", f"⟨Q_{u}{v}⟩",
                    rf"Transverse mixed alignment is $Q_{{{u}{v}}}=(F_{u}F_{v}+F_{v}F_{u})/2$. " + frame_explanation),
                "Q_uu-Q_vv": ("alignment_uu_minus_vv", f"⟨Q_{u}{u} − Q_{v}{v}⟩/ℏ²", f"⟨Q_{u}{u} − Q_{v}{v}⟩",
                    rf"Transverse alignment difference is $Q_{{{u}{u}}}-Q_{{{v}{v}}}=F_{u}^2-F_{v}^2$. " + frame_explanation),
            }
            moment_columns = st.columns(2, gap="small")
            for index, choice in enumerate(selected_moments):
                with moment_columns[index % 2]:
                    observable, y_label, title, explanation = plot_specs[choice]
                    if choice in ("Hyperfine polarization", "Electron polarization"):
                        series = {y_label: moments[observable]}
                    else:
                        series = {manifold_labels[name]: moments[f"{observable}_{name}"]
                                  for name in ("Fa", "Fb")}
                        explanation += ("Moments are per total atom, without dividing by manifold population. "
                                        "Both hyperfine manifolds are always shown.")
                    expression = _moment_expression(choice, q)
                    _plot(series_frame(times, series, y_label), y_label, title,
                          species=species, label=label, plot_id=observable, value_unit="1",
                          explanation=explanation, section_plots=moment_plots,
                          show_legend=choice not in ("Hyperfine polarization", "Electron polarization"),
                          math_title=rf"\langle {expression}\rangle" if expression else None)
            with moment_controls:
                _section_controls(moment_plots, species=species, label=label,
                                  section_id="atomic_moments", title="Atomic moments")
        elif section_id == "probe_signal":
            if not _page_rendering and evolution is None:
                # A full run mounts controls for every open species before starting
                # the shared solve. Its buttons can interrupt the script mid-solve.
                st.rerun()
            probe_views[label] = _probe_view(label, species)
            if not _page_rendering:
                _update_probes({label: probe_views[label]})
        elif section_id == "probe_scan":
            # Give the controls the full section width so a longer slider
            # and the help label fit without squeezing the 30/70 plot split.
            with st.container(horizontal=True, wrap=False, gap="xsmall", vertical_alignment="center"):
                axis_control_label = st.container(
                    width="content", key=key(f"scan_axis_control_label_{label}")
                )
                scan_axis = st.selectbox(
                    "Scan Zeeman axis", SCAN_POPULATION_AXES, key=key(f"probe_scan_axis_{label}"),
                    width=SCAN_AXIS_WIDTH, label_visibility="collapsed",
                    help="Independent population basis. B direction follows the signed field (configured direction at zero). "
                         "Probe major/minor follow the input ellipse azimuth in a right-handed major/minor/k frame; "
                         "for circular input they are the azimuth reference axes.",
                )
                population_control_label = st.container(
                    width="content", key=key(f"scan_population_control_label_{label}")
                )
                population_snapshot = _population_snapshot_control(label)
                signal_menu = st.container(width="content")
                detuning_label = st.container(
                    width="content", key=key(f"scan_range_label_{label}")
                )
                detuning_slider = st.container(width=304, key=key(f"scan_detuning_{label}"))
                scan_controls = st.container(width="stretch", horizontal_alignment="right")
            scan_columns = [signal_menu, detuning_slider, detuning_label, scan_controls]
            with axis_control_label:
                st.caption("Axis", width="content")
            with population_control_label:
                st.caption("Population", width="content")
            population_column, signals_column = st.columns([3, 7], gap="medium")
            with scan_columns[0]:
                with st.container(horizontal=True, wrap=False, gap="small"):
                    for name in PLOTTED_SCAN_SIGNALS:
                        option_key = key(f"scan_option_{label}_{name}")
                        st.session_state[option_key] = name in st.session_state[key(f"plotted_scan_signals_{label}")]
                        st.checkbox(name, key=option_key, on_change=_store_plot_choice,
                                    args=(f"plotted_scan_signals_{label}", name, option_key))
            with scan_columns[1]:
                _scan_range_slider(label)
            with scan_columns[2]:
                st.caption("Scan\u00a0range\u00a0(MHz)")
            scan_plot_specs = {plot[3]: plot for plot in plots}
            selected_scan_signals = st.session_state[key(f"plotted_scan_signals_{label}")]
            lower = st.session_state[key(f"probe_scan_min_MHz_{label}")]
            upper = st.session_state[key(f"probe_scan_max_MHz_{label}")]
            scan_plots, scan_export = [], None
            try:
                with st.spinner("Converging the pump-on steady state and scanning the weak probe…"):
                    steady = _steady_cached(species_A, species_B, physical_beams, common)
                    spectrum = _spectrum_cached(steady[label], scan_probes[label], common,
                                                config["n2_coeffs"], lower, upper)
                with scan_columns[1]:
                    _scan_transition_ticks(label, spectrum["transition_centers_MHz"])
                direction = tuple(scan_axis_direction(scan_axis, common, scan_probes[label]))
                steady_view = _scan_display_cached(steady[label], scan_axis, direction)
                if population_snapshot == "End of pump":
                    population_view = _scan_display_cached(
                        _pump_turn_off_species(_transient_result(), label), scan_axis, direction,
                    )
                    population_state = "pump turn-off"
                    population_time_s = t1
                    population_file_prefix = "pump_turn_off"
                else:
                    population_view = steady_view
                    population_state = "pump-on steady state"
                    population_time_s = None
                    population_file_prefix = "steady_state"
                with population_column:
                    with st.container(horizontal=True, wrap=False, gap="xsmall", vertical_alignment="center"):
                        st.markdown('**Zeeman populations**', width="stretch")
                        st.download_button(
                            ":material/download:",
                            dataframe_to_csv_bytes(steady_density_matrix_export_dataframe(
                                population_view, label=label, population_state=population_state,
                                population_time_s=population_time_s,
                            )),
                            file_name=f"{population_file_prefix}_{label}_{species['atom_name']}_density_matrix.csv",
                            mime="text/csv; charset=utf-8", key=key(f"download_density_matrix_{label}"),
                            help="Download the entire displayed density matrix in the selected scan basis, "
                                 "with real/imaginary parts and basis metadata.",
                            on_click="ignore", width=40,
                        )
                    render_population_plot(
                        dict(population_view, population=population_view['population'][0]),
                        height=294, bar_width=1/1.3, framed=True,
                        compact_gap_px=29, key_prefix=key(f"scan_population_{label}"),
                        description_prefix="Pump turn-off" if population_snapshot == "End of pump" else "Steady-state",
                    )
                scan_export = probe_scan_export_dataframe(
                    spectrum, species=population_view, label=label, probe=scan_probes[label],
                    config=config, common=common, beams=beams, steady=steady,
                    selected_signals=selected_scan_signals,
                    population_state=population_state, population_time_s=population_time_s,
                )
                references = [dict(center=float(center), transition=f"F={Fg:g} → F′={Fe:g}")
                              for (Fg, Fe), center in spectrum["transition_centers_MHz"].items()
                              if lower <= center <= upper]
                for choice in selected_scan_signals:
                    signal, scale, y_label, title, value_unit, explanation = scan_plot_specs[choice]
                    frame = series_frame(spectrum["detuning_MHz"], {title: scale * spectrum[signal]}, y_label)
                    frame = frame.rename(columns={"Time (s)": "Detuning (MHz)"})
                    with signals_column:
                        _plot(frame, y_label, title, species=species, label=label,
                              plot_id=f"probe_scan_{signal}", value_unit=value_unit,
                              explanation=explanation, section_plots=scan_plots, show_legend=False,
                              x_label="Detuning (MHz)", x_domain=[lower, upper], show_switch=False,
                              reference_lines=references)
            except (ValueError, RuntimeError) as exc:
                st.error("Probe scan failed: " + str(exc))
            with scan_columns[3]:
                _section_controls(
                    scan_plots, species=species, label=label, section_id="probe_scan",
                    title="Steady-state weak probe signal scanning", export_frame=scan_export, horizontal=True,
                    help_text=rf"""
The atoms are independently converged to a **pump-on steady state** using the
same coherent master equation, including all configured pumps, magnetic
precession, light shifts, electron randomization, uniform relaxation and spin
exchange. The event windows do not set this steady state.
The **Population** selector beside the population axis can instead display
the transient density matrix at the exact pump turn-off time. This choice changes
the bars and their population/density-matrix exports, not the steady-state spectrum.

The probe is treated as weak and nonperturbing from the start of this independent
steady-state calculation, regardless of the sidebar's **Weak** checkbox or intensity.
Only the pumps and relaxation processes determine the atomic steady state; probe
absorption is evaluated afterward and never feeds back onto the atoms.

The weak probe scans the sidebar's **{scan_probes[label]['line']}** reference line,
using its direction, input polarization and path length. All allowed ground
and excited hyperfine transitions contribute. The fixed sidebar detuning and
its F→F′ reference do not limit this scan. Detuning is relative to the
**zero-pressure fine-structure D-line center**; Doppler/pressure broadening and
pressure shifts remain included. Dashed lines identify allowed transition
centers; hover for their F→F′ labels.

The range slider beside the signal checkboxes has its label on the left and two handles
for minimum and maximum detuning within
$\pm 10000\,\mathrm{{MHz}}$. They default to $-7000$ and $+7000\,\mathrm{{MHz}}$,
and must remain at least $10\,\mathrm{{MHz}}$ apart. There are 2001 scan samples.
Rotation is relative to the input azimuth, ellipticity is the output angle,
and absorption is $1-I_{{\mathrm{{out}}}}/I_{{\mathrm{{in}}}}$.

The signal checkboxes select optical rotation, ellipticity and absorption;
only optical rotation starts checked. The CSV contains the selected
signals in plotted units, the detuning origin,
probe/cell/pump configuration, steady-state convergence information and the
population bars in the left column. The population metadata identifies whether
those bars use the pump-on steady state or pump turn-off sample. Populations use
the independent scan axis and are probabilities per total atom, with a common scale for both manifolds.
Undefined optical angles remain empty. Scan limits are independent per species.
""",
                )


tabs = st.tabs([f"Alkali {label} · {configs[label]['atom_name']}" for label in labels])
# Reserve the established visual order, then mount both probe views before the
# shared solve so both species can follow and control the same trajectory.
sections = ("probe_scan", "probe_signal", "zeeman_populations", "atomic_moments")
locations = {(label, section): tab.container()
             for label, tab in zip(labels, tabs) for section in sections}
for label in labels:
    with locations[label, "probe_signal"]:
        _render_section(label, "probe_signal")
_update_probes(probe_views)
for label in labels:
    for section_id in ("probe_scan", "zeeman_populations", "atomic_moments"):
        with locations[label, section_id]:
            _render_section(label, section_id)
for label, tab in zip(labels, tabs):
    with tab:
        render_stability(label, configs[label], probes[label], common)
_page_rendering = False
st.session_state.pop(key("refresh_shared_display"), None)

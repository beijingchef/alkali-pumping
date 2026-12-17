"""On-demand probe-only scans, independent of transient playback."""
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from ..physics.orientation_stability import stability_scan
from .time_evolution_settings import key, perturbing_probe_beam


@st.fragment
def render_stability(label, config, probe, common):
    prefix = key(f"stability_{label}_")
    section = st.expander("Orientation stability · zero field", on_change="rerun",
                          key=key(f"stability_open_{label}"))
    if not section.open:
        return
    with section:
        st.caption("Single-species diagnostic with pumps off and a continuous linear probe. "
                   "Uses the current optical effects and density. Positive rates amplify small "
                   "orientation along the beam. Negative rates damp it.")
        beam = perturbing_probe_beam(label, probe)
        if beam is None or probe["ellipticity_deg"] != 0:
            st.info("Uncheck Weak, set positive probe intensity and choose linear polarization (0° ellipticity).")
            return
        center = probe["detuning_MHz"] - probe["selected_transition"]["detP"]
        intensity = probe["intensity"]
        st.caption(f"{config['atom_name']} {probe['line']} {probe['transition_label']} · "
                   f"center {center:g} MHz · input {intensity:g} µW/cm²")
        left, middle, right = st.columns(3)
        span = left.number_input("Detuning half-width (MHz)", min_value=.01, value=20., key=prefix+"span")
        count = middle.number_input("Frequency points", 3, 101, 9, step=2, key=prefix+"count")
        spread = right.number_input("Intensity variation (%)", 0, 100, 10, key=prefix+"spread")
        signature = (config, probe, common, span, count, spread)
        if st.button("Run stability scan", key=prefix+"run"):
            frequencies = np.linspace(center-span, center+span, count)
            intensities = np.unique(intensity * (1 + np.array([-spread, 0, spread])/100))
            try:
                with st.spinner("Solving the unoriented branch and its orientation modes…"):
                    rows = stability_scan(config, dict(beam, detuning_MHz=probe["detuning_MHz"]),
                                          common, frequencies, intensities)
            except (ValueError, np.linalg.LinAlgError) as exc:
                st.error(str(exc))
                return
            st.session_state[prefix+"results"] = signature, rows
        previous, rows = st.session_state.get(prefix+"results", (None, None))
        if previous != signature:
            return
        data = pd.DataFrame(rows, columns=["detuning_MHz", "intensity_uW_cm2", "growth_rate_s-1"])
        fig = go.Figure()
        for power, group in data.groupby("intensity_uW_cm2"):
            fig.add_scatter(x=group["detuning_MHz"], y=group["growth_rate_s-1"],
                            name=f"{power:g} µW/cm²", mode="lines+markers")
        fig.add_hline(y=0, line_dash="dash", line_color="gray")
        fig.update_layout(xaxis_title=f"Detuning from {probe['line']} {probe['transition_label']} (MHz)",
                          yaxis_title="Orientation growth rate (s⁻¹)", hovermode="x unified")
        st.plotly_chart(fig, width="stretch", key=prefix+"chart")
        data = data.assign(atom=config["atom_name"], density_cm3=config["density_cm3"],
                           line=probe["line"], transition=probe["transition_label"],
                           path_cm=probe["path_length_cm"], R_ER=config["R_ER"], R_u=config["R_u"],
                           **{k: common[k] for k in ("temperature_C", "n2_pressure_torr",
                                                    "probe_feedback", "hfs_interference")})
        st.download_button("Download stability CSV", data.to_csv(index=False),
                           f"orientation_stability_{label}.csv", "text/csv", key=prefix+"csv",
                           on_click="ignore")

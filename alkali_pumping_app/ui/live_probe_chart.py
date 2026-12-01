"""Update a mounted Plotly chart from Streamlit solver checkpoints."""

import json
from uuid import uuid4

import numpy as np
import streamlit as st
from plotly.offline import get_plotlyjs

from ..version import DISPLAY_VERSION


_RENDERER = """
export default function render({ data, parentElement }) {
  const chart = parentElement.querySelector(".probe-live-chart");
  const figure = JSON.parse(data.figure);
  let current = Plotly.newPlot(chart, figure.data, figure.layout,
                               {responsive: true, displaylogo: false});
  let closed = false;
  let latest;
  function update() {
    latest = window[data.channel];
    delete window[data.channel];
    if (!latest) return;
    const samples = latest;
    current = current.catch(console.error).then(() => {
      if (closed || samples !== latest) return;
      return Plotly.restyle(chart, {x: [samples.x], y: [samples.y],
                                    mode: samples.x.length === 1 ? "markers" : "lines"}, [0]);
    });
  }
  window.addEventListener(data.channel, update);
  update();
  return () => {
    closed = true;
    window.removeEventListener(data.channel, update);
    delete window[data.channel];
    current.finally(() => Plotly.purge(chart)).catch(console.error);
  };
}
"""


def mount_live_probe_chart(figure):
    component_key = f"_probe_live_chart_component_snapshot_{DISPLAY_VERSION}"
    if component_key not in st.session_state:
        # Load Plotly from the installed Python package for offline use.
        bundle = ("const Plotly = (() => {\n"
                  "const module = {exports: {}}; const exports = module.exports;\n"
                  + get_plotlyjs() + "\nreturn module.exports;\n})();\n")
        st.session_state[component_key] = st.components.v2.component(
            f"probe_live_chart_snapshot_{DISPLAY_VERSION.replace('.', '_')}",
            html='<div class="probe-live-chart"></div>',
            js=bundle + _RENDERER,
            isolate_styles=False,
        )
    channel = f"probe_live_{uuid4().hex}"
    component = st.session_state[component_key]
    component(key=channel, data={"figure": figure.to_json(), "channel": channel},
              width="stretch", height=260)
    return channel, st.empty()


def update_live_probe_chart(handle, times, signal):
    channel, slot = handle
    values = np.where(np.isfinite(signal), signal, None).tolist()
    # Streamlit can coalesce messages sent to this slot. Every update must be
    # independently renderable when earlier checkpoints are skipped.
    payload = json.dumps({"x": times.tolist(), "y": values}, separators=(",", ":"), allow_nan=False)
    slot.html('<div hidden></div><script>'
              f'window["{channel}"] = {payload}; '
              f'window.dispatchEvent(new Event("{channel}"));'
              '</script>', unsafe_allow_javascript=True)

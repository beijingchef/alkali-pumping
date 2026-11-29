"""Check shared response-plot resonance markers."""

import unittest
from unittest.mock import patch

import pandas as pd

from alkali_pumping_app.ui.hover_response_plot import render_hover_response_plot


class HoverResponsePlotTests(unittest.TestCase):
    def test_transition_markers_are_thick_and_dashed(self):
        resonances = pd.DataFrame([{
            "resonance_Hz": 42.0, "manifold": "Fa", "Transition": "m=0 to 1",
        }])
        with patch("alkali_pumping_app.ui.hover_response_plot.st.altair_chart") as chart_output:
            render_hover_response_plot(
                [40.0, 42.0],
                [{"name": "Fa amplitude", "values": [0.0, 1.0],
                  "color": "#1f77b4", "linestyle": "-"}],
                resonances, label="A", y_title="Response",
            )
        layers = chart_output.call_args.args[0].to_dict()["layer"]
        marker = next(layer["mark"] for layer in layers
                      if layer.get("mark", {}).get("type") == "rule"
                      and layer["mark"].get("strokeDash"))
        self.assertEqual(marker["strokeWidth"], 2.0)
        self.assertEqual(marker["strokeDash"], [7, 4])
        hover = next(layer for layer in layers
                     if layer.get("mark", {}).get("type") == "rule"
                     and layer["mark"].get("opacity") == 0)
        self.assertEqual(hover["mark"]["strokeWidth"], 4.0)
        self.assertEqual(
            {item["field"] for item in hover["encoding"]["tooltip"]},
            {"transition", "frequency_Hz"},
        )


if __name__ == "__main__":
    unittest.main()

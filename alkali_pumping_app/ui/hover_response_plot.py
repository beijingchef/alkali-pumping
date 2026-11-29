"""Interactive weak-RF response curves with coordinate hover."""

import altair as alt
import numpy as np
import streamlit as st

from .plot_style import style_altair_text


_DASH = {"-": [], "--": [7, 4], ":": [2, 3]}
_MANIFOLD_COLORS = {"Fa": "#1f77b4", "Fb": "#ff7f0e"}


def render_hover_response_plot(frequencies_hz, curves, resonances, *, label, y_title):
    """Plot the displayed samples and reveal exact curve coordinates nearby.

    Each curve has name, values, color, linestyle and optional alpha. Invisible
    point hit targets make hovering work close to a curve without changing the
    visible line style or the underlying samples.
    """
    frequencies = np.asarray(frequencies_hz, dtype=float)
    values = []
    names, colors, dashes, opacities = [], [], [], []
    for curve in curves:
        name = curve["name"]
        ordinates = np.asarray(curve["values"], dtype=float)
        if ordinates.shape != frequencies.shape:
            raise ValueError("Response curve length differs from the frequency sweep.")
        names.append(name)
        colors.append(curve["color"])
        dashes.append(_DASH[curve["linestyle"]])
        opacities.append(curve.get("alpha", 1.0))
        values.extend(
            {"Series": name, "frequency_Hz": float(x), "value": float(y)}
            for x, y in zip(frequencies, ordinates)
            if np.isfinite(x) and np.isfinite(y)
        )
    if not values:
        st.info("No finite response values are available in this sweep.")
        return

    x_title = f"RF-{label} frequency (Hz)"
    source = alt.Chart({"values": values}).encode(
        x=alt.X("frequency_Hz:Q", title=x_title,
                scale=alt.Scale(domain=[float(frequencies.min()), float(frequencies.max())])),
        y=alt.Y("value:Q", title=y_title, scale=alt.Scale(zero=True),
                axis=alt.Axis(format=".2g", gridOpacity=0.25)),
    )
    color = alt.Color(
        "Series:N", scale=alt.Scale(domain=names, range=colors),
        legend=alt.Legend(title=None, orient="top-right", direction="vertical", labelLimit=380),
    )
    lines = source.mark_line(strokeWidth=1.8, clip=True).encode(
        color=color,
        strokeDash=alt.StrokeDash(
            "Series:N", scale=alt.Scale(domain=names, range=dashes), legend=None,
        ),
        opacity=alt.Opacity(
            "Series:N", scale=alt.Scale(domain=names, range=opacities), legend=None,
        ),
        detail="Series:N",
    )
    hover = source.mark_circle(size=140, opacity=0).encode(
        tooltip=[
            alt.Tooltip("Series:N", title="Curve"),
            alt.Tooltip("frequency_Hz:Q", title=x_title, format=".8g"),
            alt.Tooltip("value:Q", title=y_title, format=".8g"),
        ],
    )
    zero = alt.Chart({"values": [{"zero": 0}]}).mark_rule(
        color="#777777", strokeWidth=0.8, opacity=0.45,
    ).encode(y="zero:Q")
    layers = [zero]
    if resonances is not None and not resonances.empty:
        markers = [
            {
                "frequency_Hz": float(row["resonance_Hz"]),
                "manifold": row["manifold"],
                "transition": row["Transition"],
            }
            for _, row in resonances.iterrows()
        ]
        marker_source = alt.Chart({"values": markers})
        layers.append(
            marker_source.mark_rule(
                strokeWidth=2.0, strokeDash=[7, 4], opacity=0.65,
            ).encode(
                x="frequency_Hz:Q",
                color=alt.Color(
                    "manifold:N", scale=alt.Scale(
                        domain=["Fa", "Fb"],
                        range=[_MANIFOLD_COLORS["Fa"], _MANIFOLD_COLORS["Fb"]],
                    ), legend=None,
                ),
            )
        )
        layers.append(
            marker_source.mark_rule(strokeWidth=4.0, opacity=0).encode(
                x="frequency_Hz:Q",
                tooltip=["transition:N", alt.Tooltip("frequency_Hz:Q", format=".8g")],
            )
        )
    chart = alt.layer(*layers, lines, hover).resolve_scale(color="independent")
    chart = style_altair_text(chart.properties(
        height=400, description="Weak-RF response; hover near a curve for coordinates",
    ))
    st.altair_chart(chart, width="stretch")

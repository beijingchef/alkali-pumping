"""Measure repeatable local Streamlit AppTest runs without changing app code."""

import json
from pathlib import Path
import platform
from statistics import median
import sys
from time import perf_counter

import numpy
import scipy
import streamlit
from streamlit.testing.v1 import AppTest


ROOT = Path(__file__).resolve().parents[1]
PAGES = {
    "ACC Magnetometer": "alkali_pumping_app/pages/ACC-Magnetometer.py",
    "Time evolution": "alkali_pumping_app/pages/time_evolution.py",
}


def timed(action):
    start = perf_counter()
    action()
    return round(perf_counter() - start, 3)


def check(app):
    if app.exception or app.error:
        raise RuntimeError(f"AppTest reported an error: {app.exception} {app.error}")


def main():
    app = AppTest.from_file(str(ROOT / "alkali_pumping.py"), default_timeout=180)
    rows = []

    def measure(name, action, repeats=1):
        times = []
        for _ in range(repeats):
            times.append(timed(action))
            check(app)
        row = {"scenario": name, "seconds": times, "median_seconds": median(times)}
        rows.append(row)
        print(json.dumps(row), flush=True)

    measure("Atomic properties first run", app.run)
    measure("Atomic properties unchanged rerun", app.run, repeats=3)
    measure("ACC first visit", lambda: app.switch_page(PAGES["ACC Magnetometer"]).run())
    measure("ACC unchanged rerun", app.run, repeats=3)
    path = next(widget for widget in app.number_input if widget.key.endswith("probe_path_length_cm_A"))
    measure("ACC weak-probe path change", lambda: path.set_value(1.1).run())
    measure("Time evolution first visit", lambda: app.switch_page(PAGES["Time evolution"]).run())
    measure("Time evolution unchanged rerun", app.run, repeats=3)
    measure("Time evolution probe detuning change",
            lambda: app.number_input(key="te_probe_det_rel_A").set_value(-2100.0).run())
    measure("Time evolution pump intensity change",
            lambda: app.number_input(key="te_intensity_A1").set_value(11.0).run())

    report = {
        "method": "Streamlit AppTest in one Python process; first visit, three unchanged reruns per page, and selected control changes",
        "environment": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "numpy": numpy.__version__,
            "scipy": scipy.__version__,
            "streamlit": streamlit.__version__,
        },
        "results": rows,
    }
    output = ROOT / "experiments" / "performance_baseline_2026-11-30.json"
    output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"REPORT {output}", flush=True)


if __name__ == "__main__":
    main()

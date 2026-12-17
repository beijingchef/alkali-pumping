"""Exercise the real dynamics page, slider bounds, and page-state isolation."""

import base64
from contextlib import ExitStack
import json
from pathlib import Path
import re
import unittest
from unittest.mock import patch

from streamlit.proto.WidgetStates_pb2 import WidgetState
from streamlit.testing.v1 import AppTest
from streamlit.testing.v1 import element_tree


ROOT = Path(__file__).resolve().parents[1]
PAGE = "alkali_pumping_app/pages/time_evolution.py"


def chart_count(section):
    return len(section.get("vega_lite_chart")) + len(section.get("plotly_chart"))


class TimeEvolutionUiTests(unittest.TestCase):
    def setUp(self):
        # AppTest currently serializes only Widget nodes. Stateful expanders
        # are Block nodes, so their bool values are omitted from reruns and
        # reset to collapsed. Submit their real registered state as a browser
        # does; do not force sections open or bypass the app's render gates.
        original_get_widget_state = element_tree.get_widget_state

        def widget_state_with_expanders(node):
            state = original_get_widget_state(node)
            if state is None and isinstance(node, element_tree.Expander) and node.proto.id:
                return WidgetState(
                    id=node.proto.id,
                    bool_value=node.root._runner.session_state[node.proto.id],
                )
            return state

        adapter = patch.object(element_tree, "get_widget_state", side_effect=widget_state_with_expanders)
        adapter.start()
        self.addCleanup(adapter.stop)

    def set_moments(self, app, choices):
        from alkali_pumping_app.ui.time_evolution_conditions import PLOTTED_MOMENTS
        for name in PLOTTED_MOMENTS:
            app.checkbox(key=f"te_moment_option_{name}").set_value(name in choices)
        return app.run()

    def app(self, *, open_moments=True, open_zeeman=True):
        app = AppTest.from_file(str(ROOT / "alkali_pumping.py"), default_timeout=60).run()
        self.assertFalse(app.exception)
        with patch("alkali_pumping_app.physics.system_model._evaluate_system_responses",
                   side_effect=AssertionError("Time evolution must not run RF")):
            app.switch_page(PAGE).run()
        self.assertFalse(app.exception)
        if open_moments or open_zeeman:
            app.session_state["te_atomic_moments_open_A"] = open_moments
            app.session_state["te_zeeman_populations_open_A"] = open_zeeman
            app.run()
            self.assertFalse(app.exception)
        return app

    def test_pause_continue_stop_during_live_probe_solve(self):
        import streamlit as st
        from streamlit.proto.WidgetStates_pb2 import WidgetStates
        from streamlit.runtime.scriptrunner import get_script_run_ctx
        from streamlit.runtime.scriptrunner_utils.script_requests import RerunData
        from alkali_pumping_app.ui.live_probe import LiveProbe

        app = self.app(open_moments=False, open_zeeman=False)
        advance = LiveProbe.advance
        checkpoints = []
        def press_during_solve(trace, steps, render):
            def render_and_click():
                render()
                t = trace.prefix[0][-1]
                if t <= (checkpoints[-1][0] if checkpoints else 0):
                    return
                key = "te_trace_stop_A_active" if checkpoints else "te_trace_toggle_A_active"
                ctx = get_script_run_ctx()
                states = WidgetStates(widgets=ctx.session_state.get_widget_states())
                widget_id = ctx.session_state._state._get_widget_id(key)
                button = next((widget for widget in states.widgets if widget.id == widget_id), None)
                if button is None:
                    button = states.widgets.add(id=widget_id)
                button.trigger_value = True
                checkpoints.append((t, trace.steps))
                ctx.script_requests.request_rerun(RerunData(
                    widget_states=states, page_script_hash=ctx.page_script_hash))
                st.empty()
            return advance(trace, steps, render_and_click)

        with patch.object(LiveProbe, "advance", press_during_solve):
            app.number_input(key="te_gamma_ER_A").set_value(137.314).run()
            self.assertFalse(app.exception)
            trace = app.session_state["te_live_probe"]
            self.assertEqual(trace.status, "paused")
            self.assertGreater(len(trace.signals["A"]["rotation_rad"]), 1)
            app.number_input(key="te_probe_refresh_hz_A").set_value(30.).run()
            self.assertEqual(trace.status, "paused")
            app.button(key="te_trace_toggle_A_paused").click().run()
        self.assertFalse(app.exception)
        self.assertEqual(trace.status, "stopped")
        self.assertIsNone(trace.steps)
        self.assertGreater(checkpoints[1][0], checkpoints[0][0])
        self.assertIs(checkpoints[0][1], checkpoints[1][1])
        self.assertEqual(trace.refresh_interval(), 1 / 30)
        self.assertEqual(len(trace.signals["A"]["rotation_rad"]), len(trace.prefix[0]))
        stopped_chart = json.loads(app.get("plotly_chart")[0].proto.spec)
        self.assertNotIn("updatemenus", stopped_chart["layout"])
        app.button(key="te_trace_toggle_A_stopped").click().run()
        self.assertFalse(app.exception)
        self.assertEqual(app.session_state["te_live_probe"].status, "complete")
        self.assertTrue(app.button(key="te_trace_stop_A_complete").disabled)

    def test_page_renders_required_plots_and_two_sliders(self):
        app = self.app(open_moments=False, open_zeeman=False)
        self.assertNotIn("Time evolution", [heading.value for heading in app.main.title])
        for title in ("Zeeman populations", "Atomic moments", "Steady-state weak probe signal scanning"):
            section = next(item for item in app.expander if item.label == title)
            self.assertFalse(section.proto.expanded)
            self.assertFalse(section.get("vega_lite_chart"))
            self.assertFalse(section.get("download_button"))
        self.assertEqual(len(app.get("plotly_chart")), 1)
        figure = json.loads(app.get("plotly_chart")[0].proto.spec)
        menu = figure["layout"]["updatemenus"][0]
        self.assertEqual((menu["x"], menu["xanchor"]), (1, "right"))
        self.assertEqual(menu["y"], figure["layout"]["annotations"][0]["y"])
        self.assertEqual(figure["layout"]["annotations"][0]["font"]["size"], 16)
        buttons = menu["buttons"]
        self.assertEqual(app.number_input(key="te_probe_refresh_hz_A").value, 4.)
        self.assertEqual([button["label"] for button in buttons], ["Play", "Pause", "Replay"])
        self.assertEqual(buttons[1]["args"][0], [None])
        self.assertGreater(len(figure["frames"]), 1)
        self.assertEqual(figure["frames"][-1]["data"][0]["x"], figure["data"][0]["x"])
        self.assertEqual(figure["frames"][-1]["data"][0]["y"], figure["data"][0]["y"])
        self.assertEqual(len(app.main.get("download_button")), 1)
        self.assertEqual(app.session_state["te_plotted_moments"], ["Hyperfine polarization", "F_z"])
        self.assertFalse(app.checkbox(key="te_probe_option_A_Absorption").value)
        self.assertTrue(app.checkbox(key="te_probe_option_A_Optical rotation").value)
        self.assertFalse(app.checkbox(key="te_probe_option_A_Ellipticity").value)
        app.session_state["te_atomic_moments_open_A"] = True
        app.session_state["te_zeeman_populations_open_A"] = True
        app.run()
        self.assertFalse(app.exception)
        self.assertEqual(app.number_input(key="te_gamma_u_A").value, 1.)
        self.assertEqual(app.number_input(key="te_gamma_u_B").value, 1.)
        relaxation_keys = [widget.key for widget in app.sidebar.number_input
                           if widget.key.startswith(("te_gamma_ER_", "te_gamma_u_"))]
        self.assertEqual(relaxation_keys, ["te_gamma_ER_A", "te_gamma_ER_B", "te_gamma_u_A", "te_gamma_u_B"])
        self.assertEqual(len(app.slider), 0)
        self.assertEqual(len(app.sidebar.slider), 0)
        self.assertEqual(len(app.main.slider), 0)
        self.assertIn("Steady-state weak probe signal scanning", [expander.label for expander in app.expander])
        self.assertNotIn("Event Sequence", [header.value for header in app.sidebar.header])
        self.assertNotIn("Display", [header.value for header in app.sidebar.header])
        self.assertFalse(any(widget.label == "Only show allowed hyperfine transitions" for widget in app.checkbox))
        self.assertTrue(app.checkbox(key="te_probe_weak_A").value)
        self.assertEqual(app.number_input(key="te_probe_intensity_A").value, 1.0)
        self.assertEqual(app.number_input(key="te_field_start_s").value, 0.)
        self.assertEqual(app.number_input(key="te_field_duration_s").value, 4.)
        self.assertEqual(app.number_input(key="te_field_start_s").label, "Field start time (s)")
        self.assertEqual(app.number_input(key="te_field_duration_s").label, "Field duration (s)")
        field_timing_columns = [column for column in app.sidebar.get("column")
                                if any(widget.key in ("te_field_start_s", "te_field_duration_s")
                                       for widget in column.number_input)]
        self.assertEqual([[widget.key for widget in column.number_input]
                          for column in field_timing_columns],
                         [["te_field_start_s"], ["te_field_duration_s"]])
        probe_spectral_columns = [
            column for column in app.sidebar.get("column")
            if any(widget.key in ("te_probe_line_A", "te_probe_transition_A", "te_probe_det_rel_A")
                   for widget in [*column.selectbox, *column.number_input])
        ]
        self.assertEqual(
            [[widget.key for widget in [*column.selectbox, *column.number_input]]
             for column in probe_spectral_columns],
            [["te_probe_line_A"], ["te_probe_transition_A"], ["te_probe_det_rel_A"]],
        )
        self.assertTrue(all(abs(column.proto.weight - 1 / 3) < 1e-6
                            for column in probe_spectral_columns))
        slider_columns = [column for column in app.sidebar.get("column") if len(column.slider)]
        self.assertEqual(slider_columns, [])
        self.assertEqual(app.number_input(key="_time_widget_te_t2_s").label, "Total time (s)")
        self.assertEqual(app.number_input(key="_time_widget_te_probe_start_s").label, "Probe start (s)")
        self.assertEqual(app.number_input(key="_time_widget_te_probe_duration_s").label, "Probe duration (s)")
        for label in ("A", "B"):
            for number in (1, 2, 3):
                start_key, duration_key = f"te_pump_start_s_{label}{number}", f"te_pump_duration_s_{label}{number}"
                columns = [column for column in app.sidebar.get("column")
                           if any(widget.key == start_key for widget in column.number_input)]
                self.assertEqual(len(columns), 1)
                keys = [widget.key for widget in columns[0].number_input]
                self.assertEqual(keys[keys.index(start_key) + 1], duration_key)
        self.assertEqual(chart_count(app), 5)
        section_downloads = [button for button in app.main.get("download_button")
                             if "te_download_section_" in button.proto.id]
        self.assertEqual(len(section_downloads), 3)
        self.assertTrue(all(button.proto.ignore_rerun for button in section_downloads))
        self.assertTrue(all(button.proto.label == ":material/download:" for button in section_downloads))
        self.assertEqual(len(app.main.get("popover")), 3)
        self.assertEqual(len(app.get("popover")), 4)
        self.assertEqual(len(app.main.caption), 0)
        for chart in app.get("vega_lite_chart"):
            spec = json.loads(chart.proto.spec)
            self.assertEqual(spec["height"], 260)
            legend = spec["layer"][0]["encoding"]["color"]["legend"]
            if spec["description"] in ("Optical rotation", "Ellipticity", "Absorption",
                                       "Hyperfine polarization", "Electron polarization"):
                self.assertIsNone(legend)
            else:
                self.assertEqual(legend["orient"], "top-right")
            if spec["description"] == "Absorption":
                encoding = spec["layer"][0]["encoding"]
                self.assertEqual(encoding["y"]["axis"]["format"], ".2e")
                self.assertEqual(encoding["tooltip"][-1]["format"], ".2e")
        titles = [json.loads(chart.proto.spec)["description"] for chart in app.get("vega_lite_chart")]
        self.assertNotIn("Total population in Fa and Fb", titles)
        self.assertNotIn("Hyperfine populations", [expander.label for expander in app.expander])
        self.assertIn("Hyperfine polarization", titles)
        self.assertNotIn("Electron polarization", titles)
        self.assertIn("⟨F_z⟩", titles)
        self.assertNotIn("⟨Q_zz⟩", titles)
        self.assertIn("F = 2", titles)
        self.assertIn("F = 1", titles)
        self.assertNotIn("Ellipticity", titles)
        self.assertNotIn("Absorption", titles)
        self.assertNotIn("Transmission", titles)
        self.assertFalse(any(key.startswith("rf_") for key in [widget.key for widget in app.selectbox]))

    def test_probe_scan_opens_on_demand_and_retains_limits_when_closed(self):
        from alkali_pumping_app.ui import exports

        app = self.app()
        app.session_state["te_probe_scan_open_A"] = True
        app.run()
        self.assertFalse(app.exception)
        self.assertEqual(chart_count(app), 8)
        scan = next(section for section in app.expander if section.label == 'Steady-state weak probe signal scanning')
        scan_columns = scan.get('column')
        self.assertAlmostEqual(scan_columns[0].proto.weight, .3)
        self.assertAlmostEqual(scan_columns[1].proto.weight, .7)
        self.assertTrue(any('**Zeeman populations**' == item.value for item in scan.markdown))
        self.assertEqual(len(scan_columns[0].get('vega_lite_chart')), 2)
        for chart in scan_columns[0].get('vega_lite_chart'):
            spec = json.loads(chart.proto.spec)
            self.assertEqual(spec['height'], 147)
            self.assertEqual(spec['padding'], {'left': 0, 'right': 0, 'top': 0, 'bottom': 0})
            self.assertEqual(spec['mark']['orient'], 'vertical')
            self.assertEqual(spec['encoding']['y2']['datum'], 0)
            self.assertTrue(spec['encoding']['y']['title'].startswith('F='))
            self.assertFalse(spec['encoding']['x']['axis']['grid'])
            self.assertFalse(spec['encoding']['y']['axis']['grid'])
        snapshot = app.selectbox(key="te_probe_scan_population_snapshot_A")
        self.assertEqual(snapshot.label, "Population")
        self.assertEqual(snapshot.options, ["steady state", "end of pump"])
        self.assertEqual(snapshot.value, "Steady state")
        with patch.object(exports, 'dataframe_to_csv_bytes', wraps=exports.dataframe_to_csv_bytes) as export:
            snapshot.select("end of pump").run()
        self.assertFalse(app.exception)
        scan = next(section for section in app.expander if section.label == 'Steady-state weak probe signal scanning')
        descriptions = [json.loads(chart.proto.spec)['description']
                        for chart in scan.get('column')[0].get('vega_lite_chart')]
        self.assertTrue(all(description.startswith("Pump turn-off populations") for description in descriptions))
        frames = [call.args[0] for call in export.call_args_list]
        scan_frame = next(frame for frame in frames if 'detuning_MHz' in frame)
        matrix_frame = next(frame for frame in frames if 'rho_real' in frame)
        self.assertEqual(set(scan_frame.population_state), {'pump turn-off'})
        self.assertEqual(set(matrix_frame.population_state), {'pump turn-off'})
        self.assertEqual(set(scan_frame.population_time_s), {1.})
        self.assertEqual(set(matrix_frame.population_time_s), {1.})
        self.assertEqual(len(app.main.slider), 1)
        self.assertEqual(app.slider(key="_scan_widget_te_probe_scan_range_MHz_A").value,
                         (-7000., 7000.))
        app.slider(key="_scan_widget_te_probe_scan_range_MHz_A").set_value((-5000., 7000.)).run()
        app.session_state["te_probe_scan_open_A"] = False
        app.run()
        self.assertFalse(app.exception)
        self.assertEqual(chart_count(app), 5)
        self.assertEqual(len(app.main.slider), 0)
        self.assertEqual(app.session_state["te_probe_scan_min_MHz_A"], -5000.)
        app.session_state["te_probe_scan_open_A"] = True
        app.run()
        self.assertFalse(app.exception)
        self.assertEqual(app.slider(key="_scan_widget_te_probe_scan_range_MHz_A").value,
                         (-5000., 7000.))
        self.assertEqual(app.selectbox(key="te_probe_scan_population_snapshot_A").value,
                         "End of pump")

    def test_spherical_field_controls_share_a_row_and_persist_independently(self):
        app=AppTest.from_file(str(ROOT/'alkali_pumping.py'),default_timeout=60).run()
        app.switch_page('alkali_pumping_app/pages/ACC-Magnetometer.py').run()
        self.assertFalse(app.exception)
        for prefix in ('','te_'):
            if prefix:
                app.switch_page(PAGE).run()
            keys=[prefix+name for name in ('static_field_theta_deg','static_field_phi_deg','static_field_nT')]
            field_columns=[column for column in app.sidebar.get('column')
                           if any(widget.key in keys for widget in column.number_input)]
            self.assertEqual(len(field_columns),3)
            self.assertEqual([[widget.key for widget in column.number_input] for column in field_columns],[[k] for k in keys])
            self.assertTrue(all(abs(column.proto.weight-1/3)<1e-6 for column in field_columns))
            for name in keys[:2]:
                self.assertEqual(app.number_input(key=name).proto.step,1.)
            app.number_input(key=keys[0]).set_value(37 if prefix else 53).run()
            app.number_input(key=keys[1]).set_value(123 if prefix else 127).run()
            self.assertFalse(app.exception)
        app.switch_page('alkali_pumping_app/pages/ACC-Magnetometer.py').run()
        self.assertEqual(app.number_input(key='static_field_theta_deg').value,53)
        app.switch_page(PAGE).run()
        self.assertEqual(app.number_input(key='te_static_field_theta_deg').value,37)
        self.assertEqual(app.number_input(key='te_static_field_phi_deg').value,123)
        app.number_input(key='te_field_start_s').set_value(.5).run()
        self.assertFalse(app.exception)
        self.assertEqual(app.number_input(key='te_field_duration_s').value,3.5)
        app.switch_page('alkali_pumping_app/pages/ACC-Magnetometer.py').run()
        app.switch_page(PAGE).run()
        self.assertEqual(app.number_input(key='te_field_start_s').value,.5)
        self.assertFalse(app.exception)

    def test_scan_checkboxes_filter_plots_and_csv_without_resolving_the_atoms(self):
        from alkali_pumping_app.ui import exports
        app = self.app(open_moments=False, open_zeeman=False)
        app.session_state['te_probe_signal_open_A'] = False
        app.session_state['te_probe_scan_open_A'] = True
        with patch.object(exports, 'dataframe_to_csv_bytes', wraps=exports.dataframe_to_csv_bytes) as export:
            app.run()
        self.assertFalse(app.exception)
        frame = export.call_args.args[0]
        self.assertEqual(list(frame)[:2], ['detuning_MHz', 'rotation_mrad'])
        self.assertNotIn('absorption_1_minus_Iout_over_Iin', frame)
        self.assertNotIn('ellipticity_mrad', frame)
        self.assertTrue(app.checkbox(key='te_scan_option_A_Optical rotation').value)
        self.assertFalse(app.checkbox(key='te_scan_option_A_Absorption').value)
        self.assertFalse(app.checkbox(key='te_scan_option_A_Ellipticity').value)
        with patch('alkali_pumping_app.physics.probe_scan.pump_on_steady_state',
                   side_effect=AssertionError('Display changes must reuse the steady state')):
            app.checkbox(key='te_scan_option_A_Optical rotation').uncheck().run()
            app.checkbox(key='te_scan_option_A_Ellipticity').check().run()
        self.assertFalse(app.exception)
        self.assertEqual(app.session_state['te_plotted_scan_signals_A'], ['Ellipticity'])
        self.assertEqual(app.session_state['te_plotted_scan_signals_B'], ['Optical rotation'])
        scan = next(section for section in app.expander if section.label == 'Steady-state weak probe signal scanning')
        self.assertEqual([json.loads(chart.proto.spec)['description'] for chart in scan.get('column')[1].get('vega_lite_chart')],
                         ['Ellipticity'])
        app.checkbox(key='te_scan_option_A_Absorption').uncheck().run()
        with patch.object(exports, 'dataframe_to_csv_bytes', wraps=exports.dataframe_to_csv_bytes) as export:
            app.checkbox(key='te_scan_option_A_Ellipticity').uncheck().run()
        self.assertFalse(app.exception)
        self.assertEqual(chart_count(app), 2)
        self.assertFalse(app.main.get('download_button')[0].proto.disabled)
        frame = export.call_args.args[0]
        self.assertTrue(any(name.startswith('population_F') for name in frame))
        self.assertFalse({'rotation_mrad', 'ellipticity_mrad', 'absorption_1_minus_Iout_over_Iin'} & set(frame))
        app.switch_page('alkali_pumping_app/pages/atomic_properties.py').run()
        app.switch_page(PAGE).run()
        self.assertFalse(app.exception)
        self.assertEqual(app.session_state['te_plotted_scan_signals_A'], [])
        self.assertFalse(app.checkbox(key='te_scan_option_A_Optical rotation').value)

    def test_nonweak_fixed_probe_affects_transient_but_never_scan_steady_state(self):
        from alkali_pumping_app.physics import probe_scan, time_evolution
        from alkali_pumping_app.ui import time_evolution_cache as cache

        app = self.app(open_moments=False, open_zeeman=False)
        app.session_state['te_probe_signal_open_A'] = False
        app.run()
        app.checkbox(key='te_probe_weak_A').uncheck().run()
        app.number_input(key='te_probe_intensity_A').set_value(12.5).run()
        self.assertFalse(app.exception)
        cache._small_evolution.clear()
        cache._large_evolution.clear()
        cache._steady_state.clear()
        app.session_state['te_zeeman_populations_open_A'] = True
        app.session_state['te_probe_scan_open_A'] = True
        with patch.object(time_evolution, 'compute_density_evolution',
                          wraps=time_evolution.compute_density_evolution) as evolve, \
             patch.object(probe_scan, 'pump_on_steady_state',
                          wraps=probe_scan.pump_on_steady_state) as steady:
            app.run()
        self.assertFalse(app.exception)
        self.assertEqual(evolve.call_count, 1)
        transient_beams = evolve.call_args.args[2]
        physical_probe = next(beam for beam in transient_beams if beam['name'] == 'ProbeA')
        self.assertTrue(physical_probe['continuous'])
        self.assertEqual(physical_probe['intensity'], 12.5)
        self.assertEqual(steady.call_count, 1)
        scan_beams = steady.call_args.args[2]
        self.assertFalse(any(beam['name'].startswith('Probe') for beam in scan_beams))

    def test_section_toggles_are_fragment_local_and_reuse_calculations(self):
        import streamlit as st
        from tests.streamlit_fragments import FragmentSession
        with FragmentSession() as session:
            app = self.app()
            app.selectbox(key='te_atom_B_name').select('Rb85').run()
            sections = ('zeeman_populations', 'atomic_moments', 'probe_signal', 'probe_scan')
            for label in ('A', 'B'):
                for section in sections:
                    app.session_state[f'te_{section}_open_{label}'] = True
            app.run()
            self.assertFalse(app.exception)
            self.assertEqual(chart_count(app), 16)
            with ExitStack() as stack:
                for target in ('alkali_pumping_app.ui.time_evolution_settings.render_sidebar',
                               'alkali_pumping_app.physics.time_evolution.compute_density_evolution',
                               'alkali_pumping_app.physics.probe_scan.pump_on_steady_state'):
                    stack.enter_context(patch(target, side_effect=AssertionError('Unrelated page/solver reran')))
                for label in ('A', 'B'):
                    for section in sections:
                        widget_key = f'te_{section}_open_{label}'
                        count = 3 if section == 'probe_scan' else 1 if section == 'probe_signal' else 2
                        app.session_state[widget_key] = False
                        renderer = "plotly_chart" if section == "probe_signal" else "altair_chart"
                        with patch.object(st, renderer, wraps=getattr(st, renderer)) as render:
                            session.run(app, widget_key)
                        self.assertFalse(app.exception)
                        self.assertEqual(render.call_count, 0)
                        self.assertEqual(chart_count(app), 16-count)
                        app.session_state[widget_key] = True
                        with patch.object(st, renderer, wraps=getattr(st, renderer)) as render:
                            session.run(app, widget_key)
                        self.assertFalse(app.exception)
                        self.assertEqual(render.call_count, count)
                        self.assertEqual(chart_count(app), 16)

    def test_fragment_edits_keep_hidden_axes_save_and_dependent_views_current(self):
        from alkali_pumping_app.ui import downloads
        from tests.streamlit_fragments import FragmentSession
        with FragmentSession() as session:
            app = self.app()
            app.selectbox(key='te_atom_B_name').select('Rb85').run()
            app.session_state['te_atomic_moments_open_B'] = True
            app.session_state['te_probe_scan_open_A'] = True
            app.run()
            # The transient Zeeman axis no longer changes the scan populations.
            app.selectbox(key='te_zeeman_axis_A').select('x')
            session.run(app, 'te_zeeman_axis_A')
            self.assertFalse(app.exception)
            scan = next(x for x in app.main.tabs[0].expander if x.label == 'Steady-state weak probe signal scanning')
            self.assertEqual(json.loads(scan.get('vega_lite_chart')[1].proto.spec)['encoding']['x']['axis']['title'], 'm along z')
            # Shared moment selections must update B as well as A.
            app.checkbox(key='te_moment_option_F_y').check()
            session.run(app, 'te_moment_option_F_y')
            self.assertFalse(app.exception)
            for tab in app.main.tabs:
                moment = next(x for x in tab.expander if x.label == 'Atomic moments')
                self.assertIn('⟨F_y⟩', [json.loads(c.proto.spec)['description'] for c in moment.get('vega_lite_chart')])
            app.selectbox(key='te_moment_axis_A').select('y')
            session.run(app, 'te_moment_axis_A')
            app.session_state['te_atomic_moments_open_A'] = False
            session.run(app, 'te_atomic_moments_open_A')
            app.session_state['te_atomic_moments_open_A'] = True
            session.run(app, 'te_atomic_moments_open_A')
            self.assertFalse(app.exception)
            self.assertEqual(app.selectbox(key='te_moment_axis_A').value, 'y')
            # Browser-only Save must get the committed display choice even
            # though its sidebar button was not rerendered.
            app.checkbox(key='te_scan_option_A_Ellipticity').check()
            with patch.object(downloads.st, 'html', wraps=downloads.st.html) as html:
                session.run(app, 'te_scan_option_A_Ellipticity')
            self.assertFalse(app.exception)
            updates = [c.args[0] for c in html.call_args_list if c.args and 'button.dataset.settingsSnapshot =' in str(c.args[0])]
            self.assertEqual(len(updates), 1)
            encoded = re.search(r'button.dataset.settingsSnapshot = "([^"]+)"', updates[0]).group(1)
            saved = json.loads(base64.b64decode(encoded))['settings']
            self.assertEqual(saved['plotted_scan_signals_A'], ['Optical rotation', 'Ellipticity'])
            self.assertEqual(saved['moment_axis_A'], 'y')
            self.assertEqual(saved['zeeman_axis_A'], 'x')
            app.switch_page('alkali_pumping_app/pages/atomic_properties.py').run()
            app.switch_page(PAGE).run()
            self.assertFalse(app.exception)
            self.assertTrue(app.session_state['te_atomic_moments_open_A'])
            self.assertTrue(app.checkbox(key='te_scan_option_A_Ellipticity').value)
            self.assertEqual(app.selectbox(key='te_moment_axis_A').value, 'y')

    def test_fragment_open_defers_new_physics_and_respects_pending_apply(self):
        from alkali_pumping_app.physics import time_evolution as physics
        from tests.streamlit_fragments import FragmentSession
        with FragmentSession() as session:
            app = self.app(open_moments=False, open_zeeman=False)
            app.session_state['te_probe_signal_open_A'] = False
            session.run(app, 'te_probe_signal_open_A')
            with patch.object(physics, 'compute_density_evolution', side_effect=AssertionError('Closed sections integrated')):
                app.number_input(key='te_gamma_ER_A').set_value(137.9).run()
            self.assertFalse(app.exception)
            app.session_state['te_zeeman_populations_open_A'] = True
            with patch.object(physics, 'compute_density_evolution', wraps=physics.compute_density_evolution) as integrate:
                session.run(app, 'te_zeeman_populations_open_A')
            self.assertFalse(app.exception)
            self.assertEqual(integrate.call_count, 1)
            app.session_state['te_atomic_moments_open_A'] = True
            with patch.object(physics, 'compute_density_evolution', side_effect=AssertionError('Shared trajectory integrated twice')):
                session.run(app, 'te_atomic_moments_open_A')
            self.assertFalse(app.exception)
            app.checkbox(key='te_auto_update').uncheck().run()
            with patch.object(physics, 'compute_density_evolution', side_effect=AssertionError('Pending conditions integrated')):
                app.number_input(key='te_gamma_ER_A').set_value(138.9).run()
                app.session_state['te_probe_signal_open_A'] = True
                session.run(app, 'te_probe_signal_open_A')
            self.assertFalse(app.exception)
            self.assertEqual(chart_count(app), 0)
            self.assertTrue(any('Press Apply' in item.value for item in app.info))
            with patch.object(physics, 'compute_density_evolution', wraps=physics.compute_density_evolution) as integrate:
                app.button(key='te_apply_conditions').click().run()
            self.assertFalse(app.exception)
            self.assertEqual(integrate.call_count, 1)
            self.assertEqual(chart_count(app), 5)

    def test_independent_scan_axes_rerun_only_scan_and_export_selected_basis(self):
        import streamlit as st
        import pandas as pd
        serialize = pd.DataFrame.to_csv
        from alkali_pumping_app.physics.scan_basis import SCAN_POPULATION_AXES
        from tests.streamlit_fragments import FragmentSession
        with FragmentSession() as session:
            app = self.app(open_moments=False, open_zeeman=False)
            app.selectbox(key='te_atom_B_name').select('Rb85').run()
            for label, transient_axis in (('A', 'y'), ('B', 'x')):
                app.session_state[f'te_probe_signal_open_{label}'] = False
                app.session_state[f'te_probe_scan_open_{label}'] = True
                app.session_state[f'te_zeeman_axis_{label}'] = transient_axis
            for name, value in (('static_field_theta_deg',53), ('static_field_phi_deg',127),
                                ('static_field_nT',-.05), ('probe_azimuth_deg_A',31.), ('probe_azimuth_deg_B',-23.)):
                app.number_input(key='te_'+name).set_value(value)
            app.run()
            self.assertFalse(app.exception)
            self.assertEqual(chart_count(app),6)
            with ExitStack() as stack:
                for target in ('alkali_pumping_app.ui.time_evolution_settings.render_sidebar',
                               'alkali_pumping_app.physics.time_evolution.compute_density_evolution',
                               'alkali_pumping_app.physics.probe_scan.pump_on_steady_state',
                               'alkali_pumping_app.physics.optical_readout.density_probe_spectrum'):
                    stack.enter_context(patch(target, side_effect=AssertionError('Display axis recalculated unrelated work')))
                for label in ('A','B'):
                    axis_key = f'te_probe_scan_axis_{label}'
                    self.assertEqual(app.selectbox(key=axis_key).options, list(SCAN_POPULATION_AXES))
                    other = 'B' if label=='A' else 'A'
                    other_axis = app.session_state[f'te_probe_scan_axis_{other}']
                    for axis in SCAN_POPULATION_AXES:
                        app.selectbox(key=axis_key).select(axis)
                        with patch.object(pd.DataFrame, 'to_csv', autospec=True, side_effect=serialize) as csv:
                            with patch.object(st, 'altair_chart', wraps=st.altair_chart) as render:
                                session.run(app, axis_key)
                        self.assertFalse(app.exception)
                        self.assertEqual(render.call_count,3)
                        self.assertEqual(app.session_state[f'te_probe_scan_axis_{other}'],other_axis)
                        self.assertEqual(app.session_state['te_zeeman_axis_A'],'y')
                        self.assertEqual(app.session_state['te_zeeman_axis_B'],'x')
                        matrix = next(c.args[0] for c in csv.call_args_list if 'rho_real' in c.args[0])
                        spectrum = next(c.args[0] for c in csv.call_args_list if 'detuning_MHz' in c.args[0])
                        self.assertEqual(set(matrix.quantization_axis),{axis})
                        self.assertEqual(set(spectrum.population_quantization_axis),{axis})
                        diagonal = matrix[matrix.row_index==matrix.column_index]
                        self.assertAlmostEqual(diagonal.rho_real.sum(),1.)
                        for row in diagonal.itertuples():
                            self.assertAlmostEqual(spectrum[f'population_F{row.row_F:g}_m{row.row_m:g}'].iloc[0],row.rho_real)
            app.session_state['te_probe_scan_open_A'] = False
            session.run(app,'te_probe_scan_open_A')
            app.session_state['te_probe_scan_open_A'] = True
            session.run(app,'te_probe_scan_open_A')
            self.assertEqual(app.selectbox(key='te_probe_scan_axis_A').value,'probe minor')
            app.switch_page('alkali_pumping_app/pages/atomic_properties.py').run()
            app.switch_page(PAGE).run()
            self.assertFalse(app.exception)
            self.assertEqual(app.selectbox(key='te_probe_scan_axis_A').value,'probe minor')
            self.assertEqual(app.selectbox(key='te_probe_scan_axis_B').value,'probe minor')

    def test_stability_scan_and_optional_effects(self):
        app = self.app(open_moments=False, open_zeeman=False)
        app.checkbox(key="te_auto_update").uncheck().run()
        for name in ("hfs_interference", "probe_feedback"):
            self.assertFalse(app.checkbox(key="te_"+name).value)
            app.checkbox(key="te_"+name).check()
        app.checkbox(key="te_probe_weak_A").uncheck()
        app.session_state["te_stability_open_A"] = True
        app.session_state["te_probe_source_A"] = "Custom"
        app.session_state["te_probe_ellipticity_deg_A"] = 0.
        app.run()
        self.assertFalse(app.exception)
        app.number_input(key="te_stability_A_count").set_value(3)
        app.button(key="te_stability_A_run").click().run()
        self.assertFalse(app.exception)
        signature, rows = app.session_state["te_stability_A_results"]
        self.assertTrue(signature[2]["probe_feedback"] and signature[2]["hfs_interference"])
        self.assertEqual(len(rows), 9)

    def test_section_open_states_survive_navigation_for_both_species(self):
        app = self.app(open_moments=False, open_zeeman=False)
        app.selectbox(key='te_atom_B_name').select('Rb85').run()
        sections = ('probe_scan', 'probe_signal', 'zeeman_populations', 'atomic_moments', 'stability')
        expected = {}
        for label, states in (('A', (True, False, False, True, True)), ('B', (False, True, True, False, False))):
            for section, opened in zip(sections, states):
                state_key = f'te_{section}_open_{label}'
                expected[state_key] = opened
                app.session_state[state_key] = opened
        app.run()
        self.assertFalse(app.exception)
        app.switch_page('alkali_pumping_app/pages/atomic_properties.py').run()
        self.assertFalse(app.exception)
        app.switch_page(PAGE).run()
        self.assertFalse(app.exception)
        for label, tab in zip(('A', 'B'), app.main.tabs):
            self.assertEqual([section.proto.expanded for section in tab.expander],
                             [expected[f'te_{section}_open_{label}'] for section in sections])
        self.assertEqual(app.selectbox(key='te_atom_B_name').value, 'Rb85')

    def test_sidebar_changes_only_render_open_sections(self):
        app = self.app(open_moments=False, open_zeeman=False)
        sections = {
            "Zeeman populations": ("zeeman_populations", 2),
            "Atomic moments": ("atomic_moments", 2),
            "Probe signal": ("probe_signal", 1),
            "Steady-state weak probe signal scanning": ("probe_scan", 3),
        }
        for index, opened in enumerate([None, *sections]):
            for title, (state_key, _) in sections.items():
                app.session_state[f"te_{state_key}_open_A"] = title == opened
            # A changed physical condition must not render or read out closed sections.
            with ExitStack() as stack:
                if opened in (None, "Steady-state weak probe signal scanning"):
                    stack.enter_context(patch("alkali_pumping_app.physics.time_evolution.compute_density_evolution",
                                              side_effect=AssertionError("Closed transient sections integrated")))
                for title, target in (
                    ("Zeeman populations", "alkali_pumping_app.ui.time_evolution_data.zeeman_plot_frame"),
                    ("Probe signal", "alkali_pumping_app.physics.optical_readout.density_probe_signals"),
                    ("Steady-state weak probe signal scanning", "alkali_pumping_app.physics.probe_scan.pump_on_steady_state"),
                ):
                    if title != opened:
                        stack.enter_context(patch(target, side_effect=AssertionError(f"Closed {title} ran")))
                app.number_input(key="te_gamma_ER_A").set_value(10. + index).run()
            self.assertFalse(app.exception)
            self.assertFalse(app.error)
            self.assertEqual(chart_count(app), 0 if opened is None else sections[opened][1])
            for title, (_, count) in sections.items():
                section = next(item for item in app.expander if item.label == title)
                self.assertEqual(chart_count(section), count if title == opened else 0)
                self.assertEqual(len(section.get("download_button")),
                                 (2 if title == "Steady-state weak probe signal scanning" else 1) if title == opened else 0)

    def test_probe_checkboxes_filter_exports_persist_and_leave_scan_independent(self):
        from alkali_pumping_app.ui import exports

        app = self.app(open_moments=False, open_zeeman=False)
        app.checkbox(key="te_probe_option_A_Optical rotation").uncheck()
        app.checkbox(key="te_probe_option_A_Absorption").check()
        app.checkbox(key="te_probe_option_A_Ellipticity").check()
        with patch.object(exports, "dataframe_to_csv_bytes", wraps=exports.dataframe_to_csv_bytes) as export:
            app.run()
        self.assertFalse(app.exception)
        frame = export.call_args.args[0]
        self.assertIn("Absorption | Absorption [1]", frame)
        self.assertIn("Ellipticity | Ellipticity [mrad]", frame)
        self.assertNotIn("Optical rotation | Optical rotation [mrad]", frame)
        self.assertEqual(app.session_state["te_plotted_probe_signals_A"], ["Absorption", "Ellipticity"])
        app.session_state["te_probe_signal_open_A"] = False
        app.number_input(key="te_probe_det_rel_A").set_value(-2100.).run()
        self.assertFalse(app.exception)
        self.assertFalse([w for w in app.main.checkbox if w.key.startswith("te_probe_option_")])
        app.session_state["te_probe_signal_open_A"] = True
        app.run()
        self.assertTrue(app.checkbox(key="te_probe_option_A_Ellipticity").value)
        self.assertFalse(app.checkbox(key="te_probe_option_A_Optical rotation").value)

        app.checkbox(key="te_probe_option_A_Absorption").uncheck()
        app.checkbox(key="te_probe_option_A_Ellipticity").uncheck().run()
        self.assertFalse(app.exception)
        self.assertEqual(chart_count(app), 0)
        self.assertTrue(app.main.get("download_button")[0].proto.disabled)
        app.session_state["te_probe_scan_open_A"] = True
        app.run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        self.assertEqual(chart_count(app), 3)

        app.session_state["te_probe_scan_open_A"] = False
        app.selectbox(key="te_atom_B_name").select("Rb85").run()
        self.assertFalse(app.exception)
        self.assertEqual(app.session_state["te_plotted_probe_signals_A"], [])
        self.assertEqual(app.session_state["te_plotted_probe_signals_B"], ["Optical rotation"])
        app.switch_page("alkali_pumping_app/pages/ACC-Magnetometer.py").run()
        app.switch_page(PAGE).run()
        self.assertFalse(app.exception)
        self.assertEqual(app.session_state["te_plotted_probe_signals_A"], [])
        self.assertEqual(app.session_state["te_plotted_probe_signals_B"], ["Optical rotation"])

    def test_plot_order_follows_checks_and_survives_hidden_sections_and_navigation(self):
        from alkali_pumping_app.ui import exports

        app = self.app(open_zeeman=False)

        def assert_order(title, expected, *, tab_index=0):
            section = next(item for item in app.main.tabs[tab_index].expander if item.label == title)
            # Check visual row order: left, right, then the next row.
            for column, titles in zip(section.get("column")[:2], (expected[::2], expected[1::2])):
                self.assertEqual([json.loads(chart.proto.spec)["description"]
                                  for chart in column.get("vega_lite_chart")] + [json.loads(chart.proto.spec)["layout"]["meta"]
                                  for chart in column.get("plotly_chart")], titles)

        moment_order = ["Hyperfine polarization", "⟨F_z⟩"]
        probe_order = ["Optical rotation"]
        assert_order("Atomic moments", moment_order)
        assert_order("Probe signal", probe_order)
        for section, option, checked, expected in (
            ("Atomic moments", "moment_option_F_y", True, [*moment_order, "⟨F_y⟩"]),
            ("Atomic moments", "moment_option_Electron polarization", True,
             [*moment_order, "⟨F_y⟩", "Electron polarization"]),
            ("Atomic moments", "moment_option_Hyperfine polarization", False,
             ["⟨F_z⟩", "⟨F_y⟩", "Electron polarization"]),
            ("Atomic moments", "moment_option_Hyperfine polarization", True,
             ["⟨F_z⟩", "⟨F_y⟩", "Electron polarization", "Hyperfine polarization"]),
            ("Probe signal", "probe_option_A_Ellipticity", True, [*probe_order, "Ellipticity"]),
            ("Probe signal", "probe_option_A_Absorption", False, ["Optical rotation", "Ellipticity"]),
            ("Probe signal", "probe_option_A_Absorption", True, ["Optical rotation", "Ellipticity", "Absorption"]),
        ):
            with self.subTest(section=section, option=option, checked=checked):
                with patch.object(exports, "dataframe_to_csv_bytes", wraps=exports.dataframe_to_csv_bytes) as export:
                    app.checkbox(key="te_" + option).set_value(checked).run()
                self.assertFalse(app.exception)
                assert_order(section, expected)
                frame = next(call.args[0] for call in export.call_args_list
                             if not call.args[0].empty and call.args[0]["section"].iloc[0] == section)
                self.assertEqual(list(dict.fromkeys(column.split(" | ")[0] for column in frame if " | " in column)),
                                 expected)

        moment_order = ["⟨F_z⟩", "⟨F_y⟩", "Electron polarization", "Hyperfine polarization"]
        probe_order = ["Optical rotation", "Ellipticity", "Absorption"]
        for name in ("atomic_moments", "probe_signal"):
            app.session_state[f"te_{name}_open_A"] = False
        app.number_input(key="te_probe_det_rel_A").set_value(-2200.).run()
        self.assertFalse(app.exception)
        for name in ("atomic_moments", "probe_signal"):
            app.session_state[f"te_{name}_open_A"] = True
        app.run()
        self.assertFalse(app.exception)
        assert_order("Atomic moments", moment_order)
        assert_order("Probe signal", probe_order)

        app.selectbox(key="te_atom_B_name").select("Rb85").run()
        app.session_state["te_atomic_moments_open_B"] = True
        app.run()
        self.assertFalse(app.exception)
        assert_order("Atomic moments", moment_order, tab_index=1)
        assert_order("Probe signal", ["Optical rotation"], tab_index=1)
        app.checkbox(key="te_probe_option_B_Absorption").uncheck().run()
        app.checkbox(key="te_probe_option_B_Absorption").check().run()
        self.assertFalse(app.exception)
        assert_order("Probe signal", ["Optical rotation", "Absorption"], tab_index=1)
        assert_order("Probe signal", probe_order)

        app.switch_page("alkali_pumping_app/pages/ACC-Magnetometer.py").run()
        app.switch_page(PAGE)
        app.session_state["te_atomic_moments_open_A"] = True
        app.run()
        self.assertFalse(app.exception)
        assert_order("Atomic moments", moment_order)
        assert_order("Probe signal", probe_order)

    def test_manual_apply_batches_physical_edits_and_never_displays_stale_curves(self):
        from alkali_pumping_app.physics import time_evolution as physics
        app = self.app(open_moments=False, open_zeeman=False)
        self.assertTrue(app.checkbox(key="te_auto_update").value)
        self.assertTrue(app.button(key="te_apply_conditions").disabled)
        self.assertNotIn("te_auto_update", [widget.key for widget in app.main.checkbox])
        self.assertNotIn("te_apply_conditions", [widget.key for widget in app.main.button])
        app.checkbox(key="te_auto_update").uncheck().run()
        with patch.object(physics, "compute_density_evolution", side_effect=AssertionError("Pending edits integrated")):
            app.number_input(key="te_intensity_A1").set_value(13.).run()
            app.number_input(key="te_gamma_ER_A").set_value(12.).run()
        self.assertFalse(app.exception)
        self.assertEqual(chart_count(app), 0)
        self.assertEqual(len(app.main.get("download_button")), 0)
        self.assertTrue(any("Pending condition changes" in item.value for item in app.info))
        with patch.object(physics, "compute_density_evolution", wraps=physics.compute_density_evolution) as integrate:
            app.button(key="te_apply_conditions").click().run()
        self.assertFalse(app.exception)
        self.assertEqual(integrate.call_count, 1)
        self.assertEqual(chart_count(app), 1)
        self.assertFalse(any("Pending condition changes" in item.value for item in app.info))
        # Applying with every section closed records approval but still defers work.
        app.session_state["te_probe_signal_open_A"] = False
        app.run()
        with patch.object(physics, "compute_density_evolution", side_effect=AssertionError("Closed sections integrated")):
            app.number_input(key="te_intensity_A1").set_value(14.).run()
            app.button(key="te_apply_conditions").click().run()
        self.assertFalse(app.exception)
        app.session_state["te_probe_signal_open_A"] = True
        with patch.object(physics, "compute_density_evolution", wraps=physics.compute_density_evolution) as integrate:
            app.run()
        self.assertFalse(app.exception)
        self.assertEqual(integrate.call_count, 1)
        self.assertEqual(chart_count(app), 1)
        # Returning to automatic mode calculates pending conditions immediately.
        app.number_input(key="te_intensity_A1").set_value(15.).run()
        app.checkbox(key="te_auto_update").check().run()
        self.assertFalse(app.exception)
        self.assertEqual(chart_count(app), 1)
        app.checkbox(key="te_auto_update").uncheck().run()
        app.switch_page("alkali_pumping_app/pages/ACC-Magnetometer.py").run()
        self.assertFalse(app.exception)
        self.assertNotIn("te_auto_update", [widget.key for widget in app.checkbox])
        app.switch_page(PAGE).run()
        self.assertFalse(app.exception)
        self.assertFalse(app.checkbox(key="te_auto_update").value)
        self.assertFalse(app.button(key="te_apply_conditions").disabled)
        self.assertEqual(chart_count(app), 1)

    def test_open_can_repeat_after_valid_and_invalid_loads(self):
        from copy import deepcopy
        from io import BytesIO
        from alkali_pumping_app.ui import time_evolution_settings as sidebar
        from alkali_pumping_app.ui.time_evolution_conditions import DEFAULTS, build_settings_payload

        values = deepcopy(DEFAULTS)
        values.update(condition_name="loaded-via-file", intensity_A1=17.25,
                      pump_duration_s_A1=.01, probe_duration_s=.05,
                      field_duration_s=.05, t2_s=.05)
        for label in ("A", "B"):
            for number in (1, 2, 3):
                values[f"pump_duration_s_{label}{number}"] = .01
        raw = json.dumps(build_settings_payload(values)).encode("utf-8")
        state = {sidebar.key(name): deepcopy(value) for name, value in DEFAULTS.items()}
        with patch.object(sidebar.st, "session_state", state):
            for attempt, uploaded in enumerate((raw, b"invalid JSON", raw), 1):
                old_upload_key = sidebar._file_widget_key()
                state[old_upload_key] = BytesIO(uploaded)
                sidebar._load_settings()
                self.assertNotEqual(sidebar._file_widget_key(), old_upload_key)
                self.assertEqual(state[sidebar.key("file_revision")], attempt)
                self.assertEqual(sidebar.settings_values(), values)
                if attempt == 2:
                    self.assertTrue(state[sidebar.key("load_error")])
                else:
                    self.assertIsNone(state[sidebar.key("load_error")])
                    self.assertNotIn(sidebar.key("load_success"), state)

    def test_acc_save_publishes_committed_conditions_without_a_trigger_widget(self):
        from alkali_pumping_app.ui import downloads
        app = AppTest.from_file(str(ROOT / "alkali_pumping.py"), default_timeout=60).run()
        self.assertFalse(app.exception)
        app.switch_page('alkali_pumping_app/pages/ACC-Magnetometer.py').run()
        self.assertFalse(app.exception)
        self.assertNotIn("Settings", [heading.value for heading in app.sidebar.header])
        app.text_input(key="condition_name").set_value("committed-pump-save").run()
        app.number_input(key="_pump_widget_intensity_A1").set_value(11.).run()
        with patch.object(downloads.st, "html", wraps=downloads.st.html) as render_html:
            app.run()
        self.assertFalse(app.exception)
        bodies = [call.args[0] for call in render_html.call_args_list
                  if call.args and 'class="alkali-settings-save"' in str(call.args[0])]
        self.assertEqual(len(bodies), 1)
        encoded = re.search(r'data-settings-snapshot="([^"]+)"', bodies[0])
        payload = json.loads(base64.b64decode(encoded.group(1)))
        self.assertEqual(payload["conditions"]["condition_name"], "committed-pump-save")
        self.assertEqual(payload["conditions"]["intensity_A1"], 11.)
        self.assertNotIn("save_condition_button", [button.key for button in app.button])

    def test_save_publishes_committed_settings_in_the_current_format(self):
        from alkali_pumping_app.ui import downloads
        from alkali_pumping_app.ui.time_evolution_conditions import (
            DEFAULTS, SCHEMA_VERSION, parse_settings_payload,
        )
        app = self.app(open_moments=False)
        self.assertFalse(app.sidebar.get("popover"))
        self.assertEqual(len(app.sidebar.get("file_uploader")), 1)
        self.assertNotIn("te_save", [button.key for button in app.button])
        self.assertNotIn("Settings", [heading.value for heading in app.sidebar.header])
        app.selectbox(key="te_atom_B_name").select("Rb85").run()
        self.assertFalse(app.exception)
        app.checkbox(key="te_probe_option_A_Absorption").uncheck().run()
        app.checkbox(key="te_probe_option_A_Absorption").check().run()
        app.session_state["te_plotted_moments"] = ["F_z", "Hyperfine polarization"]
        edits = {
            "condition_name": "committed-settings-save-check",
            "intensity_A1": 35., "gamma_u_B": 7.5,
            "probe_det_rel_A": -1234., "probe_path_length_cm_B": 2.5,
            "pump_duration_s_A1": .6, "probe_duration_s": 3.5, "t2_s": 3.5,
            "plotted_moments": ["F_z", "Hyperfine polarization"],
            "plotted_probe_signals_A": ["Optical rotation", "Absorption"],
        }
        # Commit edits normally. Browser checks exercise Save itself because it
        # intentionally has no Streamlit widget event and cannot rerun AppTest.
        app.text_input(key="te_condition_name").set_value(edits["condition_name"])
        for name in ("intensity_A1", "gamma_u_B", "probe_det_rel_A", "probe_path_length_cm_B"):
            app.number_input(key="te_" + name).set_value(edits[name])
        app.number_input(key="te_pump_duration_s_A1").set_value(edits["pump_duration_s_A1"])
        app.number_input(key="_time_widget_te_t2_s").set_value(edits["t2_s"])
        app.number_input(key="_time_widget_te_probe_duration_s").set_value(edits["probe_duration_s"])
        with patch.object(downloads.st, "html", wraps=downloads.st.html) as render_html:
            app.run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        bodies = [call.args[0] for call in render_html.call_args_list
                  if call.args and 'class="alkali-settings-save"' in str(call.args[0])]
        self.assertEqual(len(bodies), 1)
        encoded = re.search(r'data-settings-snapshot="([^"]+)"', bodies[0])
        payload = json.loads(base64.b64decode(encoded.group(1)))
        self.assertEqual(payload["version"], SCHEMA_VERSION)
        saved = parse_settings_payload(payload)
        self.assertEqual(saved, {name: app.session_state["te_" + name] for name in DEFAULTS})
        for name, value in edits.items():
            self.assertEqual(saved[name], value)
        self.assertEqual(saved["atom_B_name"], "Rb85")
        self.assertEqual(app.number_input(key="_time_widget_te_probe_duration_s_B").value, 3.5)
        app.number_input(key="_time_widget_te_probe_start_s_B").set_value(.2).run()
        self.assertFalse(app.exception)
        self.assertEqual(app.number_input(key="_time_widget_te_probe_start_s").value, .2)

    def test_time_controls_clamp_windows_and_support_zero_and_end_time(self):
        app = self.app()
        app.checkbox(key="te_auto_update").uncheck().run()
        app.number_input(key="_time_widget_te_t2_s").set_value(31.).run()
        self.assertFalse(app.exception)
        self.assertEqual(app.number_input(key="_time_widget_te_t2_s").value, 31.)
        app.number_input(key="_time_widget_te_probe_start_s").set_value(31.).run()
        self.assertFalse(app.exception)
        app.number_input(key="_time_widget_te_t2_s").set_value(.1).run()
        self.assertFalse(app.exception)
        self.assertEqual(app.number_input(key="_time_widget_te_probe_start_s").value, .1)
        app.number_input(key="_time_widget_te_probe_start_s").set_value(0.).run()
        self.assertFalse(app.exception)
        app.button(key="te_apply_conditions").click().run()
        for chart in app.get("vega_lite_chart"):
            spec = json.loads(chart.proto.spec)
            if spec["layer"][0]["encoding"]["x"]["field"] != "Time (s)":
                continue
            self.assertEqual(spec["layer"][0]["encoding"]["x"]["scale"]["domain"], [0, .1])
        app.number_input(key="_time_widget_te_t2_s").set_value(.001).run()
        self.assertFalse(app.exception)
        self.assertEqual(app.number_input(key="_time_widget_te_probe_start_s").value, 0.)
        self.assertEqual(app.number_input(key="te_field_duration_s").value, .001)

    def test_probe_duration_extends_total_time_to_include_probe(self):
        app = self.app(open_moments=False, open_zeeman=False)
        app.checkbox(key="te_auto_update").uncheck().run()
        app.number_input(key="_time_widget_te_probe_start_s").set_value(1.).run()
        self.assertEqual(app.number_input(key="_time_widget_te_probe_duration_s").value, 3.)
        app.number_input(key="_time_widget_te_probe_duration_s").set_value(35.).run()
        self.assertFalse(app.exception)
        self.assertEqual(app.number_input(key="_time_widget_te_t2_s").value, 36.)
        self.assertEqual(app.number_input(key="_time_widget_te_probe_duration_s_B").value, 35.)
        app.number_input(key="_time_widget_te_probe_duration_s").set_value(2.).run()
        self.assertEqual(app.number_input(key="_time_widget_te_t2_s").value, 36.)

    def test_sidebar_and_moment_choices_persist_without_changing_acc(self):
        app = self.app()
        app.number_input(key="te_intensity_A1").set_value(35.).run()
        app.number_input(key="te_gamma_ER_A").set_value(3.).run()
        app.number_input(key="te_gamma_u_A").set_value(4.).run()
        self.set_moments(app, ["Q_qq"])
        self.assertFalse(app.exception)
        self.assertNotIn("intensity_A1", app.session_state)
        self.assertNotIn("gamma_ER_A", app.session_state)
        self.assertNotIn("gamma_u_A", app.session_state)
        app.switch_page("alkali_pumping_app/pages/ACC-Magnetometer.py").run()
        self.assertFalse(app.exception)
        app.number_input(key="gamma_ER_A").set_value(16.).run()
        app.number_input(key="gamma_u_A").set_value(7.).run()
        app.switch_page(PAGE)
        app.session_state["te_atomic_moments_open_A"] = True
        app.run()
        self.assertFalse(app.exception)
        self.assertEqual(app.number_input(key="te_intensity_A1").value, 35.)
        self.assertEqual(app.number_input(key="te_gamma_ER_A").value, 3.)
        self.assertEqual(app.number_input(key="te_gamma_u_A").value, 4.)
        self.assertEqual(app.session_state["gamma_u_A"], 7.)
        self.assertEqual(app.session_state["te_plotted_moments"], ["Q_qq"])
        self.assertTrue(app.checkbox(key="te_moment_option_Q_qq").value)
        self.assertEqual(app.session_state["gamma_ER_A"], 16.)

    def test_all_moments_and_empty_selection_control_only_moment_graphs(self):
        from alkali_pumping_app.ui.time_evolution_conditions import PLOTTED_MOMENTS
        app = self.app()
        self.assertNotIn("Plotted moments", [item.value for item in app.markdown])
        self.assertEqual(app.checkbox(key="te_moment_option_Hyperfine polarization").label,
                         r"$\langle\mathbf S\cdot\mathbf I\rangle/\hbar^2$")
        self.assertEqual(app.checkbox(key="te_moment_option_Electron polarization").label,
                         r"$2\langle S_q\rangle/\hbar$")
        self.assertEqual(app.checkbox(key="te_moment_option_Q_uv").label, r"$\langle Q_{xy}\rangle$")
        self.set_moments(app, list(PLOTTED_MOMENTS))
        self.assertFalse(app.exception)
        self.assertEqual(chart_count(app), 11)
        specs = [json.loads(chart.proto.spec) for chart in app.get("vega_lite_chart")]
        moment_titles = {"⟨F_x⟩", "⟨F_y⟩", "⟨F_z⟩", "⟨Q_zz⟩", "⟨Q_xy⟩", "⟨Q_xx − Q_yy⟩"}
        self.assertTrue(moment_titles <= {spec["description"] for spec in specs})
        for spec in specs:
            if spec["description"] in moment_titles:
                self.assertEqual(spec["layer"][0]["encoding"]["color"]["sort"], ["F = 2", "F = 1"])
        self.set_moments(app, [])
        self.assertFalse(app.exception)
        self.assertEqual(chart_count(app), 3)
        self.assertEqual(len(app.main.get("download_button")), 3)
        moment_download = next(button for button in app.main.get("download_button")
                               if "te_download_section_A_atomic_moments" in button.proto.id)
        self.assertTrue(moment_download.proto.disabled)

    def test_dual_species_and_custom_probe_controls(self):
        app = self.app()
        app.selectbox(key="te_atom_B_name").select("Rb85").run()
        app.session_state["te_atomic_moments_open_B"] = True
        app.session_state["te_zeeman_populations_open_B"] = True
        app.run()
        self.assertFalse(app.exception)
        self.assertEqual(app.selectbox(key="te_transition_B1").value, "2→3")
        self.assertEqual(app.selectbox(key="te_transition_B2").value, "3→3")
        self.assertEqual(app.selectbox(key="te_probe_transition_B").value, "3→2")
        self.assertEqual(chart_count(app), 10)
        self.assertEqual(len(app.main.get("download_button")), 6)
        self.assertEqual(len(app.main.get("popover")), 6)
        self.assertEqual(len(app.get("popover")), 7)
        app.selectbox(key="te_probe_source_A").select("Custom").run()
        app.selectbox(key="te_probe_k_A").select("z").run()
        app.number_input(key="te_probe_ellipticity_deg_A").set_value(45.).run()
        self.assertFalse(app.exception)
        self.assertTrue(any("undefined" in info.value for info in app.info))
        # Returning to an inactive B must recover the one-species page.
        app.selectbox(key="te_atom_B_name").select("Rb87").run()
        self.assertFalse(app.exception)
        self.assertEqual(chart_count(app), 4)

    def test_transverse_field_and_independent_quantization_axes_render(self):
        app = self.app()
        app.number_input(key="_time_widget_te_t2_s").set_value(.04).run()
        app.selectbox(key="te_atom_B_name").select("Rb85").run()
        app.session_state["te_atomic_moments_open_B"] = True
        app.session_state["te_zeeman_populations_open_B"] = True
        app.run()
        app.selectbox(key="te_zeeman_axis_A").select("x").run()
        app.selectbox(key="te_moment_axis_A").select("y").run()
        app.selectbox(key="te_zeeman_axis_B").select("y").run()
        app.selectbox(key="te_moment_axis_B").select("x").run()
        app.number_input(key="te_static_field_nT").set_value(.1).run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        self.assertFalse(any("parallel" in warning.value for warning in app.warning))
        self.assertEqual(chart_count(app), 10)
        self.assertEqual(app.session_state["te_zeeman_axis_A"], "x")
        self.assertEqual(app.session_state["te_moment_axis_A"], "y")
        self.assertEqual(app.checkbox(key="te_moment_option_Q_qq").label, r"$\langle Q_{yy}\rangle$")
        self.assertEqual(app.checkbox(key="te_moment_option_Q_uv").label, r"$\langle Q_{zx}\rangle$")
        self.assertEqual(app.checkbox(key="te_moment_option_Q_uu-Q_vv").label,
                         r"$\langle Q_{zz}-Q_{xx}\rangle$")
        self.assertEqual(app.session_state["te_zeeman_axis_B"], "y")
        self.assertEqual(app.session_state["te_moment_axis_B"], "x")
        self.assertFalse(any("Quantization axis" in widget.label or "quantization axis" in widget.label
                             for widget in app.sidebar.selectbox))
        self.assertNotIn("static_field_nT", app.session_state)


if __name__ == "__main__":
    unittest.main()

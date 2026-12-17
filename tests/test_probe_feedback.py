"""Optical feedback and the two 60 °C T1 examples."""
import unittest

import numpy as np
from scipy.linalg import expm
from alkali_pumping_app.physics.coherent_evolution import (
    DensityDynamics, pathway_gram, prepare_density_model, _optical_terms,
)
from alkali_pumping_app.physics.constants import ATOMS, DEFAULT_N2_COEFFS
from alkali_pumping_app.physics.orientation_stability import stability_scan
from alkali_pumping_app.physics.spectroscopy import (
    absolute_detuning_from_transition_choice, line_center_frequency_MHz,
)
from alkali_pumping_app.physics.time_evolution import build_population_dynamics
from tests.test_time_evolution import inputs


class FeedbackTests(unittest.TestCase):
    def setUp(self):
        self.config, _, self.cell = inputs()
        self.config.update(density_cm3=3.3768381958363666e11, R_ER=1., R_u=.1)
        self.cell.update(temperature_C=60., static_field_nT=0., probe_feedback=True,
                         hfs_interference=True)
        atom = ATOMS["Rb87"]
        det, selected = absolute_detuning_from_transition_choice(
            atom, "D1", "1→2", -330., 0., self.config["n2_coeffs"])
        self.beam = dict(name="ProbeA", target_label="A", continuous=True,
                         azimuth_deg=0., ellipticity_deg=0., k_axis="z", path_length_cm=1.,
                         intensity=2., selected_transition=selected, transition_label="1→2",
                         absolute_frequency_MHz=line_center_frequency_MHz(atom, "D1")+det,
                         detuning_MHz=det)

    def models(self, second=None):
        models = build_population_dynamics(self.config, second, [self.beam], self.cell)
        return [prepare_density_model(m, self.cell, "z") for m in models]

    def test_interference_is_averaged_amplitude_product(self):
        d = np.array([-40., 200., 500.])
        amplitudes = 3/(3-1j*(d[:, None] - np.array([-50., 0., 25., 120.])))
        gram = pathway_gram(d, amplitudes.mean(axis=1), 6.)
        np.testing.assert_allclose(gram, amplitudes @ amplitudes.conj().T / 4, atol=1e-15)

    def test_orientation_growth_and_zero_path_limit(self):
        def rates():
            return [r[2] for r in stability_scan(self.config, self.beam, self.cell, [-330, -340], [2])]
        np.testing.assert_allclose(rates(), [-.369748, -.388298], atol=1e-5)
        self.beam["path_length_cm"] = 0.
        np.testing.assert_allclose(rates(), [.070234, -.005419], atol=1e-5)
        self.cell["hfs_interference"] = False
        np.testing.assert_allclose(rates(), [.080682, .005152], atol=1e-5)

    def test_circular_absorption_matches_jump_loss(self):
        for el in (45, -45, 0):
            self.beam["ellipticity_deg"] = el
            model, = self.models()
            feedback, = DensityDynamics([model]).feedback
            jumps, _ = _optical_terms(model, self.cell, continuous=True)
            loss = sum(j.conj().T @ j for j in jumps)
            flux = 2e-6 * ATOMS["Rb87"]["lambda_D1_nm"]*1e-9 / (6.62607015e-34*299792458)
            predicted = loss.T.ravel()[model["density_indices"]] * model["density_cm3"]/flux
            np.testing.assert_allclose(-feedback.initial @ feedback.transfer[0], predicted,
                                       atol=1e-8, rtol=1e-7)

    def test_dual_species_jacobian_trace_and_hermiticity(self):
        second = dict(self.config, label="B", atom_name="Rb85", n2_coeffs=DEFAULT_N2_COEFFS["Rb85"])
        models = self.models(second)
        dyn = DensityDynamics(models)
        state = np.concatenate([(np.eye(m["size"])/m["size"]).ravel()[m["density_indices"]]
                                for m in models]).astype(complex)
        direction = np.random.default_rng(7).normal(size=len(state))
        eps = 1e-6
        diff = (dyn.derivative(state+eps*direction, False) -
                dyn.derivative(state-eps*direction, False))/(2*eps)
        np.testing.assert_allclose(diff, dyn.jacobian(state, False) @ direction, atol=2e-7)
        for m, sl in zip(models, dyn.slices):
            rhs = np.zeros((m["size"], m["size"]), complex)
            rhs.flat[m["density_indices"]] = dyn.derivative(state, False)[sl]
            self.assertLess(abs(rhs.trace()), 1e-10)
            np.testing.assert_allclose(rhs, rhs.conj().T, atol=1e-10)
        fb, = dyn.feedback
        aug = fb.matrix(state)
        x, weights = np.polynomial.legendre.leggauss(10)
        integral = sum(w * expm((t+1)*aug[:4, :4]/2) @ fb.initial/2 for t,w in zip(x, weights))
        np.testing.assert_allclose(expm(aug)[:4, 4], integral, atol=1e-12)

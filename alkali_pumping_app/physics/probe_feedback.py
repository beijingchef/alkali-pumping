"""Fast-mixing limit of instantaneous Jones propagation and optical pumping."""
import numpy as np
from scipy.linalg import block_diag, expm, expm_frechet
from .optical_readout import _stokes_matrices, prepare_density_probe_tensor
from .polarization import stokes_from_ellipse

PAULI = np.array(list(_stokes_matrices().values()))


def prepare_feedback(model, common, beam, generator):
    # The optical Liouvillian is linear in the unnormalized Stokes vector.
    x, y = generator(0, 0), generator(90, 0)
    mean = (x + y) / 2
    generators = (mean, (x - y) / 2, generator(45, 0) - mean, generator(0, 45) - mean)
    if model['label'] != beam['target_label']:
        return generators, None
    line = beam['line']
    coef = model['n2_coeffs'][line]
    tensor = prepare_density_probe_tensor(
        atom=model['atom'], ground_states=model['ground_states'], q_axis='z',
        line=line, detuning_MHz=beam['detuning'], k_axis=beam['k_axis'],
        temperature_C=common['temperature_C'], n2_pressure_torr=common['n2_pressure_torr'],
        n2_width_MHz_per_torr=coef['width'], n2_shift_MHz_per_torr=coef['shift'])
    scale = 4*np.pi**2 * model['density_cm3'] * beam['path_length_cm'] / (
        model['atom'][f'lambda_{line}_nm'] * 1e-7)
    # dS_a/d(z/L) = Re Tr(sigma_a i C chi sigma_b) S_b.
    # Hermitianize the atomic operators, keeping the RHS complex-linear in rho.
    op = 1j * scale * np.einsum('aij,jkmn,bki->abmn', PAULI, tensor, PAULI)
    op = (op + op.conj().swapaxes(-1, -2)) / 2
    transfer = op.swapaxes(-1, -2).reshape(4, 4, -1)[:, :, model['density_indices']]
    initial = np.r_[1., stokes_from_ellipse(beam['azimuth_deg'], beam['ellipticity_deg'])]
    return generators, (transfer, initial)


class Feedback:
    """One probe. Its target species sets propagation, both species see the field."""

    def __init__(self, models, index):
        components, optics = zip(*(m['feedback'][index] for m in models))
        self.generators = np.array([block_diag(*blocks) for blocks in zip(*components)])
        target = next(i for i, opt in enumerate(optics) if opt is not None)
        transfer, self.initial = optics[target]
        start = sum(m['density_size'] for m in models[:target])
        self.columns = slice(start, start + transfer.shape[-1])
        self.transfer = transfer

    def matrix(self, state):
        # Last column of exp([[M,S_in],[0,0]]) integrates exp(s M) S_in
        # from 0 to 1, including singular and optically thin limits.
        aug = np.zeros((5, 5), complex)
        aug[:4, :4] = self.transfer @ state[self.columns]
        aug[:4, 4] = self.initial
        return aug

    def correction(self, state):
        delta = expm(self.matrix(state))[:4, 4] - self.initial
        return delta @ (self.generators @ state)

    def jacobian(self, state):
        aug = self.matrix(state)
        delta = expm(aug)[:4, 4] - self.initial
        result = np.einsum('i,ijk->jk', delta, self.generators)
        # Adjoint Frechet derivatives give all atomic columns in four calls.
        gradients = []
        for i in range(4):
            direction = np.zeros_like(aug)
            direction[i, 4] = 1
            gradients.append(expm_frechet(aug.T, direction, compute_expm=False)[:4, :4])
        weights = np.einsum('iab,abk->ik', gradients, self.transfer)
        result[:, self.columns] += (self.generators @ state).T @ weights
        return result

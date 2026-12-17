"""Zero-field probe-only stability of a single alkali under linear light."""
import numpy as np
from scipy.linalg import eig, null_space
from scipy.optimize import root

from .coherent_evolution import DensityDynamics, prepare_density_model, spin_matrices
from .polarization import polarization_ellipse_vector
from .time_evolution import build_population_dynamics


def _symmetric_basis(model, beam):
    # The unoriented branch is axial about E and has p(+m_E)=p(-m_E).
    # Solve within it even when unstable, then linearize in the full space.
    states = model["ground_states"]
    spins = spin_matrices(states)
    field = polarization_ellipse_vector(beam["k_axis"], beam["azimuth_deg"], 0)
    along_e = sum(x * spin for x, spin in zip(field.real, spins))
    indices = model["density_indices"]
    columns = []
    for F in sorted({s["F"] for s in states}):
        rows = [i for i, s in enumerate(states) if s["F"] == F]
        values, vectors = np.linalg.eigh(along_e[np.ix_(rows, rows)])
        for m in np.arange(F, -.01, -1):
            sub = vectors[:, np.isclose(abs(values), m)]
            op = np.zeros_like(along_e)
            op[np.ix_(rows, rows)] = sub @ sub.conj().T / np.sqrt(sub.shape[1])
            columns.append(op.ravel()[indices])
    trace = np.eye(len(states)).ravel()[indices]
    basis = np.stack(columns, axis=1)
    axis = spins["xyz".index(beam["k_axis"])].T.ravel()[indices]
    return trace, basis @ null_space((trace @ basis)[None]), axis


def orientation_rate(model, beam):
    """Largest real part among trace-free modes visible in total F along k."""
    dyn = DensityDynamics([model])
    trace, basis, axis = _symmetric_basis(model, beam)
    initial = trace / model["size"]

    def residual(x):
        return (basis.conj().T @ dyn.derivative(initial + basis @ x, False)).real

    def jac(x):
        return (basis.conj().T @ dyn.jacobian(initial + basis @ x, False) @ basis).real

    result = root(residual, np.zeros(basis.shape[1]), jac=jac, tol=1e-11)
    state = initial + basis @ result.x
    rho = np.zeros((model["size"], model["size"]), complex)
    rho.flat[model["density_indices"]] = state
    if np.linalg.norm(dyn.derivative(state, False)) > 1e-7 or np.linalg.eigvalsh(rho).min() < -1e-9:
        raise ValueError("No physical, stationary zero-orientation solution at this point.")
    space = null_space(trace[None])
    rates, modes = eig(space.conj().T @ dyn.jacobian(state, False) @ space)
    visible = abs(axis @ space @ modes) > 1e-7 * np.linalg.norm(axis)
    if not np.any(visible):
        raise ValueError("No longitudinal orientation mode resolved.")
    return float(rates[visible].real.max())


def stability_scan(config, beam, common, detunings, intensities):
    """Detunings are relative to the selected pressure-shifted transition."""
    if beam["ellipticity_deg"] != 0 or not beam.get("continuous"):
        raise ValueError("Use a linearly polarized physical probe.")
    cell = dict(common, static_field_nT=0.)
    center = beam["absolute_frequency_MHz"] - beam["detuning_MHz"] + beam["selected_transition"]["detP"]
    rows = []
    for intensity in intensities:
        for det in detunings:
            source = dict(beam, absolute_frequency_MHz=center + det, intensity=float(intensity))
            model = build_population_dynamics(dict(config, label="A", q_axis="z"), None,
                                              [dict(source, target_label="A")], cell)[0]
            prepare_density_model(model, cell, "z")
            rows.append((float(det), float(intensity), orientation_rate(model, source)))
    return rows

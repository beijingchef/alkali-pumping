"""Session-local continuation and incremental optical readout for a transient."""
import numpy as np

from ..physics.optical_readout import prepare_density_probe_tensor
from ..physics.time_evolution import unpack_density
from .time_evolution_cache import probe_readout, probe_tensor_inputs


class LiveProbe:
    def __init__(self, signature):
        self.signature = signature
        self.refresh_hz = 4.0
        self.status = "ready"
        self.steps = None
        self.prefix = None
        self.signals = {}
        self.probe_tensors = {}

    def refresh_interval(self):
        return 1 / self.refresh_hz

    def advance(self, steps, display):
        # A Streamlit rerun can interrupt display(). The generator is suspended
        # and the latest accepted prefix is already saved when that happens.
        if self.steps is None:
            self.steps = steps
        self.status = "running"
        while True:
            try:
                self.prefix = next(self.steps)
            except StopIteration as done:
                return done.value
            display()

    def pause_or_continue(self):
        self.status = "running" if self.status == "paused" else "paused"

    def stop(self):
        self.steps = None
        self.status = "stopped"

    def finish(self):
        self.steps = self.prefix = None
        self.signals.clear()
        self.probe_tensors.clear()
        self.status = "complete"

    def read(self, label, probe, cell, coefficients):
        times, density, models = self.prefix
        previous = self.signals.get(label, {})
        start = len(previous.get("absorption", ()))
        if start > len(times):  # The explicit integrator retried this interval with BDF.
            start, previous = 0, {}
        if start == len(times):
            return times, previous
        offset = 0
        for model in models:
            if model["label"] == label:
                break
            offset += model["density_size"]
        # Overlap one sample to continue the optical angle's pi-periodic branch.
        overlap = int(start > 0)
        rho, *_ = unpack_density(density[start-overlap:], model, offset)
        species = dict(atom_name=model["atom_name"], ground_states=model["ground_states"],
                       density_cm3=model["density_cm3"], q_axis=model["output_axis"], density_matrix=rho)
        if label not in self.probe_tensors:
            self.probe_tensors[label] = prepare_density_probe_tensor(
                **probe_tensor_inputs(species, probe, cell, coefficients))
        chunk = probe_readout(species, probe, cell, coefficients, prepared_tensor=self.probe_tensors[label])
        angle = chunk["rotation_rad"]
        if overlap and np.isfinite(angle[0]) and np.isfinite(previous["rotation_rad"][-1]):
            gaps = np.flatnonzero(~np.isfinite(angle))
            angle[:gaps[0] if gaps.size else len(angle)] += previous["rotation_rad"][-1] - angle[0]
        result = {name: np.concatenate((previous.get(name, ()), chunk[name][overlap:]))
                  for name in ("rotation_rad", "ellipticity_rad", "absorption")}
        self.signals[label] = result
        return times, result

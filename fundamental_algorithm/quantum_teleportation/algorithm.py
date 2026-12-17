"""Single-qubit teleportation with projective measurement and classical feedback.

Adapted from the UnitaryLab prototype in the repository's Classiq examples.
"""

from collections import Counter
from numbers import Integral
from pathlib import Path
from typing import Any

import numpy as np
from unitarylab import Circuit

if __package__:
    from ...algo_base import BaseAlgorithm
else:
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from algo_base import BaseAlgorithm


_PLUS_AMPLITUDE = float(1 / np.sqrt(2))
_ALICE, _BELL, _BOB = range(3)
_TOLERANCE = 1e-12


def _nonnegative_integer(value: int | str, name: str) -> int:
    if isinstance(value, str):
        try:
            value = int(value)
        except ValueError as error:
            raise ValueError(f"{name} must be a non-negative integer.") from error
    if isinstance(value, bool) or not isinstance(value, Integral) or value < 0:
        raise ValueError(f"{name} must be a non-negative integer.")
    return int(value)


def _input_state(alpha: complex | str, beta: complex | str) -> np.ndarray:
    try:
        state = np.array([complex(alpha), complex(beta)])
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError("alpha and beta must be complex amplitudes.") from error
    if not np.all(np.isfinite(state)):
        raise ValueError("alpha and beta must be finite.")
    norm_squared = float(np.vdot(state, state).real)
    if not np.isclose(norm_squared, 1, rtol=0, atol=_TOLERANCE):
        raise ValueError("alpha and beta must satisfy |alpha|² + |beta|² = 1.")
    return state / np.sqrt(norm_squared)


def _fidelity(reference: np.ndarray, state: np.ndarray) -> float:
    norm_squared = float(np.vdot(state, state).real)
    if not np.isclose(norm_squared, 1, rtol=0, atol=_TOLERANCE):
        raise RuntimeError("The corrected Bob state is not normalized.")
    reference_norm_squared = float(np.vdot(reference, reference).real)
    overlap_squared = float(abs(np.vdot(reference, state)) ** 2)
    # The normalized overlap is at most one by Cauchy-Schwarz.
    return min(1.0, overlap_squared / (reference_norm_squared * norm_squared))


def _bell_measurement_circuit(input_state: np.ndarray) -> Circuit:
    circuit = Circuit(3, name="Quantum teleportation")
    circuit.initialize(input_state, target=_ALICE)
    circuit.h(_BELL)
    circuit.cx(_BELL, _BOB)
    circuit.cx(_ALICE, _BELL)
    circuit.h(_ALICE)
    return circuit


def _correct(
    state: np.ndarray, alice_bit: int, bell_bit: int, qubits: int,
    *, backend: str, device: str, dtype,
):
    correction = Circuit(qubits)
    bob = qubits - 1
    if bell_bit:
        correction.x(bob)
    if alice_bit:
        correction.z(bob)
    return correction.execute(initial_state=state, backend=backend, device=device, dtype=dtype)


def _bob_indices(alice_bit: int, bell_bit: int) -> np.ndarray:
    return alice_bit + 2 * bell_bit + np.array([0, 4])


class QuantumTeleportationAlgorithm(BaseAlgorithm):
    """Teleport an arbitrary normalized single-qubit state to Bob."""

    def __init__(self, text_mode: str = "plain", algo_dir: str | Path | None = None):
        output_dir = (
            Path("results/fundamental_algorithm/quantum_teleportation")
            if algo_dir is None
            else Path(algo_dir)
        )
        output_dir.mkdir(parents=True, exist_ok=True)
        super().__init__(
            name="Quantum Teleportation", prefix="QT", text_mode=text_mode, algo_dir=output_dir
        )

    def run(
        self,
        alpha: complex | str = _PLUS_AMPLITUDE,
        beta: complex | str = _PLUS_AMPLITUDE,
        shots: int | str = 2048,
        seed: int | str = 2026,
        backend: str = "cpp",
        device: str = "cpu",
        dtype=np.complex128,
    ) -> dict[str, Any]:
        """Return Bell branch probabilities, corrected fidelities, and sampled counts."""
        input_state = _input_state(alpha, beta)
        shots = _nonnegative_integer(shots, "shots")
        max_array_items = np.iinfo(np.intp).max // np.dtype(np.intp).itemsize
        if shots > max_array_items:
            raise ValueError("shots is too large for a NumPy sampling array on this platform.")
        seed = _nonnegative_integer(seed, "seed")
        self.update_input(
            {
                "Alpha": complex(input_state[0]),
                "Beta": complex(input_state[1]),
                "Shots": shots,
                "Seed": seed,
                "Backend": backend,
                "Device": device,
                "Dtype": str(dtype),
            }
        )

        self.log("Preparing the Bell pair and verifying all four correction branches...")
        circuit = _bell_measurement_circuit(input_state)
        execution = circuit.execute(backend=backend, device=device, dtype=dtype)
        probabilities = {}
        fidelities = {}
        corrected_branches = {}
        for alice_bit in (0, 1):
            for bell_bit in (0, 1):
                label = f"{alice_bit}{bell_bit}"
                projection = execution.state[_bob_indices(alice_bit, bell_bit)]
                probability = float(np.vdot(projection, projection).real)
                corrected = _correct(
                    projection / np.sqrt(probability), alice_bit, bell_bit, 1,
                    backend=backend, device=device, dtype=dtype,
                )
                probabilities[label] = probability
                fidelities[label] = _fidelity(input_state, corrected.state)
                corrected_branches[label] = corrected

        self.log("Sampling and applying classical feedback for one projected state...")
        rng = np.random.default_rng(seed)
        alice_counts = Counter()
        bob_counts = Counter()
        if shots:
            # UnitaryLab returns the bit order |q1 q0>. Report Alice's bits as q0, q1.
            alice_counts.update(
                bits[::-1]
                for bits in execution.sample(
                    shots=shots, qubits=[_ALICE, _BELL], seed=int(rng.integers(0, 2**32))
                )
            )
            for label, corrected in corrected_branches.items():
                if alice_counts[label]:
                    bob_counts.update(
                        corrected.sample(shots=alice_counts[label], seed=int(rng.integers(0, 2**32)))
                    )

        bell_bit, alice_bit = map(int, execution.measure([_ALICE, _BELL], seed=seed))
        corrected = _correct(
            execution.state, alice_bit, bell_bit, 3,
            backend=backend, device=device, dtype=dtype,
        )
        bob_state = corrected.state[_bob_indices(alice_bit, bell_bit)]
        fidelity = _fidelity(input_state, bob_state)
        success = bool(
            np.allclose(list(probabilities.values()), 0.25, rtol=0, atol=_TOLERANCE)
            and np.allclose([*fidelities.values(), fidelity], 1, rtol=0, atol=_TOLERANCE)
        )
        self.status = "success" if success else "failed"
        self.summary = f"Minimum corrected fidelity across Bell branches: {min(fidelities.values()):.12f}."
        self.update_output(
            {
                "Bell Branch Probabilities": probabilities,
                "Bell Branch Fidelities": fidelities,
                "Measured Alice Bits": f"{alice_bit}{bell_bit}",
                "Bob State": bob_state.tolist(),
                "Teleportation Fidelity": fidelity,
                "Alice Counts": dict(sorted(alice_counts.items())),
                "Bob Z-Basis Counts": dict(sorted(bob_counts.items())),
            }
        )

        # The exported circuit uses deferred measurement to show both corrections
        # in a single executable circuit. Above, feedback used measured classical bits.
        circuit.cx(_BELL, _BOB)
        circuit.cz(_ALICE, _BOB)
        circuit_path = self.save_circuit(circuit)
        return self._build_return_dict(success, circuit_path, self.save_txt(), circuit)


def test(
    alpha: complex | str = _PLUS_AMPLITUDE,
    beta: complex | str = _PLUS_AMPLITUDE,
    shots: int | str = 2048,
    seed: int | str = 2026,
    backend: str = "cpp",
    device: str = "cpu",
    dtype=np.complex128,
) -> dict[str, Any]:
    """Run teleportation with script or front-end parameters."""
    return QuantumTeleportationAlgorithm(text_mode="legacy").run(
        alpha, beta, shots, seed, backend=backend, device=device, dtype=dtype,
    )


if __name__ == "__main__":
    alpha = 0.7071067811865475  # [PARAM]
    beta = 0.7071067811865475  # [PARAM]
    shots = 2048  # [PARAM]
    seed = 2026  # [PARAM]
    test(alpha=alpha, beta=beta, shots=shots, seed=seed)

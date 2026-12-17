"""Qubitization-based quantum phase estimation using UnitaryLab.

Pauli strings list q0 first. Basis integers and displayed bit strings follow
UnitaryLab's little-endian convention.
"""

from __future__ import annotations

import json
import os
import sys
import time
from numbers import Integral, Real
from pathlib import Path
from typing import Any, Dict

import numpy as np
from unitarylab import Circuit
from unitarylab.library import IQFT, LCU, QPE
from unitarylab.library.pauli_operator import pauli_string_circuit

try:
    from ...algo_base import BaseAlgorithm
except ImportError:
    _algorithms_dir = os.path.dirname(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    )
    if _algorithms_dir not in sys.path:
        sys.path.insert(0, _algorithms_dir)
    from algo_base import BaseAlgorithm

# Classiq example: H2, 0.735 Angstrom, STO-3G, singlet, neutral.
# Coefficients already include the constant contribution: do not add it twice.
H2_TERMS = (
    ("IIII", -0.09057898608834856),
    ("XXXX", 0.04523279994605784),
    ("XXYY", 0.04523279994605784),
    ("YYXX", 0.04523279994605784),
    ("YYYY", 0.04523279994605784),
    ("ZIII", 0.17218393261915546),
    ("ZZII", 0.12091263261776633),
    ("ZIZI", 0.16892753870087918),
    ("ZIIZ", 0.16614543256382416),
    ("IZII", -0.22575349222402352),
    ("IZZI", 0.16614543256382416),
    ("IZIZ", 0.174643430683004),
    ("IIZI", 0.17218393261915552),
    ("IIZZ", 0.12091263261776633),
    ("IIIZ", -0.22575349222402352),
)
H2_INITIAL_BASIS = 5  # |q3 q2 q1 q0> = |0101>, flips q0 and q2.
H2_REFERENCE_ENERGY = -1.1373060357534004
DEFAULT_OUTPUT_DIR = Path(__file__).resolve().parent / "outputs"
MAX_BASELINE_QUBITS = 10
SOURCE_URL = (
    "https://docs.classiq.io/explore/algorithms/"
    "quantum_phase_estimation/qpe_with_qubitization/"
    "qpe_for_molecule_with_qubitization"
)


def _integer(value, name, minimum=0):
    if isinstance(value, bool) or not isinstance(value, Integral) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return int(value)


def _terms(terms):
    """Validate and combine terms without discarding small nonzero coefficients."""
    combined, n = {}, None
    for pauli, coefficient in terms:
        if not isinstance(pauli, str) or not pauli or set(pauli) - set("IXYZ"):
            raise ValueError("Pauli strings must be nonempty and contain only IXYZ")
        if n is None:
            n = len(pauli)
        if len(pauli) != n:
            raise ValueError("All Pauli strings must have equal length")
        if (
            isinstance(coefficient, bool)
            or not isinstance(coefficient, Real)
            or not np.isfinite(coefficient)
        ):
            raise ValueError("Coefficients must be finite real numbers")
        combined[pauli] = combined.get(pauli, 0.0) + float(coefficient)
    if n is None:
        raise ValueError("At least one term is needed to specify the system width")
    if not all(np.isfinite(v) for v in combined.values()):
        raise ValueError("Combined coefficient overflow")
    return [(p, a) for p, a in combined.items() if a != 0], n


def pauli_hamiltonian_matrix(terms, max_qubits=MAX_BASELINE_QUBITS):
    """Return the dense Hamiltonian for a small real Pauli expansion.

    Pauli strings use this module's q0-first convention.  NumPy basis indices
    are little-endian, so Kronecker factors are assembled from q_(n-1) to q0.
    """
    validated, n = _terms(terms)
    limit = _integer(max_qubits, "max_qubits", 1)
    if n > limit:
        raise ValueError(
            f"Exact baseline is limited to {limit} system qubits; received {n}"
        )
    pauli = {
        "I": np.eye(2, dtype=np.complex128),
        "X": np.array([[0, 1], [1, 0]], dtype=np.complex128),
        "Y": np.array([[0, -1j], [1j, 0]], dtype=np.complex128),
        "Z": np.diag([1, -1]).astype(np.complex128),
    }
    hamiltonian = np.zeros((1 << n, 1 << n), dtype=np.complex128)
    for word, coefficient in validated:
        operator = np.ones((1, 1), dtype=np.complex128)
        for symbol in reversed(word):
            operator = np.kron(operator, pauli[symbol])
        hamiltonian += coefficient * operator
    return hamiltonian


def exact_ground_energy(terms, max_qubits=MAX_BASELINE_QUBITS):
    """Compute the classical dense-matrix baseline ``eigvalsh(H)[0]``."""
    hamiltonian = pauli_hamiltonian_matrix(terms, max_qubits=max_qubits)
    return float(np.linalg.eigvalsh(hamiltonian)[0])


def ground_energy_summary(
    result,
    baseline_energy,
    probability_tolerance=1e-12,
    relative_peak_threshold=1e-3,
):
    """Select the significant QPE peak nearest the exact ground energy.

    The phase-register marginal is the method-independent QPE output; label
    postselection is deliberately not used here.  The exact baseline only
    identifies which significant local peak is the ground-state candidate.
    This does not create ground-state overlap when the prepared state has none.
    """
    distribution = result.get("energies")
    if not distribution:
        return dict(
            qpe_ground_energy=None,
            qpe_ground_probability=None,
            absolute_error=None,
            dominant_qpe_energy=None,
            dominant_qpe_probability=None,
            ground_peak_selection="no energy distribution",
        )
    values = [(float(e), float(p)) for e, p in distribution]
    dominant = max(values, key=lambda item: item[1])
    threshold = max(
        float(probability_tolerance),
        float(relative_peak_threshold) * dominant[1],
    )
    peaks = []
    for index, item in enumerate(values):
        probability = item[1]
        left = values[index - 1][1] if index else -np.inf
        right = values[index + 1][1] if index + 1 < len(values) else -np.inf
        if probability >= threshold and probability >= left and probability >= right:
            peaks.append(item)
    if not peaks:
        peaks = [dominant]
    energy, probability = min(
        peaks, key=lambda item: abs(item[0] - baseline_energy)
    )
    return dict(
        qpe_ground_energy=energy,
        qpe_ground_probability=probability,
        absolute_error=abs(energy - baseline_energy),
        dominant_qpe_energy=dominant[0],
        dominant_qpe_probability=dominant[1],
        ground_peak_selection=(
            "significant local peak nearest to the exact baseline; "
            "not an autonomous ground-state certificate"
        ),
    )


def save_qpe_circuit(circuit, filename, decompose_levels=3):
    """Decompose and save the QPE circuit diagram; return the saved path."""
    if circuit is None:
        return None
    levels = _integer(decompose_levels, "decompose_levels")
    path = Path(filename)
    path.parent.mkdir(parents=True, exist_ok=True)
    circuit.decompose(levels).draw(
        filename=str(path),
        title=f"{circuit.name} (decomposed {levels} levels)",
    )
    return str(path)


def _resolve_pauli_problem(terms, initial_basis):
    """Use H2 when no terms are supplied; otherwise use the custom input."""
    default_h2 = terms is None
    selected_terms = list(H2_TERMS if default_h2 else terms)
    if initial_basis is None:
        initial_basis = H2_INITIAL_BASIS if default_h2 else 0
    return selected_terms, initial_basis, "H2" if default_h2 else "custom"


def zero_reflection(width):
    """2|0><0|-I, including the global minus sign needed by controlled QPE."""
    width = _integer(width, "width", 1)
    circuit = Circuit(width)
    circuit.x(list(range(width)))
    if width == 1:
        circuit.z(0)
    else:
        circuit.mcz(list(range(width - 1)), width - 1)
    circuit.x(list(range(width)))
    circuit.gp(np.pi)
    return circuit


def block_encoding(terms):
    """Build a Pauli-LCU block encoding and its qubitization metadata.

    UnitaryLab's ``LCU`` supplies PREPARE -> SELECT -> PREPARE-dagger.
    This adapter validates signed Pauli terms, absorbs each sign into its
    unitary, remaps the library's ancilla-first layout to system-first, and
    returns the label reflection and normalization needed by qubitization.
    ``U=None`` denotes the zero operator.
    """
    terms, n = _terms(terms)
    s = float(sum(abs(a) for _, a in terms))
    if not np.isfinite(s):
        raise ValueError("Coefficient absolute sum overflow")
    m = max(1, (len(terms) - 1).bit_length())
    if s == 0:
        return None, None, 0.0, n, m

    decompositions = []
    for pauli, coefficient in terms:
        term = pauli_string_circuit(pauli)
        if coefficient < 0:
            # LCU weights are non-negative; put the real coefficient's sign
            # into the selected Pauli unitary as a controlled global phase.
            term.gp(np.pi)
        decompositions.append((term, abs(coefficient)))

    lcu = LCU(decompositions)
    encoded = Circuit(n + m)
    system = list(range(n))
    label = list(range(n, n + m))

    if len(decompositions) == 1:
        # Library LCU omits its ancilla for one term. Keep this adapter's one
        # label qubit so the QPE register contract and reflection stay uniform.
        encoded.append(lcu, target=system)
    else:
        # Library LCU uses [ancilla, system]; this module exposes
        # [system, label] so execution reshaping and displayed bits stay stable.
        encoded.append(lcu, target=label + system)

    return encoded, zero_reflection(m), s, n, m


def build_qpe(
    terms=None,
    phase_bits=5,
    initial_basis=None,
    method="standard",
    max_qubits=20,
    prepare_target=None,
    *, backend, device, dtype,
):
    """Build a gate circuit and metadata; no matrix diagonalization or execution.

    max_qubits is a simulation guard, not a claim of efficient scalability.
    A zero Hamiltonian returns (None, metadata).
    """
    terms, initial_basis, _ = _resolve_pauli_problem(terms, initial_basis)
    t = _integer(phase_bits, "phase_bits", 1)
    initial_basis = _integer(initial_basis, "initial_basis")
    limit = _integer(max_qubits, "max_qubits", 1)
    if method not in ("standard", "optimized"):
        raise ValueError("method must be 'standard' or 'optimized'")
    terms, n = _terms(terms)
    m = max(1, (len(terms) - 1).bit_length())
    if initial_basis >= 1 << n:
        raise ValueError("initial_basis exceeds the system register")
    if n + m + t > limit:
        raise ValueError("Requested register exceeds max_qubits simulation guard")
    _preparation(prepare_target, n, initial_basis, backend=backend, device=device, dtype=dtype)
    # Retain width when terms cancel exactly.
    encoded, reflection, s, n, m = block_encoding(terms or [("I" * n, 0.0)])
    meta = dict(
        input_kind="pauli",
        energy_mapping="cosine",
        preparation="circuit" if prepare_target is not None else "basis",
        system_qubits=n,
        label_qubits=m,
        phase_bits=t,
        scale=s,
        initial_basis=None if prepare_target is not None else initial_basis,
        method=method,
        total_qubits=n + m + t,
        zero_operator=(s == 0),
        controlled_walk_calls=0,
        uncontrolled_walk_calls=0,
        extra_controlled_reflections=0,
    )
    if s == 0:
        return None, meta
    target = list(range(n + m))
    label = list(range(n, n + m))
    phase = list(range(n + m, n + m + t))
    walk = Circuit(n + m)
    walk.append(encoded, target=target)
    walk.append(reflection, target=label)
    if method == "standard":
        # The library QPE layout is [phase, target].  This module exposes
        # [system, label, phase], so prepare the complete walk target here and
        # remap the returned QPE circuit when appending it to the outer circuit.
        target_preparation = Circuit(n + m, name="Prepare_walk_target")
        if prepare_target is not None:
            target_preparation.append(prepare_target, target=list(range(n)))
        else:
            for q in range(n):
                if (initial_basis >> q) & 1:
                    target_preparation.x(q)
        library_qpe = QPE(
            walk,
            t,
            prepare_target=target_preparation,
            return_circuit=True,
        )
        circuit = Circuit(n + m + t, name=f"Qubitization_QPE_standard_d{t}")
        circuit.append(library_qpe, target=phase + target)
        meta["controlled_walk_calls"] = (1 << t) - 1
    else:
        circuit = Circuit(n + m + t, name=f"Qubitization_QPE_optimized_d{t}")
        if prepare_target is not None:
            circuit.append(prepare_target, target=list(range(n)))
        else:
            for q in range(n):
                if (initial_basis >> q) & 1:
                    circuit.x(q)
        circuit.h(phase)
        circuit.append(walk, target=target, control=phase[0])
        for r in range(1, t):
            circuit.append(
                reflection, target=label, control=phase[r], control_state="0"
            )
            for _ in range(1 << (r - 1)):
                circuit.append(walk, target=target)
            circuit.append(
                reflection, target=label, control=phase[r], control_state="0"
            )
        meta.update(
            controlled_walk_calls=1,
            uncontrolled_walk_calls=(1 << (t - 1)) - 1,
            extra_controlled_reflections=2 * (t - 1),
        )
        circuit.append(IQFT(t), target=phase)
    return circuit, meta


def energy_distribution(phase_probabilities, scale, energy_offset=0.0):
    """Fold y and M-y into the same energy; return sorted (energy, probability)."""
    size = len(phase_probabilities)
    weights = {}
    for y, p in enumerate(phase_probabilities):
        key = min(y, (-y) % size)
        weights[key] = weights.get(key, 0.0) + float(p)
    return sorted(
        (float(energy_offset + scale * np.cos(2 * np.pi * k / size)), p)
        for k, p in weights.items()
    )


def run_qpe(
    terms=None,
    phase_bits=5,
    initial_basis=None,
    method="standard",
    shots=None,
    seed=42,
    energy_offset=0.0,
    max_qubits=20,
    prepare_target=None,
    *, backend, device, dtype,
):
    """Execute UnitaryLab gates using the selected backend.

    shots=None: exact simulator distribution, not hardware samples.
    shots=N: computational-basis samples from the executed final state.
    Block-zero outputs are reported separately.  The exact classical baseline
    identifies the finite-resolution QPE bin associated with the ground state;
    this does not remove QPE's ground-state-overlap requirement.
    """
    terms, initial_basis, problem_name = _resolve_pauli_problem(
        terms, initial_basis
    )
    _run_options(shots, energy_offset)
    circuit, meta = build_qpe(
        terms, phase_bits, initial_basis, method, max_qubits, prepare_target,
        backend=backend, device=device, dtype=dtype,
    )
    result = _execute_qpe(
        circuit, meta, shots, seed, energy_offset,
        backend=backend, device=device, dtype=dtype,
    )
    baseline_energy = exact_ground_energy(terms) + float(energy_offset)
    result.update(
        problem=problem_name,
        terms=terms,
        baseline_energy=baseline_energy,
        baseline_method="numpy.linalg.eigvalsh(H)[0]",
        initial_basis=initial_basis,
        **ground_energy_summary(result, baseline_energy),
    )
    if problem_name == "H2":
        result["reference_energy"] = H2_REFERENCE_ENERGY + float(energy_offset)
        result["baseline_reference_difference"] = abs(
            baseline_energy - result["reference_energy"]
        )
    return result


def _run_options(shots, energy_offset):
    if shots is not None:
        _integer(shots, "shots", 1)
    if (
        isinstance(energy_offset, bool)
        or not isinstance(energy_offset, Real)
        or not np.isfinite(energy_offset)
    ):
        raise ValueError("energy_offset must be finite and real")


def _execute_qpe(
    circuit, meta, shots, seed, energy_offset, *, backend, device, dtype,
):
    meta = dict(meta, energy_offset=float(energy_offset))
    if meta.get("energy_mapping") == "none" and energy_offset != 0:
        raise ValueError("energy_offset requires an explicit energy mapping")
    size = 1 << meta["phase_bits"]
    if circuit is None:
        # No physical phase is estimated in this deterministic special case.
        return dict(
            metadata=meta,
            mode="analytic_zero",
            phase_probabilities=None,
            energies=[(float(energy_offset), 1.0)],
            block_zero_probability=None,
            conditional_phase_probabilities=None,
            conditional_energies=None,
            shots=shots,
            accepted_shots=None,
        )
    n, m = meta["system_qubits"], meta["label_qubits"]
    result = circuit.execute(backend=backend, device=device, dtype=dtype)
    if shots is None:
        probabilities = np.abs(np.asarray(result.state)) ** 2
        joint = probabilities.reshape(size, 1 << m, 1 << n).sum(axis=2)
        phase_probability = joint.sum(axis=1)
        block_zero_joint = joint[:, 0]
        accepted = None
    else:
        samples = result.sample(
            shots=shots, qubits=list(range(n, meta["total_qubits"])), seed=seed
        )
        outcomes = np.array([int(bits, 2) for bits in samples], dtype=np.int64)
        phase_probability = np.bincount(outcomes >> m, minlength=size) / shots
        accepted_outcomes = outcomes[(outcomes & ((1 << m) - 1)) == 0]
        accepted = int(len(accepted_outcomes))
        block_zero_joint = np.bincount(accepted_outcomes >> m, minlength=size) / shots
    success = float(block_zero_joint.sum()) if m else None
    conditional = (
        block_zero_joint / success if success is not None and success > 0 else None
    )
    if m == 0:
        block_zero_joint, accepted = None, None
    return dict(
        metadata=meta,
        mode="exact_simulator" if shots is None else "sampled",
        phase_probabilities=phase_probability,
        energies=_energies(phase_probability, meta, energy_offset),
        block_zero_probability=success,
        block_zero_joint=block_zero_joint,
        conditional_phase_probabilities=conditional,
        conditional_energies=(
            None if conditional is None else _energies(conditional, meta, energy_offset)
        ),
        shots=shots,
        accepted_shots=accepted,
    )


MAX_MATRIX_QUBITS = 8
MATRIX_TOL = 1e-10


def _unitary_matrix(value, name):
    """Validate small dense inputs; never repair or remove their global phase."""
    matrix = np.asarray(value, dtype=np.complex128)
    if (
        matrix.ndim != 2
        or matrix.shape[0] != matrix.shape[1]
        or matrix.shape[0] < 2
        or matrix.shape[0] & (matrix.shape[0] - 1)
    ):
        raise ValueError(f"{name} must be a square 2**n matrix, n >= 1")
    if matrix.shape[0] > 1 << MAX_MATRIX_QUBITS:
        raise ValueError(f"{name} exceeds the {MAX_MATRIX_QUBITS}-qubit matrix guard")
    if not np.isfinite(matrix).all():
        raise ValueError(f"{name} contains nonfinite entries")
    error = np.max(np.abs(matrix.conj().T @ matrix - np.eye(len(matrix))))
    if error > MATRIX_TOL:
        raise ValueError(f"{name} is not unitary (residual {error:.3g})")
    return matrix


def _operator(value, name, *, backend, device, dtype):
    """Return a circuit plus its validated small matrix, using public APIs."""
    if isinstance(value, Circuit):
        if not 1 <= value.get_num_qubits() <= MAX_MATRIX_QUBITS:
            raise ValueError(f"{name} must have 1..{MAX_MATRIX_QUBITS} qubits")

        def reject_measurements(gates):
            for gate in gates:
                if str(gate.id).lower() in ("measure", "measurement", "reset"):
                    raise ValueError(f"{name} must contain only unitary operations")
                if str(gate.id).lower() == "block":
                    reject_measurements(gate.block_gate_sequence)

        reject_measurements(value.data().data())
        return value, _unitary_matrix(
            value.get_matrix(backend=backend, device=device, dtype=dtype), name
        )
    matrix = _unitary_matrix(value, name)
    circuit = Circuit(len(matrix).bit_length() - 1, name=name)
    circuit.unitary(matrix.copy(), target=list(range(circuit.get_num_qubits())))
    return circuit, matrix


def _preparation(prepare_target, width, initial_basis, *, backend, device, dtype):
    if prepare_target is not None:
        if initial_basis != 0:
            raise ValueError("Use prepare_target or a nonzero initial_basis, not both")
        if not isinstance(prepare_target, Circuit):
            raise ValueError("prepare_target must be a unitary Circuit")
        if prepare_target.get_num_qubits() != width:
            raise ValueError("prepare_target width does not match the target")
        _operator(prepare_target, "prepare_target", backend=backend, device=device, dtype=dtype)


def build_unitary_qpe(
    U,
    d=5,
    prepare_target=None,
    *,
    initial_basis=0,
    method="standard",
    reflection=None,
    energy_scale=None,
    evolution_time=None,
    max_qubits=20,
    backend, device, dtype,
):
    """QPE of a supplied Circuit or matrix. Energy interpretation is explicit.

    energy_scale=s declares E=offset+s*cos(2*pi*phase).
    evolution_time=tau declares U=exp(-i*(H-offset*I)*tau), hbar=1,
    using signed phases [-1/2, 1/2). Without either, energies are None.
    Optimized QPE requires a reflection R with R U R = U.dagger().
    """
    t = _integer(d, "d", 1)
    basis = _integer(initial_basis, "initial_basis")
    limit = _integer(max_qubits, "max_qubits", 1)
    if method not in ("standard", "optimized"):
        raise ValueError("method must be 'standard' or 'optimized'")
    if energy_scale is not None and evolution_time is not None:
        raise ValueError("energy_scale and evolution_time are mutually exclusive")
    for name, value in (
        ("energy_scale", energy_scale),
        ("evolution_time", evolution_time),
    ):
        if value is not None and (
            isinstance(value, bool)
            or not isinstance(value, Real)
            or not np.isfinite(value)
            or value <= 0
        ):
            raise ValueError(f"{name} must be finite and positive")
    operator, matrix = _operator(U, "U", backend=backend, device=device, dtype=dtype)
    n = operator.get_num_qubits()
    if n + t > limit or basis >= 1 << n:
        raise ValueError("Target basis or total qubit count exceeds its limit")
    _preparation(prepare_target, n, basis, backend=backend, device=device, dtype=dtype)
    reflected = None
    if method == "optimized":
        if reflection is None:
            raise ValueError("optimized unitary input requires reflection")
        reflected, rmat = _operator(
            reflection, "reflection",
            backend=backend, device=device, dtype=dtype,
        )
        if rmat.shape != matrix.shape:
            raise ValueError("reflection width must match U")
        if (
            np.max(abs(rmat - rmat.conj().T)) > MATRIX_TOL
            or np.max(abs(rmat @ matrix @ rmat - matrix.conj().T)) > MATRIX_TOL
        ):
            raise ValueError(
                "reflection must satisfy R=R.dagger() and R U R=U.dagger()"
            )
    elif reflection is not None:
        raise ValueError("reflection is only used with method='optimized'")
    target, phase = list(range(n)), list(range(n, n + t))
    if method == "standard":
        target_preparation = Circuit(n, name="Prepare_unitary_target")
        if prepare_target is not None:
            target_preparation.append(prepare_target, target=target)
        else:
            for q in target:
                if (basis >> q) & 1:
                    target_preparation.x(q)
        library_qpe = QPE(
            operator,
            t,
            prepare_target=target_preparation,
            return_circuit=True,
        )
        circuit = Circuit(n + t, name=f"Unitary_QPE_standard_d{t}")
        circuit.append(library_qpe, target=phase + target)
    else:
        circuit = Circuit(n + t, name=f"Unitary_QPE_optimized_d{t}")
        if prepare_target is not None:
            circuit.append(prepare_target, target=target)
        else:
            for q in target:
                if (basis >> q) & 1:
                    circuit.x(q)
        circuit.h(phase)
        circuit.append(operator, target=target, control=phase[0])
        for r in range(1, t):
            circuit.append(
                reflected, target=target, control=phase[r], control_state="0"
            )
            circuit.append(operator.repeat(1 << (r - 1)), target=target)
            circuit.append(
                reflected, target=target, control=phase[r], control_state="0"
            )
        circuit.append(IQFT(t), target=phase)
    meta = dict(
        input_kind="unitary",
        system_qubits=n,
        label_qubits=0,
        phase_bits=t,
        total_qubits=n + t,
        scale=energy_scale,
        evolution_time=evolution_time,
        method=method,
        zero_operator=False,
        energy_mapping=(
            "cosine"
            if energy_scale is not None
            else "evolution_signed" if evolution_time is not None else "none"
        ),
        initial_basis=None if prepare_target is not None else basis,
        preparation="circuit" if prepare_target is not None else "basis",
        controlled_walk_calls=(1 << t) - 1 if method == "standard" else 1,
        uncontrolled_walk_calls=0 if method == "standard" else (1 << (t - 1)) - 1,
        extra_controlled_reflections=0 if method == "standard" else 2 * (t - 1),
    )
    return circuit, meta


def _energies(probabilities, meta, offset):
    mapping = meta.get("energy_mapping", "cosine")
    if mapping == "none":
        return None
    if mapping == "cosine":
        return energy_distribution(probabilities, meta["scale"], offset)
    phases = np.arange(len(probabilities)) / len(probabilities)
    phases = (phases + 0.5) % 1.0 - 0.5
    return sorted(
        (float(offset - 2 * np.pi * p / meta["evolution_time"]), float(w))
        for p, w in zip(phases, probabilities)
    )


def build_algorithm_circuit(
    U=None,
    d=5,
    prepare_target=None,
    *,
    terms=None,
    method="standard",
    initial_basis=0,
    max_qubits=20,
    reflection=None,
    energy_scale=None,
    evolution_time=None,
    backend, device, dtype,
):
    """Single construction entry for the BaseAlgorithm adapter; returns (circuit, metadata)."""
    if (terms is None) == (U is None):
        raise ValueError("Supply exactly one of terms or U")
    if terms is not None:
        if any(v is not None for v in (reflection, energy_scale, evolution_time)):
            raise ValueError(
                "Pauli input derives its own walk, reflection and energy scale"
            )
        return build_qpe(
            terms, d, initial_basis, method, max_qubits, prepare_target,
            backend=backend, device=device, dtype=dtype,
        )
    return build_unitary_qpe(
        U,
        d,
        prepare_target,
        initial_basis=initial_basis,
        method=method,
        reflection=reflection,
        energy_scale=energy_scale,
        evolution_time=evolution_time,
        max_qubits=max_qubits,
        backend=backend, device=device, dtype=dtype,
    )


def run_unitary_qpe(
    U, d=5, prepare_target=None, *, shots=None, seed=42, energy_offset=0.0,
    backend, device, dtype, **kwargs
):
    """Standalone direct-unitary execution; same distributions as the framework adapter."""
    _run_options(shots, energy_offset)
    circuit, meta = build_unitary_qpe(
        U, d, prepare_target,
        backend=backend, device=device, dtype=dtype, **kwargs,
    )
    return _execute_qpe(
        circuit, meta, shots, seed, energy_offset,
        backend=backend, device=device, dtype=dtype,
    )


def _jsonable(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, dict):
        return {key: _jsonable(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [_jsonable(item) for item in value]
    return value

class QubitizationQPEAlgorithm(BaseAlgorithm):
    """Estimate Hamiltonian energies with LCU qubitization and QPE."""

    def __init__(self, text_mode: str = "plain", algo_dir: str = None):
        if algo_dir is None:
            directory = os.path.dirname(os.path.abspath(__file__))
            algo_dir = os.path.join(
                os.getcwd(),
                "results",
                os.path.basename(os.path.dirname(directory)),
                os.path.basename(directory),
            )
        os.makedirs(algo_dir, exist_ok=True)
        super().__init__(
            name="Qubitization Quantum Phase Estimation",
            prefix="QQPE",
            text_mode=text_mode,
            algo_dir=algo_dir,
        )

    @staticmethod
    def _parse_terms(problem_type: str, terms: Any):
        problem = str(problem_type).strip().lower()
        if problem == "h2":
            if terms not in (None, "", []):
                raise ValueError("terms must be empty when problem_type='h2'.")
            return list(H2_TERMS), H2_INITIAL_BASIS, True
        if problem != "custom":
            raise ValueError("problem_type must be 'h2' or 'custom'.")
        if isinstance(terms, str):
            try:
                terms = json.loads(terms)
            except json.JSONDecodeError as error:
                raise ValueError("terms must be valid JSON.") from error
        if not isinstance(terms, (list, tuple)) or not terms:
            raise ValueError("Custom terms must be a nonempty list of [Pauli, coefficient].")
        parsed = []
        for item in terms:
            if not isinstance(item, (list, tuple)) or len(item) != 2:
                raise ValueError("Every custom term must be [Pauli, coefficient].")
            try:
                coefficient = float(item[1])
            except (TypeError, ValueError) as error:
                raise ValueError("Every Pauli coefficient must be real.") from error
            parsed.append((str(item[0]).upper(), coefficient))
        _terms(parsed)
        return parsed, 0, False

    def build_qpe_circuit(
        self,
        terms=None,
        phase_bits: int = 5,
        initial_basis: int = 0,
        method: str = "optimized",
        max_qubits: int = 20,
        prepare_target=None,
        *, backend, device, dtype,
    ):
        """Build the Pauli-qubitization QPE circuit without executing it."""
        return build_qpe(
            terms=terms,
            phase_bits=phase_bits,
            initial_basis=initial_basis,
            method=method,
            max_qubits=max_qubits,
            prepare_target=prepare_target,
            backend=backend, device=device, dtype=dtype,
        )[0]

    def run(
        self,
        problem_type: str = "h2",
        terms: Any = "",
        phase_bits: int = 5,
        initial_basis: Any = None,
        method: str = "optimized",
        shots: int = 0,
        seed: int = 42,
        energy_offset: float = 0.0,
        backend="cpp", device="cpu", dtype=np.complex128,
    ) -> Dict[str, Any]:
        selected_terms, default_basis, is_h2 = self._parse_terms(problem_type, terms)
        phase_bits = int(phase_bits)
        shots = int(shots)
        seed = int(seed)
        energy_offset = float(energy_offset)
        if shots < 0:
            raise ValueError("shots must be zero or a positive integer.")
        actual_shots = None if shots == 0 else shots
        if initial_basis in (None, ""):
            basis = default_basis
        else:
            basis = int(initial_basis)

        self.update_input({
            "Problem Type": "h2" if is_h2 else "custom",
            "Pauli Terms": selected_terms,
            "Phase Bits": phase_bits,
            "Initial Basis": basis,
            "Method": method,
            "Shots": "exact" if actual_shots is None else actual_shots,
            "Seed": seed,
            "Energy Offset": energy_offset,
        })
        self.log("Stage 1/4: Validating the Hamiltonian and building block encoding...")
        circuit, metadata = build_qpe(
            selected_terms,
            phase_bits=phase_bits,
            initial_basis=basis,
            method=str(method).strip().lower(),
            max_qubits=20,
            backend=backend, device=device, dtype=dtype,
        )
        self.log(f"Stage 2/4: Executing QPE with the UnitaryLab {backend} backend...")
        started = time.perf_counter()
        result = _execute_qpe(
            circuit, metadata, actual_shots, seed, energy_offset,
            backend=backend, device=device, dtype=dtype,
        )
        elapsed = time.perf_counter() - started

        self.log("Stage 3/4: Recovering energies and comparing the classical baseline...")
        baseline = exact_ground_energy(selected_terms) + energy_offset
        result.update(
            problem="H2" if is_h2 else "custom",
            terms=selected_terms,
            baseline_energy=baseline,
            baseline_method="numpy.linalg.eigvalsh(H)[0]",
            initial_basis=basis,
            computation_time_seconds=elapsed,
            **ground_energy_summary(result, baseline),
        )
        if is_h2:
            result["reference_energy"] = H2_REFERENCE_ENERGY + energy_offset
            result["baseline_reference_difference"] = abs(
                baseline - result["reference_energy"]
            )

        self.status = "success"
        estimate = result.get("qpe_ground_energy")
        error = result.get("absolute_error")
        self.summary = (
            f"{method} qubitization QPE completed; candidate energy={estimate}, "
            f"absolute error={error}."
        )
        self.update_output({
            "Problem": result["problem"],
            "Baseline Ground Energy": baseline,
            "QPE Ground Candidate": estimate,
            "QPE Ground Probability": result.get("qpe_ground_probability"),
            "Dominant QPE Energy": result.get("dominant_qpe_energy"),
            "Absolute Error": error,
            "Phase Probabilities": _jsonable(result.get("phase_probabilities")),
            "Energy Distribution": _jsonable(result.get("energies")),
            "Conditional Energy Distribution": _jsonable(
                result.get("conditional_energies")
            ),
            "Block Zero Probability": result.get("block_zero_probability"),
            "Execution Mode": result.get("mode"),
            "Total Qubits": metadata["total_qubits"],
            "System Qubits": metadata["system_qubits"],
            "Label Qubits": metadata["label_qubits"],
            "Phase Bits": metadata["phase_bits"],
            "Controlled Walk Calls": metadata["controlled_walk_calls"],
            "Uncontrolled Walk Calls": metadata["uncontrolled_walk_calls"],
            "Extra Controlled Reflections": metadata["extra_controlled_reflections"],
            "Computation Time (s)": elapsed,
        })

        self.log("Stage 4/4: Saving results and the optional circuit diagram...")
        diagram = circuit
        if diagram is None:
            diagram = Circuit(metadata["system_qubits"], name="Zero Hamiltonian - no QPE")
        circuit_path = None
        try:
            circuit_path = self.save_circuit(diagram, name="qubitization_qpe")
        except ModuleNotFoundError as error:
            if error.name != "pylatexenc":
                raise
            self.log("  Circuit SVG skipped because optional dependency pylatexenc is absent.")
        filename = self.save_txt()
        returned = self._build_return_dict(True, circuit_path, filename, diagram)
        returned["result"] = _jsonable(result)
        return returned


def test(
    problem_type: str = "h2",
    terms: Any = "",
    phase_bits: int = 5,
    initial_basis: Any = None,
    method: str = "optimized",
    shots: int = 0,
    seed: int = 42,
    energy_offset: float = 0.0,
) -> Dict[str, Any]:
    """Frontend-compatible entry point."""
    return QubitizationQPEAlgorithm(text_mode="legacy").run(
        problem_type=problem_type,
        terms=terms,
        phase_bits=phase_bits,
        initial_basis=initial_basis,
        method=method,
        shots=shots,
        seed=seed,
        energy_offset=energy_offset,
    )


if __name__ == "__main__":
    problem_type = "h2"  # [PARAM]
    terms = ""  # [PARAM]
    phase_bits = 5  # [PARAM]
    initial_basis = ""  # [PARAM]
    method = "optimized"  # [PARAM]
    shots = 0  # [PARAM]
    seed = 42  # [PARAM]
    energy_offset = 0.0  # [PARAM]
    test(
        problem_type,
        terms,
        phase_bits,
        initial_basis,
        method,
        shots,
        seed,
        energy_offset,
    )


"""Oblivious amplitude amplification for Pauli LCU block encodings."""

from __future__ import annotations

import os
import sys
import time
from collections import Counter
from numbers import Integral, Real
from typing import Any, Dict, Sequence

import numpy as np
from unitarylab import Circuit
from unitarylab.library import LCU
from unitarylab.library.pauli_operator import (
    pauli_string_circuit,
    pauli_string_to_matrix,
)

try:
    from ...algo_base import BaseAlgorithm
except ImportError:
    _algorithms_dir = os.path.dirname(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    )
    if _algorithms_dir not in sys.path:
        sys.path.insert(0, _algorithms_dir)
    from algo_base import BaseAlgorithm

DEFAULT_PAULI_TERMS = ("ZX", "XZ", "XX", "ZZ")
DEFAULT_COEFFICIENTS = (0.5, 0.5, 0.5, 0.5)
LCU_TERMS = DEFAULT_PAULI_TERMS
LCU_COEFFICIENT = 0.5
SCALE_FACTOR = sum(abs(value) for value in DEFAULT_COEFFICIENTS)

PAULI_SYMBOLS = frozenset("IXYZ")


def validate_lcu_input(pauli_terms=DEFAULT_PAULI_TERMS, coefficients=None):
    """Validate and combine a real Pauli LCU; return terms, coefficients, n, l."""
    terms = list(pauli_terms)
    if coefficients is None:
        if tuple(terms) != DEFAULT_PAULI_TERMS:
            raise ValueError("自定义 pauli_terms 时必须同时提供 coefficients。")
        coefficients = DEFAULT_COEFFICIENTS
    values = list(coefficients)
    if not terms or len(terms) != len(values):
        raise ValueError("pauli_terms 和 coefficients 必须长度相同且非空。")

    combined = {}
    width = None
    for word, coefficient in zip(terms, values):
        if not isinstance(word, str):
            raise ValueError("Pauli 项必须是字符串。")
        word = word.upper()
        if not word or set(word) - PAULI_SYMBOLS:
            raise ValueError("Pauli 项只能包含 I、X、Y、Z。")
        if width is None:
            width = len(word)
        if len(word) != width:
            raise ValueError("所有 Pauli 字符串必须等长。")
        if (
            isinstance(coefficient, bool)
            or not isinstance(coefficient, Real)
            or not np.isfinite(coefficient)
        ):
            raise ValueError("系数必须是有限实数。")
        combined[word] = combined.get(word, 0.0) + float(coefficient)

    nonzero = [(word, value) for word, value in combined.items() if value != 0]
    if not nonzero:
        raise ValueError("LCU 至少需要一个非零项。")
    terms, values = map(list, zip(*nonzero))
    block_qubits = (len(terms) - 1).bit_length()
    return terms, values, width, block_qubits


def pauli_operator_matrix(pauli_terms=DEFAULT_PAULI_TERMS, coefficients=None):
    """Construct H = sum_j alpha_j P_j with UnitaryLab's Pauli utility."""
    terms, values, _, _ = validate_lcu_input(pauli_terms, coefficients)
    return pauli_string_to_matrix(list(zip(terms, values)))


HAMILTONIAN = pauli_operator_matrix()


def proportional_unitary_scale(matrix, atol=1e-10):
    """Return c when A†A = c²I, otherwise return None."""
    gram = matrix.conj().T @ matrix
    scale_squared = float(np.trace(gram).real / len(gram))
    if scale_squared <= 0:
        return None
    if np.max(np.abs(gram - scale_squared * np.eye(len(gram)))) > atol:
        return None
    return float(np.sqrt(scale_squared))


def input_state(psi=None, dimension=4):
    """Return |0...0> by default; otherwise validate and normalize |psi>."""
    if psi is None:
        psi = np.zeros(dimension, dtype=np.complex128)
        psi[0] = 1.0
    state = np.asarray(psi, dtype=np.complex128)
    if state.shape != (dimension,) or not np.all(np.isfinite(state)):
        raise ValueError(f"psi 必须是 {dimension} 个有限复数构成的一维数组。")
    norm = np.linalg.norm(state)
    if not np.isfinite(norm) or norm == 0:
        raise ValueError("输入态的范数必须有限且大于零。")
    return state / norm


def block_encode(pauli_terms=DEFAULT_PAULI_TERMS, coefficients=None):
    """Use UnitaryLab LCU to build W with <0^l|W|0^l> = A/s.

    ``LCU`` locally orders its qubits as [ancilla, system]. This adapter
    exposes [data, block], matching the Classiq example and making block=0 the
    leading statevector slice.
    """
    terms, values, data_width, block_width = validate_lcu_input(
        pauli_terms, coefficients
    )
    decompositions = []
    for word, coefficient in zip(terms, values):
        pauli_circuit = pauli_string_circuit(word)
        if coefficient < 0:
            pauli_circuit.gp(np.pi)
        decompositions.append((pauli_circuit, abs(coefficient)))

    raw_lcu = LCU(decompositions)
    if block_width == 0:
        return raw_lcu

    encoded = Circuit(data_width + block_width, name="Pauli_LCU_block_encoding")
    data = list(range(data_width))
    block = list(range(data_width, data_width + block_width))
    encoded.append(raw_lcu, target=block + data)
    return encoded


def block_oracle(circuit, block_qubits):
    """Apply S0 = I - 2(|0^l><0^l|_block tensor I_data)."""
    block = list(block_qubits)
    if not block:
        raise ValueError("单项 LCU 没有 block 量子比特，也不需要 OAA。")
    circuit.x(block)
    if len(block) == 1:
        circuit.z(block[0])
    else:
        circuit.mcz(block[:-1], block[-1])
    circuit.x(block)


def oblivious_amplitude_amplification(
    circuit,
    block_encoding,
    block_qubits,
    reps=1,
):
    """Apply W followed by ``reps`` iterations Q = -W S0 W† S0."""
    if isinstance(reps, bool) or not isinstance(reps, Integral) or reps < 0:
        raise ValueError("reps 必须是非负整数。")
    targets = list(range(block_encoding.get_num_qubits()))
    circuit.append(block_encoding, target=targets)
    inverse_encoding = block_encoding.inverse()
    for _ in range(int(reps)):
        block_oracle(circuit, block_qubits)
        circuit.append(inverse_encoding, target=targets)
        block_oracle(circuit, block_qubits)
        circuit.append(block_encoding, target=targets)
        circuit.gp(np.pi)


def main(
    psi=None,
    reps=1,
    pauli_terms=DEFAULT_PAULI_TERMS,
    coefficients=None,
):
    """Build the complete data preparation + LCU block encoding + OAA circuit."""
    terms, values, data_width, block_width = validate_lcu_input(
        pauli_terms, coefficients
    )
    if reps and block_width == 0:
        raise ValueError("单项 LCU 成功概率已为 1，请使用 reps=0。")
    data = list(range(data_width))
    block = list(range(data_width, data_width + block_width))
    psi = input_state(psi, 1 << data_width)
    circuit = Circuit(
        data_width + block_width, name="Oblivious_Amplitude_Amplification"
    )
    circuit.initialize(psi, target=data)
    encoding = block_encode(terms, values)
    oblivious_amplitude_amplification(circuit, encoding, block, reps=reps)
    return circuit


def analyze(
    psi=None,
    reps=1,
    pauli_terms=DEFAULT_PAULI_TERMS,
    coefficients=None,
    *, backend, device, dtype,
):
    """Execute exact simulation and return the OAA input/output contract."""
    terms, values, data_width, block_width = validate_lcu_input(
        pauli_terms, coefficients
    )
    block = list(range(data_width, data_width + block_width))
    psi = input_state(psi, 1 << data_width)
    operator = pauli_operator_matrix(terms, values)
    scale = float(sum(abs(value) for value in values))
    unitary_scale = proportional_unitary_scale(operator)

    before_circuit = main(psi, 0, terms, values)
    before_result = before_circuit.execute(backend=backend, device=device, dtype=dtype)
    circuit = main(psi, reps, terms, values)
    result = circuit.execute(backend=backend, device=device, dtype=dtype)
    if block:
        before_probability = float(
            before_result.marginal_probabilities(block)["0" * block_width]
        )
        after_probability = float(
            result.marginal_probabilities(block)["0" * block_width]
        )
    else:
        before_probability = after_probability = 1.0

    data_dimension = 1 << data_width
    good_state = np.asarray(result.state[:data_dimension])
    expected_state = operator @ psi
    if np.linalg.norm(good_state) and np.linalg.norm(expected_state):
        fidelity = float(
            abs(
                np.vdot(
                    expected_state / np.linalg.norm(expected_state),
                    good_state / np.linalg.norm(good_state),
                )
            )
            ** 2
        )
    else:
        fidelity = None

    predicted_probability = None
    if unitary_scale is not None:
        amplitude = min(1.0, unitary_scale / scale)
        theta = float(np.arcsin(amplitude))
        predicted_probability = float(np.sin((2 * reps + 1) * theta) ** 2)

    conditional_output_state = None
    if np.linalg.norm(good_state):
        conditional_output_state = good_state / np.linalg.norm(good_state)

    return {
        "pauli_terms": terms,
        "coefficients": values,
        "data_qubits": data_width,
        "block_qubits": block_width,
        "lcu_scale": scale,
        "encoded_operator": operator,
        "proportional_unitary_scale": unitary_scale,
        "standard_oaa_promise_satisfied": unitary_scale is not None,
        "input_state": psi,
        "target_state": (
            expected_state / np.linalg.norm(expected_state)
            if np.linalg.norm(expected_state)
            else None
        ),
        "repetitions": int(reps),
        "probability_before_oaa": before_probability,
        "probability_after_oaa": after_probability,
        "state_before_oaa": np.asarray(before_result.state),
        "state_after_oaa": np.asarray(result.state),
        "conditional_output_state": conditional_output_state,
        "initial_good_probability": before_probability,
        "amplified_good_probability": after_probability,
        "predicted_good_probability": predicted_probability,
        "conditional_output_fidelity": fidelity,
        "block_encoding": block_encode(terms, values),
        "circuit_before_oaa": before_circuit,
        "circuit": circuit,
        "execution": result,
    }

def run_oaa(
    pauli_terms=DEFAULT_PAULI_TERMS,
    coefficients=DEFAULT_COEFFICIENTS,
    reps=1,
    shots=0,
    seed=42,
    psi=None,
    *, backend, device, dtype,
):
    """Execute OAA and optionally sample the block-zero success event."""
    if isinstance(shots, bool) or not isinstance(shots, Integral) or shots < 0:
        raise ValueError("shots must be a non-negative integer.")
    if isinstance(seed, bool) or not isinstance(seed, Integral) or seed < 0:
        raise ValueError("seed must be a non-negative integer.")
    report = analyze(
        psi, reps, pauli_terms, coefficients,
        backend=backend, device=device, dtype=dtype,
    )
    sampled_probability = None
    sample_counts = None
    if shots:
        samples = report["execution"].sample(shots=int(shots), seed=int(seed))
        sample_counts = dict(Counter(samples))
        block_width = report["block_qubits"]
        if block_width:
            sampled_probability = sum(
                count
                for bits, count in sample_counts.items()
                if bits[:block_width] == "0" * block_width
            ) / shots
        else:
            sampled_probability = 1.0
    report.update(
        sampled_good_probability=sampled_probability,
        sample_counts=sample_counts,
        shots=int(shots),
        seed=int(seed),
    )
    return report


def _parse_csv(value: Any, cast, name: str):
    if isinstance(value, str):
        items = [item.strip() for item in value.split(",") if item.strip()]
    elif isinstance(value, Sequence):
        items = list(value)
    else:
        raise ValueError(f"{name} must be comma-separated text or a sequence.")
    if not items:
        raise ValueError(f"{name} must not be empty.")
    try:
        return [cast(item) for item in items]
    except (TypeError, ValueError) as error:
        raise ValueError(f"Invalid value in {name}.") from error


class ObliviousAmplitudeAmplificationAlgorithm(BaseAlgorithm):
    """Amplify the zero-ancilla block of a Pauli LCU encoding."""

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
            name="Oblivious Amplitude Amplification",
            prefix="OAA",
            text_mode=text_mode,
            algo_dir=algo_dir,
        )

    def run(
        self,
        pauli_terms: Any = "ZX,XZ,XX,ZZ",
        coefficients: Any = "0.5,0.5,0.5,0.5",
        reps: int = 1,
        shots: int = 4096,
        seed: int = 42,
        backend='cpp', device='cpu', dtype=np.complex128,
    ) -> Dict[str, Any]:
        terms = [str(item).upper() for item in _parse_csv(
            pauli_terms, str, "pauli_terms"
        )]
        values = _parse_csv(coefficients, float, "coefficients")
        reps, shots, seed = int(reps), int(shots), int(seed)

        self.update_input({
            "Pauli Terms": terms,
            "Coefficients": values,
            "Repetitions": reps,
            "Shots": shots,
            "Seed": seed,
        })
        self.log("Stage 1/4: Validating the Pauli LCU and building its block encoding...")
        validated_terms, validated_values, data_width, block_width = validate_lcu_input(
            terms, values
        )
        self.log("Stage 2/4: Executing the block encoding and OAA circuit...")
        started = time.perf_counter()
        report = run_oaa(
            validated_terms,
            validated_values,
            reps=reps,
            shots=shots,
            seed=seed,
            backend=backend, device=device, dtype=dtype,
        )
        elapsed = time.perf_counter() - started

        self.log("Stage 3/4: Evaluating success probability and conditional fidelity...")
        before = report["probability_before_oaa"]
        after = report["probability_after_oaa"]
        fidelity = report["conditional_output_fidelity"]
        promise = report["standard_oaa_promise_satisfied"]
        self.status = "success"
        self.summary = (
            f"OAA completed: block-zero probability changed from "
            f"{before:.6g} to {after:.6g}."
        )
        self.update_output({
            "Probability Before OAA": before,
            "Probability After OAA": after,
            "Sampled Good Probability": report["sampled_good_probability"],
            "Predicted Good Probability": report["predicted_good_probability"],
            "Conditional Output Fidelity": fidelity,
            "Standard OAA Promise Satisfied": promise,
            "LCU Scale": report["lcu_scale"],
            "Proportional Unitary Scale": report["proportional_unitary_scale"],
            "Repetitions": report["repetitions"],
            "Data Qubits": data_width,
            "Block Qubits": block_width,
            "Pauli Terms": validated_terms,
            "Coefficients": validated_values,
            "Execution Shots": shots,
            "Computation Time (s)": elapsed,
        })

        self.log("Stage 4/4: Saving results and a one-iteration circuit diagram...")
        display_reps = 1 if block_width else 0
        display_circuit = main(
            None,
            display_reps,
            validated_terms,
            validated_values,
        )
        circuit_path = None
        try:
            circuit_path = self.save_circuit(
                display_circuit,
                name="oblivious_amplitude_amplification_one_iteration",
            )
        except ModuleNotFoundError as error:
            if error.name != "pylatexenc":
                raise
            self.log("  Circuit SVG skipped because optional dependency pylatexenc is absent.")
        filename = self.save_txt()
        returned = self._build_return_dict(
            True, circuit_path, filename, report["circuit"]
        )
        returned["result"] = report
        returned["display_circuit_repetitions"] = display_reps
        return returned


def test(
    pauli_terms: Any = "ZX,XZ,XX,ZZ",
    coefficients: Any = "0.5,0.5,0.5,0.5",
    reps: int = 1,
    shots: int = 4096,
    seed: int = 42,
) -> Dict[str, Any]:
    """Frontend-compatible OAA entry point."""
    return ObliviousAmplitudeAmplificationAlgorithm(text_mode="legacy").run(
        pauli_terms=pauli_terms,
        coefficients=coefficients,
        reps=reps,
        shots=shots,
        seed=seed,
    )


if __name__ == "__main__":
    pauli_terms = "ZX,XZ,XX,ZZ"  # [PARAM]
    coefficients = "0.5,0.5,0.5,0.5"  # [PARAM]
    reps = 1  # [PARAM]
    shots = 4096  # [PARAM]
    seed = 42  # [PARAM]
    test(pauli_terms, coefficients, reps, shots, seed)


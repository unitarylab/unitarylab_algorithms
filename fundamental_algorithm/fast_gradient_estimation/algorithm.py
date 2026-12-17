"""Jordan fast quantum gradient estimation using UnitaryLab."""

from __future__ import annotations

import math
import os
import sys
from numbers import Integral, Real
from time import perf_counter
from typing import Any, Callable, Dict, Sequence

import numpy as np
from unitarylab import Circuit
from unitarylab.library import IQFT, QFT

try:
    from ...algo_base import BaseAlgorithm
except ImportError:
    _algorithms_dir = os.path.dirname(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    )
    if _algorithms_dir not in sys.path:
        sys.path.insert(0, _algorithms_dir)
    from algo_base import BaseAlgorithm


def example_linear_1d(x: float) -> float:
    return 0.5 * x + 0.25


def example_cross_term_2d(x: float, y: float) -> float:
    return 0.25 * x - 0.5 * y + 0.15 * x * y


class FastGradientEstimationAlgorithm(BaseAlgorithm):
    """Jordan gradient estimation with direct-phase and kickback oracles."""

    def __init__(self, text_mode: str = "plain", algo_dir: str = None):
        if algo_dir is None:
            directory = os.path.dirname(os.path.abspath(__file__))
            algo_dir = os.path.join(
                os.getcwd(), "results",
                os.path.basename(os.path.dirname(directory)),
                os.path.basename(directory),
            )
        os.makedirs(algo_dir, exist_ok=True)
        super().__init__(
            name="Fast Gradient Estimation Algorithm",
            prefix="FQGE",
            text_mode=text_mode,
            algo_dir=algo_dir,
        )

    @staticmethod
    def _integer(value: Any, name: str, minimum: int = 1) -> int:
        if isinstance(value, bool) or not isinstance(value, Integral) or value < minimum:
            raise ValueError(f"{name} must be an integer greater than or equal to {minimum}.")
        return int(value)

    @staticmethod
    def _real(value: Any) -> float:
        if isinstance(value, bool) or not isinstance(value, Real) or not math.isfinite(value):
            raise ValueError("Expected a finite real number.")
        return float(value)

    @staticmethod
    def _per_axis(value: Any, name: str, convert: Callable[[Any], Any]) -> list[Any]:
        if isinstance(value, (str, bytes, dict, set, frozenset)):
            raise ValueError(f"{name} must be a scalar or an ordered sequence.")
        try:
            values = [value] if isinstance(value, Real) else list(value)
        except TypeError:
            raise ValueError(f"{name} must be a scalar or an ordered sequence.") from None
        if not values:
            raise ValueError(f"{name} must not be empty.")
        return [convert(item) for item in values]

    @staticmethod
    def _kickback_addition(
        shifts: np.ndarray,
        coordinate_width: int,
        phase_bits: int,
    ) -> Circuit:
        """Build the reversible map |x>|y> -> |x>|y + shifts[x] mod 2**phase_bits>."""
        coordinate_dimension = 1 << coordinate_width
        ancilla_dimension = 1 << phase_bits
        total_dimension = coordinate_dimension * ancilla_dimension
        columns = np.arange(total_dimension)
        coordinates = columns & (coordinate_dimension - 1)
        ancillas = columns >> coordinate_width
        output_ancillas = (ancillas + shifts[coordinates]) % ancilla_dimension
        rows = coordinates | (output_ancillas << coordinate_width)
        matrix = np.zeros((total_dimension, total_dimension), dtype=complex)
        matrix[rows, columns] = 1.0
        circuit = Circuit(coordinate_width + phase_bits, name="Kickback Addition")
        circuit.unitary(matrix, target=list(range(coordinate_width + phase_bits)))
        return circuit

    @classmethod
    def build_gradient(
        cls,
        f: Callable[..., Real],
        n: int | Sequence[int] = 3,
        *,
        l: float = 0.1,
        m: float | Sequence[float] = 2.0,
        x0: Sequence[float] | None = None,
        phase_method: str = "direct",
        phase_bits: int = 3,
        max_qubits: int = 18,
        max_work: int = 200000,
    ) -> tuple[Circuit, dict[str, Any]]:
        """Build a Jordan gradient-estimation circuit and its decoding metadata."""
        if not callable(f):
            raise TypeError("f must be callable.")
        bits_per_axis = cls._per_axis(
            n, "n", lambda value: cls._integer(value, "n", 1)
        )
        dimension_count = len(bits_per_axis)
        sizes = [1 << bits for bits in bits_per_axis]
        sampling_limit = cls._real(l)
        periods = cls._per_axis(
            [m] * dimension_count if isinstance(m, Real) else m, "m", cls._real
        )
        if len(periods) != dimension_count:
            raise ValueError("m must provide one period per coordinate axis.")
        if sampling_limit <= 0 or min(periods) <= 0:
            raise ValueError("l and every element of m must be positive.")

        coordinate_width = sum(bits_per_axis)
        method = str(phase_method).strip().lower()
        if method not in {"direct", "kickback"}:
            raise ValueError("phase_method must be 'direct' or 'kickback'.")
        phase_bits = cls._integer(phase_bits, "phase_bits")
        ancilla_width = phase_bits if method == "kickback" else 0
        width = coordinate_width + ancilla_width
        qubit_limit = cls._integer(max_qubits, "max_qubits")
        if width > qubit_limit:
            raise ValueError("The requested circuit exceeds max_qubits.")
        work_limit = cls._integer(max_work, "max_work")
        grid_points = math.prod(sizes)
        coordinate_dimension = 1 << coordinate_width
        state_dimension = 1 << width

        offsets = [sum(bits_per_axis[:axis]) for axis in range(dimension_count)]
        center = [0.0] * dimension_count if x0 is None else [cls._real(v) for v in x0]
        if len(center) != dimension_count:
            raise ValueError("x0 must provide one coordinate per axis.")
        phase_scale = cls._real(
            max(size / period for size, period in zip(sizes, periods)) / sampling_limit
        )
        if phase_scale <= 0:
            raise ValueError("The derived phase scale must be positive.")
        coordinate_steps = [cls._real(1 / (phase_scale * period)) for period in periods]
        sampling_lengths = [
            cls._real(size * step) for size, step in zip(sizes, coordinate_steps)
        ]
        gradient_resolution = [
            cls._real(period / size) for period, size in zip(periods, sizes)
        ]

        circuit = Circuit(width, name=f"Fast Gradient Estimation ({method})")
        preparation = Circuit(width, name="Grid Preparation")
        oracle = Circuit(width, name="Phase Oracle")
        inverses: list[Circuit] = []
        for bits, offset in zip(bits_per_axis, offsets):
            register = list(range(offset, offset + bits))
            preparation.h(register)
            inverses.append(IQFT(bits))

        coordinate_qubits = list(range(coordinate_width))
        ancilla_qubits = list(range(coordinate_width, width))
        if method == "kickback":
            preparation.x(ancilla_qubits)
            preparation.append(QFT(phase_bits), target=ancilla_qubits)

        gate_count = preparation.decompose(n=2).analyze(show=False).size()
        gate_count += sum(item.analyze(show=False).size() for item in inverses)
        if state_dimension * gate_count > work_limit:
            raise ValueError("The estimated simulation work exceeds max_work.")
        all_qubits = list(range(width))
        circuit.append(preparation, target=all_qubits)

        phase_turns = []
        for basis in range(coordinate_dimension):
            labels = [
                (basis >> offset) & ((1 << bits) - 1)
                for offset, bits in zip(offsets, bits_per_axis)
            ]
            point = [
                cls._real(
                    center[axis]
                    + coordinate_steps[axis]
                    * (label if label < (sizes[axis] + 1) // 2 else label - sizes[axis])
                )
                for axis, label in enumerate(labels)
            ]
            turns = cls._real(cls._real(f(*point)) * phase_scale)
            if abs(turns) > 2**40:
                raise ValueError("The encoded phase is too large for stable simulation.")
            phase_turns.append(turns)

        if method == "direct":
            target = coordinate_width - 1
            for basis, turns in enumerate(phase_turns):
                angle = math.tau * (turns % 1)
                if not angle:
                    continue
                target_is_zero = not ((basis >> target) & 1)
                gate_count += 1 + 2 * target_is_zero
                if state_dimension * gate_count > work_limit:
                    raise ValueError("The estimated simulation work exceeds max_work.")
                if target_is_zero:
                    oracle.x(target)
                if coordinate_width == 1:
                    oracle.p(angle, target)
                else:
                    oracle.mcp(
                        angle,
                        coordinate_qubits[:-1],
                        target,
                        control_state=[
                            (basis >> qubit) & 1
                            for qubit in coordinate_qubits[:-1]
                        ],
                    )
                if target_is_zero:
                    oracle.x(target)
        else:
            ancilla_dimension = 1 << phase_bits
            shifts = np.rint(np.asarray(phase_turns) * ancilla_dimension).astype(int)
            shifts %= ancilla_dimension
            oracle = cls._kickback_addition(
                shifts,
                coordinate_width,
                phase_bits,
            )
            gate_count += 1
            if state_dimension * gate_count + state_dimension**2 > work_limit:
                raise ValueError("The phase-kickback matrix exceeds max_work.")

        circuit.append(oracle, target=all_qubits)
        for offset, bits, inverse in zip(offsets, bits_per_axis, inverses):
            circuit.append(inverse, target=list(range(offset, offset + bits)))
        if method == "kickback":
            circuit.append(IQFT(phase_bits), target=ancilla_qubits)
            circuit.x(ancilla_qubits)

        metadata = {
            "n": bits_per_axis,
            "d": dimension_count,
            "N": sizes,
            "l": sampling_limit,
            "m": periods,
            "x0": center,
            "total_qubits": width,
            "coordinate_qubits": coordinate_qubits,
            "coordinate_qubit_count": coordinate_width,
            "ancilla_qubits": ancilla_qubits,
            "phase_method": method,
            "phase_bits": phase_bits if method == "kickback" else 0,
            "phase_resolution_turns": (
                1 / (1 << phase_bits) if method == "kickback" else 0.0
            ),
            "max_phase_rounding_error_turns": (
                0.5 / (1 << phase_bits) if method == "kickback" else 0.0
            ),
            "offsets": offsets,
            "sampling_lengths": sampling_lengths,
            "coordinate_steps": coordinate_steps,
            "phase_scale": phase_scale,
            "state_dimension": state_dimension,
            "grid_points": grid_points,
            "gate_count": gate_count,
            "gradient_resolution": gradient_resolution,
            "function_evaluations": grid_points,
            "function_name": getattr(f, "__name__", type(f).__name__),
            "max_qubits": qubit_limit,
            "max_work": work_limit,
            "work_estimate": state_dimension * gate_count
            + (state_dimension**2 if method == "kickback" else 0),
            "statevector_bytes": 16 * state_dimension,
        }
        return circuit, metadata

    @classmethod
    def execute_gradient(
        cls,
        circuit: Circuit,
        metadata: dict[str, Any],
        shots: int | None = None,
        seed: int = 42,
        *, backend, device, dtype,
    ) -> dict[str, Any]:
        """Execute the circuit and decode IQFT output into gradient estimates."""
        if shots is not None:
            shots = cls._integer(shots, "shots")
            if shots > 100000:
                raise ValueError("shots must not exceed 100000.")
        seed = cls._integer(seed, "seed", 0)
        start = perf_counter()
        if circuit.get_num_qubits() != metadata["total_qubits"]:
            raise ValueError("Circuit width does not match its metadata.")
        execution = circuit.execute(backend=backend, device=device, dtype=dtype)
        full_probabilities = np.abs(execution.state) ** 2
        norm = float(full_probabilities.sum())
        if not math.isfinite(norm) or abs(norm - 1) > 1e-8:
            raise ArithmeticError("The simulated statevector is not normalized.")
        full_probabilities /= norm

        coordinate_dimension = 1 << metadata["coordinate_qubit_count"]
        ancilla_dimension = 1 << len(metadata["ancilla_qubits"])
        coordinate_probabilities = full_probabilities.reshape(
            ancilla_dimension,
            coordinate_dimension,
        ).sum(axis=0)

        dimensions, sizes, grid_points = (
            metadata[key] for key in ("d", "N", "grid_points")
        )
        indices = [
            (np.arange(grid_points) // math.prod(sizes[:axis])) % sizes[axis]
            for axis in range(dimensions)
        ]
        physical_basis = sum(
            index << offset for index, offset in zip(indices, metadata["offsets"])
        )
        unused = max(
            0.0,
            float(coordinate_probabilities.sum() - coordinate_probabilities[physical_basis].sum()),
        )
        if unused > 1e-10:
            raise ArithmeticError("Probability leaked outside the coordinate grid.")

        counts = None
        if shots is None:
            probabilities = coordinate_probabilities[physical_basis]
            probabilities /= probabilities.sum()
        else:
            coordinate_mask = coordinate_dimension - 1
            sampled_coordinates = [
                int(bits, 2) & coordinate_mask
                for bits in execution.sample(shots=shots, seed=seed)
            ]
            raw = np.bincount(
                sampled_coordinates,
                minlength=coordinate_dimension,
            )
            counts = raw[physical_basis]
            if counts.sum() != shots:
                raise ArithmeticError("Some samples fell outside the coordinate grid.")
            probabilities = counts / shots

        axes = [
            np.where(
                np.arange(size) < (size + 1) // 2,
                np.arange(size),
                np.arange(size) - size,
            )
            * step
            for size, step in zip(sizes, metadata["gradient_resolution"])
        ]
        marginals = [
            np.bincount(indices[axis], weights=probabilities, minlength=sizes[axis])
            for axis in range(dimensions)
        ]
        peak = int(probabilities.argmax())
        return {
            "metadata": metadata,
            "gradient_estimate": [
                float(axes[axis][indices[axis][peak]]) for axis in range(dimensions)
            ],
            "componentwise_estimate": [
                float(axis[distribution.argmax()])
                for axis, distribution in zip(axes, marginals)
            ],
            "unused_probability": unused,
            "peak_probability": float(probabilities[peak]),
            "gradient_axis": [axis.tolist() for axis in axes],
            "probabilities": probabilities.tolist(),
            "marginals": [item.tolist() for item in marginals],
            "counts": None if counts is None else counts.tolist(),
            "shots": shots,
            "seed": seed,
            "mode": "exact" if shots is None else "sampled",
            "peak_index": peak,
            "gradient_interval": [[-period / 2, period / 2] for period in metadata["m"]],
            "computation_time_seconds": perf_counter() - start,
        }

    @classmethod
    def run_gradient(
        cls,
        f: Callable[..., Real],
        n: int | Sequence[int] = 3,
        *,
        l: float = 0.1,
        m: float | Sequence[float] = 2.0,
        x0: Sequence[float] | None = None,
        phase_method: str = "direct",
        phase_bits: int = 3,
        shots: int | None = None,
        seed: int = 42,
        max_qubits: int = 8,
        max_work: int = 200000,
        backend, device, dtype,
    ) -> dict[str, Any]:
        """Build and execute the estimator for a custom Python callable."""
        circuit, metadata = cls.build_gradient(
            f,
            n,
            l=l,
            m=m,
            x0=x0,
            phase_method=phase_method,
            phase_bits=phase_bits,
            max_qubits=max_qubits,
            max_work=max_work,
        )
        return cls.execute_gradient(
            circuit, metadata, shots=shots, seed=seed,
            backend=backend, device=device, dtype=dtype,
        )


    @staticmethod
    def _parse_axis(value: Any, cast: Callable[[Any], Any], dimensions: int, name: str):
        if isinstance(value, str):
            raw = [item.strip() for item in value.split(",") if item.strip()]
        elif isinstance(value, Real):
            raw = [value]
        else:
            raw = list(value)
        parsed = [cast(item) for item in raw]
        if len(parsed) == 1 and dimensions > 1:
            parsed *= dimensions
        if len(parsed) != dimensions:
            raise ValueError(f"{name} must contain {dimensions} value(s).")
        return parsed

    def run(
        self,
        function_type: str = "linear_1d",
        n: Any = "3",
        l: float = 0.5,
        m: Any = "2.0",
        x0: Any = "0.0",
        phase_method: str = "direct",
        phase_bits: int = 3,
        shots: int = 0,
        backend='cpp', device='cpu', dtype=np.complex128,
    ) -> Dict[str, Any]:
        function_type = str(function_type).strip().lower()
        configurations = {
            "linear_1d": (example_linear_1d, 1),
            "cross_term_2d": (example_cross_term_2d, 2),
        }
        if function_type not in configurations:
            raise ValueError("function_type must be linear_1d or cross_term_2d.")
        function, dimensions = configurations[function_type]
        bits = self._parse_axis(n, int, dimensions, "n")
        periods = self._parse_axis(m, float, dimensions, "m")
        center = self._parse_axis(x0, float, dimensions, "x0")
        l, phase_bits, shots = float(l), int(phase_bits), int(shots)
        if shots < 0:
            raise ValueError("shots must be zero or a positive integer.")
        actual_shots = None if shots == 0 else shots

        self.update_input({
            "Function Type": function_type,
            "Qubits Per Axis (n)": bits,
            "Sampling Scale (l)": l,
            "Gradient Periods (m)": periods,
            "Evaluation Point (x0)": center,
            "Phase Method": phase_method,
            "Phase Bits": phase_bits,
            "Shots": "exact" if actual_shots is None else actual_shots,
        })
        self.log("Stage 1/4: Building the coordinate grid and phase oracle...")
        circuit, metadata = self.build_gradient(
            function, bits, l=l, m=periods, x0=center,
            phase_method=phase_method, phase_bits=phase_bits,
            max_qubits=18, max_work=200000,
        )
        self.log("Stage 2/4: Executing the UnitaryLab statevector circuit...")
        result = self.execute_gradient(
            circuit, metadata, shots=actual_shots, seed=42,
            backend=backend, device=device, dtype=dtype,
        )
        self.log("Stage 3/4: Comparing with the exact gradient...")
        exact_gradient = (
            [0.5] if function_type == "linear_1d"
            else [0.25 + 0.15 * center[1], -0.5 + 0.15 * center[0]]
        )
        error = float(np.linalg.norm(
            np.asarray(result["gradient_estimate"]) - np.asarray(exact_gradient)
        ))
        self.status = "success"
        self.summary = (
            f"Estimated gradient {result['gradient_estimate']} with L2 error {error:.6g}."
        )
        self.update_output({
            "Exact Gradient": exact_gradient,
            "Quantum Gradient Estimate": result["gradient_estimate"],
            "Componentwise Estimate": result["componentwise_estimate"],
            "Gradient L2 Error": error,
            "Peak Probability": result["peak_probability"],
            "Gradient Resolution": metadata["gradient_resolution"],
            "Gradient Interval": result["gradient_interval"],
            "Total Qubits": metadata["total_qubits"],
            "Grid Points": metadata["grid_points"],
            "Function Evaluations": metadata["function_evaluations"],
            "Phase Method": metadata["phase_method"],
            "Mode": result["mode"],
            "Computation Time (s)": result["computation_time_seconds"],
        })
        self.log("Stage 4/4: Exporting results and the optional circuit diagram...")
        circuit_path = None
        try:
            circuit_path = self.save_circuit(circuit, name="fast_gradient_estimation")
        except ModuleNotFoundError as error:
            if error.name != "pylatexenc":
                raise
            self.log(
                "  Circuit SVG skipped. Install optional dependency with: "
                "py -3 -m pip install pylatexenc"
            )
        filename = self.save_txt()
        return self._build_return_dict(True, circuit_path, filename, circuit)


def test(
    function_type: str = "linear_1d", n: Any = "3", l: float = 0.5,
    m: Any = "2.0", x0: Any = "0.0", phase_method: str = "direct",
    phase_bits: int = 3, shots: int = 0,
) -> Dict[str, Any]:
    return FastGradientEstimationAlgorithm(text_mode="legacy").run(
        function_type=function_type, n=n, l=float(l), m=m, x0=x0,
        phase_method=phase_method, phase_bits=int(phase_bits), shots=int(shots),
    )


if __name__ == "__main__":
    function_type = "linear_1d"  # [PARAM]
    n = "3"  # [PARAM]
    l = 0.5  # [PARAM]
    m = "2.0"  # [PARAM]
    x0 = "0.0"  # [PARAM]
    phase_method = "direct"  # [PARAM]
    phase_bits = 3  # [PARAM]
    shots = 0  # [PARAM]
    test(function_type, n, l, m, x0, phase_method, phase_bits, shots)


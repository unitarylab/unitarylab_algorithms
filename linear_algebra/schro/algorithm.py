"""Experiment and result reporting for the library Schr?dingerized solver."""

from __future__ import annotations

import os
from time import perf_counter
from typing import Any, Dict

import numpy as np

from unitarylab.library.linear_solver.schro import _as_numpy, schrodingerized_solve

try:
    from ...algo_base import BaseAlgorithm
except ImportError:
    import sys

    _algorithms_dir = os.path.dirname(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    )
    if _algorithms_dir not in sys.path:
        sys.path.insert(0, _algorithms_dir)
    from algo_base import BaseAlgorithm

__all__ = ["SchroAlgorithm", "schrodingerized_solve", "test"]


class SchroAlgorithm(BaseAlgorithm):
    """Schrodingerization-based quantum linear solver for real SPD systems."""

    def __init__(self, text_mode: str = "plain", algo_dir: str = None):
        if algo_dir is None:
            _this = os.path.abspath(__file__)
            _directory = os.path.dirname(_this)
            algo_dir = os.path.join(
                os.getcwd(), "results",
                os.path.basename(os.path.dirname(_directory)),
                os.path.basename(_directory),
            )
        os.makedirs(algo_dir, exist_ok=True)
        super().__init__(
            name="Schrodingerized Linear Solver",
            prefix="SCHRO",
            text_mode=text_mode,
            algo_dir=algo_dir,
        )

    def run(
        self,
        A: np.ndarray,
        b: np.ndarray,
        epsilon: float = 1e-5,
        n_p: int = 11,
        smoothness: str = "c6",
        *,
        backend: str = "cpp",
        device: str = "cpu",
        dtype=np.complex128,
    ) -> Dict[str, Any]:
        """Solve a real symmetric positive-definite system Ax = b."""
        A = _as_numpy(A)
        matrix_dtype = np.complex128 if np.iscomplexobj(A) else np.float64
        A = np.asarray(A, dtype=matrix_dtype)
        b = np.asarray(b, dtype=complex).reshape(-1)
        epsilon = float(epsilon)
        n_p = int(n_p)
        smoothness = str(smoothness).lower()

        self.update_input(
            {
                "Matrix A": A,
                "Right-hand Side b": b,
                "Target Relative Residual (epsilon)": epsilon,
                "P-register Qubits (n_p)": n_p,
                "Envelope Smoothness": smoothness,
                "Simulation Backend": backend,
            }
        )
        self.log("Stage 1/4: Validating SPD system and constructing Nagy block encoding...")
        self.log("Stage 2/4: Building Schrodingerization grid and QSVT evolution...")

        started = perf_counter()
        result = schrodingerized_solve(
            A, b, epsilon=epsilon, n_p=n_p, smoothness=smoothness,
            backend=backend, device=device, dtype=dtype,
        )
        elapsed = perf_counter() - started

        self.log("Stage 3/4: Circuit simulation completed via Circuit.execute().")
        self.log(f"  Circuit qubits: {result['n_qubits']}")
        self.log(
            f"  QSVT degrees: cosine={result['cos_degree']}, "
            f"sine={result['sin_degree']}"
        )
        self.log("Stage 4/4: Recovering the solution at the selected p-grid point...")
        self.log(
            f"  Relative residual ||Ax-b||/||b||: "
            f"{result['relative_residual']:.6e}"
        )
        self.log(f"  Target residual met: {result['target_met']}")

        self.status = "success"
        self.summary = (
            "Schrodingerized linear solver completed. "
            f"Relative residual = {result['relative_residual']:.6e}; "
            f"target met = {result['target_met']}."
        )
        output = {
            "Solution Vector": result["solution"],
            "Relative Residual ||Ax-b||/||b||": result["relative_residual"],
            "Target Met": result["target_met"],
            "Condition Number (kappa)": result["kappa"],
            "Cosine QSVT Degree": result["cos_degree"],
            "Sine QSVT Degree": result["sin_degree"],
            "P-register Qubits": result["n_p"],
            "Readout Point (p)": result["p_used"],
            "Evolution Time (T)": result["T"],
            "Grid Half-width (R)": result["R"],
            "Core Time (s)": result["core_seconds"],
            "Total Time (s)": result["total_seconds"],
            "Wall Time (s)": elapsed,
        }
        self.update_output(output)

        circuit = result["circuit"]
        try:
            circuit_path = self.save_circuit(circuit)
        except ModuleNotFoundError as error:
            if error.name != "pylatexenc":
                raise
            circuit_path = None
            self.log(
                "  Circuit SVG was skipped because optional dependency "
                "'pylatexenc' is unavailable."
            )
        filename = self.save_txt()
        return self._build_return_dict(True, circuit_path, filename, circuit)


def test(
    A=[[2.0, -1.0], [-1.0, 2.0]],
    b=[1.0, 0.0],
    epsilon: float = 1e-5,
    n_p: int = 11,
    smoothness: str = "c6",
    *,
    backend: str = "cpp",
    device: str = "cpu",
    dtype=np.complex128,
) -> Dict[str, Any]:
    """Test entry point for the Schrodingerized linear solver."""
    b = np.asarray(b, dtype=complex)
    epsilon = float(epsilon)
    n_p = int(n_p)
    smoothness = str(smoothness).lower()
    return SchroAlgorithm(text_mode="legacy").run(
        A, b, epsilon, n_p, smoothness, backend=backend, device=device, dtype=dtype,
    )


if __name__ == "__main__":
    A = [[2.0, -1.0], [-1.0, 2.0]]  # [PARAM]
    b = [1.0, 0.0]  # [PARAM]
    epsilon = 1e-5  # [PARAM]
    n_p = 11  # [PARAM]
    smoothness = "c6"  # [PARAM]
    test(A=A, b=b, epsilon=epsilon, n_p=n_p, smoothness=smoothness)

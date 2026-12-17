"""AQC-QSVT experiment and result reporting backed by the library solver."""

from __future__ import annotations

import os
import sys
from numbers import Integral
from typing import Any, Dict

import numpy as np

from unitarylab.library.linear_solver.aqc import (
    expand_symmetric_phases,
    qsp_phase_polynomial,
    qsp_phase_response,
    qsp_solver,
    solve_aqc_qsvt,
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

__all__ = [
    "qsp_solver",
    "expand_symmetric_phases",
    "qsp_phase_response",
    "qsp_phase_polynomial",
]


class AQCAlgorithm(BaseAlgorithm):
    """Updated discrete AQC solver with coherent QSVT filtering."""

    def __init__(self, text_mode: str = "plain", algo_dir: str = None):
        if algo_dir is None:
            directory = os.path.dirname(os.path.abspath(__file__))
            algo_dir = os.path.join(
                os.getcwd(), "results", os.path.basename(os.path.dirname(directory)),
                os.path.basename(directory),
            )
        os.makedirs(algo_dir, exist_ok=True)
        super().__init__(name="AQC-QSVT Linear Solver", prefix="AQC", text_mode=text_mode, algo_dir=algo_dir)

    @staticmethod
    def _demo_problem(n: int):
        if isinstance(n, bool) or not isinstance(n, Integral) or not 1 <= n <= 6:
            raise ValueError("n must be an integer from 1 through 6.")
        dimension = 2 ** int(n)
        rng = np.random.default_rng(42)
        matrix = rng.standard_normal((dimension, dimension))
        matrix = (matrix + matrix.T) / 2.0 + 10.0 * np.eye(dimension)
        return np.asarray(matrix, dtype=complex), np.asarray(rng.standard_normal(dimension), dtype=complex)

    def run(self, n: int = 2, T: int = 0, p: float = 1.4, backend: str = "cpp", device: str = "cpu", dtype=np.complex128) -> Dict[str, Any]:
        n, T, p = int(n), int(T), float(p)
        if T < 0 or (T and (T < 2 or T % 2)):
            raise ValueError("T must be 0 (automatic) or an even integer >= 2.")
        if not np.isfinite(p) or p <= 1.0:
            raise ValueError("p must be finite and greater than 1.")
        matrix, vector = self._demo_problem(n)
        kappa = float(np.linalg.cond(matrix))
        automatic = T == 0
        self.update_input({
            "System Qubits (n)": n,
            "Adiabatic Steps (T)": "auto" if automatic else T,
            "Schedule Parameter (p)": p,
            "Pipeline": "Discrete AQC -> coherent QSVT filtering",
        })
        self.log("Stage 1/4: Preparing the demonstration linear system...")
        self.log(f"  Condition number (kappa): {kappa:.6f}")
        self.log("Stage 2/4: Synthesizing QSVT phases and building the AQC-QSVT circuit...")
        result = solve_aqc_qsvt(matrix, vector, T=None if automatic else T, p=p, backend=backend, device=device, dtype=dtype)
        self.log("Stage 3/4: Executing statevector simulation and postselecting the solution...")
        classical = np.linalg.solve(matrix, vector)
        classical_error = float(np.linalg.norm(result["solution"] - classical) / np.linalg.norm(classical))
        estimated_layers = 11 * result["T"] + 2 * result["qsvt_degree"]
        self.log("Stage 4/4: Exporting diagnostics...")
        self.status = "success"
        self.summary = (
            f"AQC-QSVT completed with relative residual {result['relative_residual']:.3e}, "
            f"QSVT degree {result['qsvt_degree']}, and T={result['T']}."
        )
        self.update_output({
            "Relative Residual ||Ax-b||/||b||": result["relative_residual"],
            "Error vs Classical (relative L2)": classical_error,
            "Actual Adiabatic Steps (T)": result["T"],
            "QSVT Polynomial Degree": result["qsvt_degree"],
            "Condition Number (kappa)": result["kappa"],
            "AQC Success Probability": result["aqc_probability"],
            "QSVT Filtering Probability": result["filtering_probability"],
            "Total Success Probability": result["total_success_probability"],
            "Phase Coefficient L1 Error": result["phase_validation"]["coefficient_error_l1"],
            "Circuit Layer Estimate": estimated_layers,
            "Build Time (s)": result["build_s"],
            "Simulation Time (s)": result["simulation_s"],
            "Hermitian Dilation Used": result["dilated"],
        })
        circuit_path = None
        if estimated_layers <= 10:
            try:
                circuit_path = self.save_circuit(result["circuit"], name="aqc_qsvt_circuit")
            except ModuleNotFoundError as error:
                if error.name != "pylatexenc":
                    raise
                self.log("  Circuit SVG skipped: install optional dependency with: py -3 -m pip install pylatexenc")
        else:
            self.log(
                f"  Main circuit estimated at {estimated_layers} layers (> 10); "
                "the executable Circuit is retained in the return value and its "
                "resource summary is saved instead of an unreadable full SVG."
            )
        filename = self.save_txt()
        return self._build_return_dict(True, circuit_path, filename, result["circuit"])


def test(n: int = 2, T: int = 0, p: float = 1.4, backend: str = "cpp", device: str = "cpu", dtype=np.complex128) -> Dict[str, Any]:
    """Run the updated AQC-QSVT demonstration workflow."""
    return AQCAlgorithm(text_mode="legacy").run(n=int(n), T=int(T), p=float(p), backend=backend, device=device, dtype=dtype)


if __name__ == "__main__":
    n = 2  # [PARAM]
    T = 0  # [PARAM]
    p = 1.4  # [PARAM]
    test(n=n, T=T, p=p)



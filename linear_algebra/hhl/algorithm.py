"""HHL experiment and reporting backed by UnitaryLab's linear solver."""

import os
from time import perf_counter
from typing import Any, Dict

import numpy as np

from unitarylab.library.linear_solver import HHLSolver

try:
    from ...algo_base import BaseAlgorithm
except ImportError:
    import sys

    _algorithms_dir = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    if _algorithms_dir not in sys.path:
        sys.path.insert(0, _algorithms_dir)
    from algo_base import BaseAlgorithm


class HHLAlgorithm(BaseAlgorithm):
    """HHL Algorithm Module.

    This module implements the Harrow-Hassidim-Lloyd (HHL) algorithm for solving linear systems Ax = b.
    """
    def __init__(self, text_mode: str = "plain", algo_dir: str = None):
        if algo_dir is None:
            _this = os.path.abspath(__file__)
            _directory = os.path.dirname(_this)
            algo_dir = os.path.join(os.getcwd(), "results", os.path.basename(os.path.dirname(_directory)), os.path.basename(_directory))
        os.makedirs(algo_dir, exist_ok=True)

        super().__init__(name="HHL Algorithm", prefix="HHL", text_mode=text_mode, algo_dir=algo_dir)

    def run(self, A: np.ndarray, b: np.ndarray, d: int, backend: str = "cpp", device: str = "cpu", dtype=np.complex128) -> Dict[str, Any]:
        """Report the HHL solution, reference error, and total solver time."""
        self.update_input({"Matrix": A, "Right-hand side": b, "Phase bits": d})
        A = np.asarray(A, dtype=complex)
        b = np.asarray(b, dtype=complex).reshape(-1)

        if A.ndim != 2 or A.shape[0] != A.shape[1]:
            raise ValueError("A must be a square matrix.")
        if not np.allclose(A, A.conj().T):
            raise ValueError("Current version requires A to be a Hermitian matrix.")

        self.log("Solving the linear system with the UnitaryLab HHL solver...")
        started = perf_counter()
        circuit, quantum_solution, _ = HHLSolver(A, b, d=d, logging=False, backend=backend, device=device, dtype=dtype)
        solver_seconds = perf_counter() - started
        classical_solution = np.linalg.solve(A, b)
        error = float(np.linalg.norm(quantum_solution - classical_solution))
        probability = circuit._p_succ
        self.update_output({
            "Estimated solution (quantum)": quantum_solution,
            "Exact solution (classical)": classical_solution,
            "L2 error": error,
            "Post-selection probability": probability,
            "Computation time (s)": solver_seconds,
        })
        self.status = "success"
        self.summary = (
            f"Execution successful. L2 error: {error:.6e}, "
            f"Post-selection probability: {probability:.6f}"
        )
        circuit_path = self.save_circuit(circuit)
        filename = self.save_txt()
        return self._build_return_dict(True, circuit_path, filename, circuit)


def test(A = [[0.8, 0], [0, 0.4]], b = [1, 2], d = 11, backend: str = "cpp", device: str = "cpu", dtype=np.complex128):
    """Execute the HHL algorithm.

    Args:
        A: Hermitian matrix to be solved, dimension must be a power of 2
        b: Input vector
        d: Number of qubits in phase register
        backend: Quantum backend to use
        device: Device to run the algorithm on
        dtype: Data type for the computation

    Returns:
        Dictionary containing algorithm results with fields:
        - status: Execution status, 'ok' on success
        - circuit_path: Local path to saved quantum circuit diagram (SVG)
        - file_path: Local path to saved text file with results
    """

    A = np.array(A)
    b = np.array(b)
    d = int(d)

    # Run algorithm (using 11 phase bits)
    algo = HHLAlgorithm(text_mode="legacy")
    result = algo.run(A=A, b=b, d=d, backend=backend, device=device, dtype=dtype)
    return result


if __name__ == "__main__":
    A = [[0.8, 0], [0, 0.4]] # [PARAM]
    A = np.array(A)
    N = A.shape[0]
    if A is None or A.shape != (N, N):
        raise ValueError("A must be an N x N matrix")
    
    b = [1, 2] # [PARAM]
    b = np.array(b)
    if b is None or b.shape != (N,):
        raise ValueError("b must be a vector of size N")
    
    d = 12 # [PARAM]
    test(A=A, b=b, d=d)

"""COBYLA-based VQLS experiment using UnitaryLab's linear solver."""

import os
from typing import Any, Dict, Optional

import numpy as np

try:
    from ...algo_base import BaseAlgorithm
except ImportError:
    import sys
    from pathlib import Path

    _file = Path(__file__).resolve()
    for _directory in (_file.parents[3], _file.parents[2]):
        if str(_directory) not in sys.path:
            sys.path.insert(0, str(_directory))
    from algo_base import BaseAlgorithm

from unitarylab.library.linear_solver import VQLSSolver


class VQLSAlgorithm(BaseAlgorithm):
    """Variational Quantum Linear Solver.

    Solve  A·x = b  using a hybrid quantum-classical variational approach.

    Three cost-function modes
    -------------------------
    * ``"local_ht"`` — Hadamard-test circuits with PS-encoded C-Z_j.
      One circuit template per (l,lp) pair, reused for all qubits.
    * ``"local_classical"`` — classical matrix arithmetic, fast.
    * ``"global"`` — C_G = 1 - |⟨b|Ax/‖Ax‖⟩|², simplest.

    Parameters
    ----------
    text_mode : str
        ``"plain"`` for clean output, ``"legacy"`` for verbose log style.
    algo_dir : str, optional
        Output directory for results / circuit SVGs.
    """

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
        super().__init__(name="VQLS Algorithm", prefix="VQLS",
                         text_mode=text_mode, algo_dir=algo_dir)

    def run(
        self,
        A: np.ndarray,
        b: np.ndarray,
        cost_function: str = "local_ht",
        n_layers: int = 4,
        maxiter: int = 500,
        tol: float = 1e-6,
        seed: int = 42,
        epsilon: Optional[float] = None,
        backend: str = "cpp",
        device: str = "cpu",
        dtype: np.dtype = np.complex128,
    ) -> Dict[str, Any]:
        """Report normalized states and whether the optional local cost target was reached."""
        if epsilon is not None:
            epsilon = float(epsilon)
            if not np.isfinite(epsilon) or epsilon < 0:
                raise ValueError("epsilon must be finite and non-negative.")
        A = np.asarray(A, dtype=complex)
        b = np.asarray(b, dtype=complex).ravel()
        b_norm = float(np.linalg.norm(b))
        self.update_input({
            "Matrix A shape": A.shape,
            "b norm": b_norm,
            "Cost function": cost_function,
            "Ansatz layers": n_layers,
            "Max iterations": maxiter,
            "Tolerance": tol,
            "Seed": seed,
            "Epsilon (local cost target)": epsilon,
        })
        self.log("Optimizing the variational circuit with COBYLA...")
        circuit, solution, scale = VQLSSolver(
            A, b, cost_function=cost_function, n_layers=n_layers,
            maxiter=maxiter, tol=tol, seed=seed, epsilon=epsilon,
            logging=False, n_restarts=1, optimizer="COBYLA",
            backend=backend, device=device, dtype=dtype,
        )
        fidelity = circuit._vqls_fidelity
        ax_fidelity = circuit._vqls_ax_fidelity
        classical_state = None
        if fidelity is not None:
            classical_state = np.linalg.solve(A, b / b_norm)
            classical_state /= np.linalg.norm(classical_state)
        quantum_state = solution / scale if scale != 0 else None
        if quantum_state is None:
            self.log("The normalized quantum state is unavailable from a zero scaling factor.")

        self.update_output({
            "Fidelity": fidelity,
            "Ax Fidelity": ax_fidelity,
            "Cost Function": cost_function,
            "Condition Number": circuit._vqls_condition_number,
            "Optimizer Converged": circuit._vqls_optimizer_success,
            "Function Evaluations": circuit._vqls_optimizer_nfev,
            "Final Cost": circuit._vqls_best_cost,
            "Solution State (Quantum)": quantum_state,
            "Solution State (Classical)": classical_state,
            "Computation Time (s)": circuit._vqls_computation_time,
            "Cost History": circuit._vqls_cost_history,
            # With COBYLA the library records reaching a local target and
            # lets the optimizer finish. This wrapper sets no global stop.
            "Cost Target Reached": circuit._vqls_early_stopped,
            "Early Stopped": False,
        })
        self.status = "success"
        self.summary = f"VQLS completed. Ax fidelity={ax_fidelity:.6f}."
        if fidelity is not None:
            self.summary += f" Solution fidelity={fidelity:.6f}."

        if any(gate.id == "unitary" for gate in circuit.data().data()):
            try:
                circuit = circuit.transpile(gates_to_unroll="unitary")
            except NotImplementedError:
                self.log("Unitary decomposition is unavailable for this representative circuit.")
        circuit_path = self.save_circuit(circuit)
        filename = self.save_txt()
        return self._build_return_dict(True, circuit_path, filename, circuit)


def test(
    n_qubits=2,
    cost_function="local_ht",
    n_layers=2,
    maxiter=200,
    tol=1e-6,
    seed=42,
    backend: str = "cpp",
    device: str = "cpu",
    dtype=np.complex128,
):
    """Run the frontend demonstration problem with standard scalar inputs."""
    n_qubits = int(n_qubits)
    cost_function = str(cost_function)
    n_layers = int(n_layers)
    maxiter = int(maxiter)
    tol = float(tol)
    seed = int(seed)
    if n_qubits < 1:
        raise ValueError("n_qubits must be a positive integer.")

    dimension = 1 << n_qubits
    A = np.diag(np.linspace(1.0, 2.0, dimension)).astype(float)
    b = np.ones(dimension, dtype=float) / np.sqrt(dimension)
    return VQLSAlgorithm(text_mode="legacy").run(
        A=A,
        b=b,
        cost_function=cost_function,
        n_layers=n_layers,
        maxiter=maxiter,
        tol=tol,
        seed=seed,
        backend=backend,
        device=device,
        dtype=dtype,
    )


if __name__ == "__main__":
    n_qubits = 2  # [PARAM]
    cost_function = "local_ht"  # [PARAM]
    n_layers = 2  # [PARAM]
    maxiter = 200  # [PARAM]
    tol = 1e-6  # [PARAM]
    seed = 42  # [PARAM]
    test(n_qubits, cost_function, n_layers, maxiter, tol, seed)



# Variational Quantum Linear Solver (VQLS)

## Overview

VQLS approximates the normalized solution of $A|x\rangle=|b\rangle$ with a parameterized quantum circuit and a classical optimizer. The matrix is decomposed into a linear combination of Pauli operators, a hardware-efficient ansatz prepares $|x(\theta)\rangle$, and COBYLA adjusts the parameters so that $A|x(\theta)\rangle$ aligns with $|b\rangle$.

## Parameters

| Parameter | Meaning | Default |
|---|---|---:|
| `n_qubits` | System qubits for the demonstration problem | `2` |
| `cost_function` | `local_ht`, `local_classical`, or `global` | `local_ht` |
| `n_layers` | Hardware-efficient ansatz layers | `2` |
| `maxiter` | Maximum COBYLA objective evaluations | `200` |
| `tol` | COBYLA convergence tolerance | `1e-6` |
| `seed` | Variational-parameter initialization seed | `42` |

The frontend demonstration uses $A=\operatorname{diag}(1,\ldots,2)$ and the uniform normalized right-hand side.

## Cost functions

- `local_ht` evaluates the local cost with Hadamard-test circuits and retains a representative circuit for export.
- `local_classical` evaluates the equivalent local expression with classical matrix arithmetic.
- `global` minimizes $1-|\langle b|A|x\rangle/\|A|x\rangle\||^2$.

## Usage

```python
from algorithms.linear_algebra.vqls import test

result = test(
    n_qubits=2,
    cost_function="local_ht",
    n_layers=2,
    maxiter=200,
    tol=1e-6,
    seed=42,
)
```

For a custom linear system, call `VQLSAlgorithm.run(A, b, ...)` directly. `A` must be a square matrix with power-of-two dimension, and `b` must have the matching length and nonzero norm.

## Workflow and outputs

The solver validates the system, computes a Pauli decomposition, constructs the ansatz and selected cost function, runs COBYLA, and compares the optimized quantum state with a classical normalized solution. Outputs include solution fidelity, $A|x\rangle$ fidelity, condition number, optimizer convergence, function evaluations, final cost, quantum and classical states, cost history, and elapsed time.

## Limitations

The wrapper recovers the normalized quantum state using the solver's scaling factor. A zero factor makes that state unavailable in the report. Convergence depends on ansatz expressivity, initialization, condition number, and optimization budget. `local_ht` is generally more expensive to simulate. The advanced `epsilon` option in `run()` sets a local cost target. `Cost Target Reached` reports whether that target was reached while COBYLA completes normally. The solver uses the UnitaryLab default backend.

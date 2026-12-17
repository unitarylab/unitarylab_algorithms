# Schrödingerized Linear Solver

## Parameters

- `A`: Real symmetric positive-definite coefficient matrix. Non-power-of-two dimensions are padded internally.
- `b`: Finite, nonzero right-hand-side vector.
- `epsilon`: Requested relative residual in `(0, 1)`; default `1e-5`.
- `n_p`: Number of p-register qubits; default `11`.
- `smoothness`: Initial envelope type: `c2`, `c4`, `c6`, or `cinf`; default `c6`.
- Python callers can optionally specify `backend`, `device`, and `dtype`. Omitting `backend` uses the default from `Circuit.execute()`; for example, use `backend="numpy"` for CPU execution.

> **Summary**: This solver maps a real SPD linear system to Schrödingerized evolution, builds Nagy block encodings, applies QSVT evolution, and recovers an approximation of the solution from a selected p-grid point.

---

## Workflow

1. Validate the real SPD system and pad its dimension to a power of two when needed.
2. Construct the Nagy block encoding of the matrix and the frequency operator.
3. Select the Schrödingerization grid and smooth input envelope.
4. Synthesize even and odd QSVT phase sequences for the encoded evolution.
5. Execute the circuit with `Circuit.execute()` and recover the solution at the selected p-grid point.
6. Report the measured relative residual without applying a classical residual correction.

## Mathematical idea

For an SPD system `Ax=b`, the algorithm embeds the inverse problem into a Schrödingerized evolution. The p-register discretizes an auxiliary coordinate, while the matrix and frequency terms are represented by Nagy block encodings. QSVT approximates the evolution polynomial; the recovered amplitude at an admissible p value yields the solution estimate.

## Resources and constraints

- The input must be real, symmetric, and positive definite.
- The circuit uses `n + n_p + 7` qubits, where `n = ceil(log2(dim(A)))`.
- Increasing `n_p` improves p-grid resolution but increases statevector memory exponentially.
- Numerical construction uses NumPy and SciPy; simulation also requires the selected UnitaryLab backend's dependencies.

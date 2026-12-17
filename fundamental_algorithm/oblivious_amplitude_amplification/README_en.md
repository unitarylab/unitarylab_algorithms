# Oblivious Amplitude Amplification

## Overview

Oblivious Amplitude Amplification (OAA) amplifies the zero-ancilla good block of an LCU block encoding. Unlike ordinary amplitude amplification, its reflections identify the block subspace and do not depend on a particular data-state preparation circuit.

For $A=\sum_j\alpha_jP_j$ and $s=\sum_j|\alpha_j|$, UnitaryLab `LCU` constructs

$$W|0^l\rangle|\psi\rangle=|0^l\rangle\frac{A|\psi\rangle}{s}+|\mathrm{bad}\rangle.$$

OAA applies the zero-block reflection $S_0$ through the iterate $Q=-WS_0W^\dagger S_0$.

## Parameters

| Parameter | Meaning | Default |
|---|---|---:|
| `pauli_terms` | Comma-separated equal-length Pauli strings | `ZX,XZ,XX,ZZ` |
| `coefficients` | Corresponding real coefficients | `0.5,0.5,0.5,0.5` |
| `reps` | Number of OAA iterations | `1` |
| `shots` | `0` disables sampling; otherwise sample count | `4096` |
| `seed` | Sampling random seed | `42` |

## Usage

```python
from algorithms import ObliviousAmplitudeAmplificationAlgorithm

result = ObliviousAmplitudeAmplificationAlgorithm().run(
    pauli_terms="ZX,XZ,XX,ZZ",
    coefficients="0.5,0.5,0.5,0.5",
    reps=1,
    shots=4096,
    seed=42,
)
```

Advanced Python callers may use `run_oaa(..., psi=state)` or `analyze(...)` with a custom normalized data state. The frontend uses the dimension-matched $|0\cdots0\rangle$ state.

## Standard OAA promise

The exact two-dimensional rotation law requires $A^\dagger A=c^2I$. With $\sin\theta=c/s$, the predicted probability after $r$ iterations is $p_r=\sin^2((2r+1)\theta)$. The implementation reports whether this promise is satisfied. Nonconforming operators can still be simulated, but no exact standard-OAA amplification guarantee is claimed; this implementation is not Robust OAA.

## Outputs and limitations

Outputs include exact probabilities before and after OAA, sampled and predicted probabilities, conditional-state fidelity, LCU scale, proportional-unitary scale, repetition count, and register widths. Full states and the executed circuit remain in the returned `result` dictionary instead of the text report.

The requested number of iterations is executed, while the SVG shows one representative OAA iteration to keep the diagram manageable. Missing optional `pylatexenc` only disables drawing. OAA probabilities are periodic, so additional iterations may reduce success. A single nonzero Pauli term has no block ancilla and must use `reps=0`. Simulation uses an ideal NumPy statevector and scales exponentially with qubit count.

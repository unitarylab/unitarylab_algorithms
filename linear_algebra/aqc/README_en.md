# AQC-QSVT Linear Solver

## Parameter Settings

- `n`: Qubit count of the demonstration system; its matrix dimension is $N=2^n$, from 1 to 6, default 2.
- `T`: Discrete adiabatic steps. `0` selects $\max(4,2\lceil\kappa\rceil)$. An explicit value must be even and at least 2.
- `p`: Adiabatic schedule parameter greater than 1; default 1.4.

> **Summary**: The solver performs discrete AQC, coherently filters the AQC-success branch with QSVT, and postselects a solution to $Ax=b$.

---

## Table of Contents

- [Execution Flow](#execution-flow)
- [Core Idea](#core-idea)
- [Mathematical Principles](#mathematical-principles)
- [Algorithm Steps](#algorithm-steps)
- [Complexity and Circuit Recording](#complexity-and-circuit-recording)
- [Dependencies and Scope](#dependencies-and-scope)

---

## Execution Flow

1. Generate a fixed-seed Hermitian demonstration matrix and right-hand side.
2. Prepare the block encoding and $|b\rangle$; non-Hermitian inputs use Hermitian dilation.
3. Build $T$ discrete AQC steps and mark the AQC-success branch.
4. Construct, synthesize, and validate an even QSVT filtering polynomial.
5. Apply QSVT to the AQC endpoint block encoding, then postselect and rescale the solution.
6. Report residual, probabilities, QSVT degree, phase error, and timing.

---

## Core Idea

This update adds QSVT filtering after the discrete AQC path. An ancillary flag preserves the AQC-success predicate, then an even polynomial based on a spectral-gap bound suppresses unwanted auxiliary branches.

---

## Mathematical Principles

At AQC step $k$, the schedule uses $s=k/T$ and $f(s)$. QSVT uses $\delta\geq1/(\sqrt{2}\kappa)$ to form an even polynomial with $\epsilon=10^{-10}$. The local phase solver converts Chebyshev coefficients to QSP phases and validates coefficient $L_1$ error.

For non-Hermitian matrices, the solver uses $\begin{pmatrix}0&A\\A^\dagger&0\end{pmatrix}$ and selects the original sector at readout.

---

## Algorithm Steps

1. Validate finite power-of-two inputs and numerical nonsingularity.
2. Build a block encoding of $A$ and a state-preparation unitary for $|b\rangle$.
3. Execute $T$ discrete AQC blocks and mark the success predicate.
4. Synthesize and validate QSVT phases, then apply the filter circuit.
5. Postselect, normalize, and recover solution scale.
6. Calculate residual, classical-reference error, and success probabilities.

---

## Complexity and Circuit Recording

The statevector simulation explicitly represents $2^{n+7}$ amplitudes and is intended for small validation cases. QSVT degree depends on condition number and filtering precision. When estimated main-circuit depth exceeds 10, the full SVG is skipped; the executable `Circuit` and resource summary are still returned.

---

## Dependencies and Scope

- Requires NumPy, SciPy, and UnitaryLab only. QSP phase synthesis is local and imports neither `zihao` nor `simulation_group`.
- Dense SVD, full statevectors, and postselection mean this is not evidence of quantum speedup.
- A fixed `T` cannot guarantee nonzero postselection for every input; use a larger even `T` when needed.
- Missing optional `pylatexenc` skips only SVG export, not solving or text output.

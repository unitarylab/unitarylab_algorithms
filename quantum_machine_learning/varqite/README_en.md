# Variational Quantum Imaginary Time Evolution (VarQITE)

## Parameter Settings

- `qubits`: Number of MaxCut graph vertices and circuit qubits; 2–12, default `4`.
- `steps`: Number of VarQITE Euler parameter updates; non-negative integer, default `120`.
- `delta_tau`: Candidate imaginary-time step per update; finite positive number, default `0.2`.
- `readout_shots`: Final-state measurement shots; positive integer, default `4096`.
- `backend`: UnitaryLab simulation backend, `numpy` or `torch`; default `numpy`.

The wrapper fixes the following advanced settings to keep the frontend concise:

| Option | Fixed value | Purpose |
|---|---:|---|
| `graph_seed` | `0` | Controls the default NWS-style graph and its edge weights. |
| `seed` | `42` | Controls final-readout randomness. |
| `schedule` | `constant` | Uses a constant candidate imaginary-time step. |
| `rcond` | `0.01` | Relative singular-value threshold for truncated SVD. |
| `max_parameter_step` | `0.2` | Bounds a single parameter displacement in each Euler update. |
| `shots` | `None` | Uses exact statevector expectations during training. |
| `all_pairs` | `True` | Uses one ZY Pauli generator for every vertex pair. |

> **Summary**: VarQITE evolves a ZY-Pauli variational ansatz in imaginary time, concentrating probability on low-energy MaxCut bitstrings.

---

## Table of Contents

- [Execution Flow](#execution-flow)
- [Core Idea](#core-idea)
- [Mathematical Principles](#mathematical-principles)
- [Algorithm Steps](#algorithm-steps)
- [Quantum Advantage](#quantum-advantage)
- [Complexity Analysis](#complexity-analysis)
- [Applications and Impact](#applications-and-impact)
- [Dependencies and Scope](#dependencies-and-scope)

---

## Execution Flow

1. Build a reproducible weighted NWS-style MaxCut graph with a local random-number generator; NetworkX is not required.
2. Start from the all-Hadamard state and construct an all-pairs ZY-Pauli ansatz.
3. Execute UnitaryLab statevector circuits to evaluate MaxCut energy, variance, and the imaginary-time force.
4. Assemble the McLachlan matrix with parameter shifts and solve for the update direction with truncated SVD.
5. Apply bounded Euler updates and sample the optimized final state `readout_shots` times.
6. Export MaxCut diagnostics, a text report, and a convergence plot; the final-ansatz SVG is optional.

---

## Core Idea

VarQITE maps non-unitary imaginary-time evolution to the tangent space of a parameterized quantum state. Rather than applying $\exp(-\tau H)$ directly, it adjusts ansatz parameters to follow the imaginary-time trajectory toward lower energy. For MaxCut, lower-energy bitstrings correspond to larger cut weights, so final sampling tends toward better graph partitions.

---

## Mathematical Principles

For a positive-weight MaxCut graph, the Hamiltonian is

$$
H=\sum_{(i,j)\in E}\frac{w_{ij}}{2}(Z_iZ_j-I).
$$

If an edge's endpoints belong to different partitions, $Z_iZ_j$ has eigenvalue $-1$ and the edge contributes $-w_{ij}$. Thus the ground-state energy is the negative optimal-cut weight.

The ansatz applies $U_a(\theta_a)=\exp(-i\theta_aP_a)$, where each $P_a$ contains one $Z$, one $Y$, and identities elsewhere. McLachlan projection yields $G\dot{\theta}=D$. Energy-centered correlations define $D$; positive and negative $\pi/4$ parameter shifts define $G$; truncated SVD suppresses ill-conditioned directions before the Euler update.

---

## Algorithm Steps

1. Construct the weighted MaxCut graph, $Z_iZ_j$ observables, and diagonal energy table.
2. Generate the all-pairs ZY-Pauli ansatz and prepare its zero-parameter initial state.
3. Evaluate probabilities, energy, variance, and the imaginary-time force.
4. Apply positive and negative parameter shifts to assemble the McLachlan matrix $G$.
5. Solve the parameter velocity with truncated SVD.
6. Update parameters with an Euler step bounded by `max_parameter_step`.
7. Sample the final state to obtain the best bitstring, partition, and MaxCut value.
8. Produce exact-imaginary-time diagnostics, a convergence plot, and a text report.

---

## Quantum Advantage

| Task | Classical methods | Role of VarQITE |
|---|---|---|
| Approximate MaxCut | Exhaustive search, integer programming, local search, or heuristics | Encodes the cut objective as quantum-state energy and explores low-energy regions with a shallow parameterized circuit. |
| Ground-state preparation | Direct diagonalization or classical imaginary-time matrix evolution | Approximates imaginary-time trajectories with parameterized quantum states for NISQ workflow studies. |

This educational ideal simulation does not establish a universal speedup over classical MaxCut or imaginary-time methods.

---

## Complexity Analysis

For $n$ vertices and the all-pairs ansatz, the parameter count is $p=\binom{n}{2}=O(n^2)$. Each update uses approximately $2p+1$ circuit evaluations, so parameter shifting requires $O(\text{steps}\,n^2)$ circuit executions. The matrix $G$ requires $O(p^2)$ storage, while truncated SVD adds polynomial classical cost. Since the implementation explicitly maintains energies and probabilities for $2^n$ computational states, it is intended for small experiments with 2–12 qubits.

---

## Applications and Impact

- Demonstrates variational imaginary-time evolution for MaxCut, Ising optimization, and ground-state preparation.
- Provides a reference for parameter shifts, McLachlan projection, truncated SVD, and hybrid quantum-classical updates.
- Supports experiments on finite sampling, alternative ansatz choices, and step schedules for low-energy-state preparation.

---


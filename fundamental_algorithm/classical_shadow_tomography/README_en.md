# Classical Shadow Tomography

## Parameter Settings

- `pauli_samples` is the number of local Pauli snapshots. Default is `4000`.
- `clifford_samples` is the number of global Clifford snapshots. Default is `1000`.
- `pauli_groups` is the Pauli median-of-means group count. Default is `2`.
- `clifford_groups` is the Clifford median-of-means group count. Default is `10`.
- `seed` is the nonnegative random seed. Default is `552`.
- `error` is the positive absolute error used in the sufficient sample bound. Default is `0.2`.
- `delta` is the failure probability used in the bound, strictly between zero and one. Default is `0.01`.

Each group count must lie between one and its snapshot count.

> **Summary** Given sample counts, group counts and a random seed, the algorithm applies local Pauli and uniform global Clifford measurements to a Bell state, and outputs reconstructed matrices, ZZ estimates, sufficient sample bounds, elapsed time and representative circuit diagrams.

---

## Table of Contents

- [Execution Flow](#execution-flow)
- [Core Idea](#core-idea)
- [Mathematical Principles](#mathematical-principles)
- [Algorithm Steps](#algorithm-steps)
- [Quantum Advantage](#quantum-advantage)
- [Complexity Analysis](#complexity-analysis)
- [Applications and Impact](#applications-and-impact)

---

## Execution Flow

1. **Local Pauli sampling** prepares the Bell state and executes randomly rotated measurement circuits.
2. **Global Clifford sampling** draws uniformly from the exact two-qubit Clifford group and executes the corresponding circuits.
3. **Reconstruction and estimation** averages the inverted snapshots and applies the median-of-means estimator to ZZ.
4. **Output** writes the result text and one representative circuit diagram from each ensemble.

---

## Core Idea

A classical shadow retains the random measurement setting and the bitstring observed in one shot. The setting tells us how the premeasurement circuit rotated the state, and the bitstring identifies the projector sampled after that rotation. Applying the inverse measurement channel to this record gives an estimator for the original state. A collection of records can therefore be reused to estimate several observables.

The demo prepares the same Bell state for both measurement ensembles. Each local Pauli circuit rotates the two qubits independently before sampling. A global Clifford circuit can also entangle them. Their inversion formulas and sample bounds differ, while both target the same Bell-state density matrix and ZZ expectation.

---

## Mathematical Principles

### Snapshot reconstruction

For a local Pauli setting with single-qubit rotations $U_i$ and measured bits $b_i$, the snapshot is

$$
\hat\rho_{\mathrm{P}} = \bigotimes_i(3 U_i^\dagger |b_i\rangle\langle b_i| U_i - I).
$$

For a global Clifford $U$ on a system of dimension $d=2^n$, it is

$$
\hat\rho_{\mathrm{C}} = (d+1)U^\dagger |b\rangle\langle b|U - I.
$$

Both ensembles satisfy $\mathbb{E}[\hat\rho]=\rho$. The local rotation $HS$ measures $-Y$, so the estimator uses the corresponding signs for $Y$.

### Observable estimation

Take the median of the group means of $\mathrm{Tr}(O\hat\rho)$. Groups have equal length and any remaining snapshots are omitted from this estimator. For the prepared state $(|00\rangle-|11\rangle)/\sqrt{2}$, the exact ZZ expectation is $1$.

---

## Algorithm Steps

1. Set the seed and compute theoretical sample bounds from `error` and `delta`.
2. Draw independent local bases or a uniform global Clifford for each snapshot.
3. Compose the Bell-state preparation and basis rotation in a UnitaryLab circuit and sample the computational basis.
4. Apply the appropriate inverse measurement channel and average all snapshots.
5. Calculate median-of-means ZZ estimates and compare both reconstructions with the exact state.
6. Save the result and representative circuits.

---

## Quantum Advantage

| Task | Conventional approach | Classical shadow |
| --- | --- | --- |
| Estimate many specified low-weight Pauli observables | Measure each observable with its own setting | Reuse the same randomized shots to estimate all listed observables |
| Reconstruct the full density matrix | Store $4^n$ matrix entries | The same $4^n$ entries are needed for dense output |

The sufficient sample bound for many local observables grows logarithmically in the number of requested observables for fixed shadow norm. This describes measurement reuse and does not establish a simulator runtime speedup.

---

## Complexity Analysis

- **Qubits** are fixed at two in the Bell-state demo. The lower-level mixed-state helpers can use an additional $n$ purification qubits for an $n$-qubit target.
- **Measurement shots** total `pauli_samples + clifford_samples`. The simulator groups identical settings before sampling.
- **Reconstruction** uses $O(4^n)$ storage for each dense output matrix. The exact Clifford enumeration is supported for one and two qubits, whose projective groups have 24 and 11,520 elements.

---

## Applications and Impact

- Estimate Pauli correlators in small quantum systems.
- Reuse randomized measurements to compare candidate observables.
- Compare local and global ensembles using known states. At finite sample sizes, the reconstructed matrices can have negative eigenvalues and the ZZ estimates can fall outside $[-1,1]$.

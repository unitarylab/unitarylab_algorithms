# Qubitization Quantum Phase Estimation

## Overview

This module implements QPE based on an LCU block encoding and a qubitization walk. For a real Pauli Hamiltonian $H=\sum_j a_jP_j$, let $s=\sum_j|a_j|$. The QPE phase is mapped to energy through

$$E=E_{\mathrm{offset}}+s\cos(2\pi\phi).$$

The built-in H₂ example contains four system qubits and fifteen Pauli terms.

## Workflow

1. Validate and combine Pauli terms, absorbing coefficient signs into Pauli unitaries.
2. Build a PREPARE–SELECT–PREPARE† block encoding with UnitaryLab `LCU`.
3. Combine the encoding with a label-register zero reflection to form the qubitization walk.
4. Run `standard` or reflection-optimized QPE.
5. Convert phase probabilities to energies and compare with an exact dense-matrix baseline.

## Parameters

| Parameter | Meaning | Default |
|---|---|---:|
| `problem_type` | `h2` or `custom` | `h2` |
| `terms` | JSON Pauli terms for custom mode | empty |
| `phase_bits` | QPE phase-register width | `5` |
| `initial_basis` | Initial computational basis; empty selects the preset | empty |
| `method` | `standard` or `optimized` | `optimized` |
| `shots` | `0` for exact probabilities, otherwise sample count | `0` |
| `seed` | Finite-shot random seed | `42` |
| `energy_offset` | Additive energy shift | `0.0` |

Custom terms use JSON such as `[["ZI", -0.7], ["IZ", -0.7], ["XX", 0.3]]`. All Pauli strings must have the same length and contain only `I`, `X`, `Y`, and `Z`.

## Usage

```python
from algorithms import QubitizationQPEAlgorithm

result = QubitizationQPEAlgorithm().run(
    problem_type="custom",
    terms='[["Z", -1.0]]',
    phase_bits=3,
    initial_basis=0,
    method="optimized",
    shots=0,
)
print(result["QPE Ground Candidate"])
```

Advanced Python users can call `block_encoding`, `build_qpe`, `run_qpe`, `build_unitary_qpe`, `run_unitary_qpe`, and `exact_ground_energy` directly. General unitary matrices and UnitaryLab circuits are intentionally kept out of the JSON frontend.

## Standard and optimized circuits

For $t$ phase qubits, standard QPE uses $2^t-1$ controlled walk calls. The optimized construction uses one controlled walk, $2^{t-1}-1$ uncontrolled walks, and $2(t-1)$ controlled reflections. The optimized identity is valid for the internally constructed qubitization walk. A general unitary should use standard QPE unless an appropriate Hermitian reflection is supplied.

## Outputs and limitations

Outputs include phase and energy distributions, the exact baseline, a QPE ground-energy candidate, its probability and absolute error, block-zero probability, register widths, and walk-call statistics. Text output is always saved. Missing optional `pylatexenc` only disables SVG drawing.

The largest probability peak is not automatically the ground state; visibility depends on initial-state overlap. Increasing `phase_bits` improves resolution but rapidly increases simulation cost. The exact dense baseline is limited to ten system qubits, the statevector guard defaults to twenty total qubits, and direct dense-unitary validation is limited to eight target qubits. Finite shots model sampling only and do not include hardware noise.

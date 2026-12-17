# Quantum Support Vector Machine (QSVM)

## Parameter Settings

- `dataset` (default `""`) selects the built-in Gaussian or Iris dataset. For custom training data, leave it empty.
- `feature_map` (default `""`) selects `bloch` or `pauli_zz`. The automatic choice is Bloch for Gaussian and custom data, and Pauli ZZ for Iris.
- `num_qubits` (default `0`) infers the circuit width. A positive value must match the inferred width.
- `reps` (default `2`) sets the number of Pauli ZZ layers.
- `c` (default `1.0`) is the positive soft-margin penalty.
- `shots` (default `0`) selects exact statevector fidelity at zero and sampled overlap at positive values.
- `seed` (default `0`) controls overlap sampling.
- `train_data`, `train_labels`, `test_data`, `test_labels`, `predict_data`, and `predict_labels` (all default to `None`) accept prepared features and labels through the Python API. Supply training and test arrays with their corresponding labels. Prediction labels are optional. All features use the same preprocessing and have the same width.

> **Summary** — Map samples to quantum states, compute their fidelity kernel, and fit a classical binary SVM.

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

Run the Gaussian demo with Python from the repository root. The classical fit requires scikit-learn.

    python -m algorithms.quantum_machine_learning.quantum_support_vector_machine.algorithm

Use `QuantumSupportVectorMachineAlgorithm().run(dataset="iris")` for the built-in Iris split. Its two petal features use a Min–Max scaler fitted on the training set. Transform new raw Iris features with the returned `preprocessor` before passing them to the fitted model.

---

## Core Idea

The squared overlap of two quantum feature states measures similarity. The classical SVM uses that similarity to fit a soft-margin decision boundary. Inference computes overlaps against the support vectors.

---

## Mathematical Principles

For the encoded state |φ(x)⟩ = U(x)|0…0⟩, the kernel is K(x, y) = |⟨φ(x)|φ(y)⟩|². The sampled mode estimates it from the all-zero frequency of the compute-uncompute circuit. The Bloch map encodes successive feature pairs with RX(πx₂q) and RZ(πx₂q₊₁). The Pauli ZZ map applies H, Z rotations of angle 2xq, and ZZ terms of angle 2(π−xq)(π−xr) for all pairs in each layer.

---

## Algorithm Steps

1. Validate the features and two class labels, then construct the feature encoding.
2. Compute the exact or sampled training kernel matrix. Symmetrize the sampled matrix.
3. Fit the SVM, reuse the training matrix to score training samples, and score optional test or prediction data.
4. Return the matrix, scores, accuracies, support indices, coefficients, fitted model, and sample overlap circuit. Export a text summary and an SVG circuit diagram when pylatexenc is available.

---

## Quantum Advantage

The quantum circuit gives an explicit feature map for kernel classification. This example measures classification accuracy and kernel behavior on a simulator. Establishing a speedup would require a separate comparison that accounts for feature preparation, sampling, and classical training costs.

---

## Complexity Analysis

For m samples and n qubits, the exact mode prepares m statevectors of size 2ⁿ and forms m² inner products. The sampled training mode estimates all m² pairs using the configured shots per circuit. The Bloch feature map uses O(n) gates, while a full Pauli ZZ map uses O(reps · n²) gates.

---

## Applications and Impact

The package demonstrates quantum-kernel binary classification. Custom data and both kernel modes can be used to compare feature maps and sampling budgets.

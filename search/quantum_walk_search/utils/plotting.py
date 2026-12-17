"""Render the display-only overview circuit and measurement charts."""
from __future__ import annotations

import math
import os
from pathlib import Path
from typing import Any, Sequence

import numpy as np


def _write_visuals(
    simulation: Any,
    initial: np.ndarray,
    probabilities: np.ndarray,
    samples: np.ndarray,
    marked: Sequence[int],
    graph_name: str,
    output: Path,
    full: bool,
) -> dict[str, str]:
    from unitarylab import Circuit, ClassicalRegister, Register
    import matplotlib

    output.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str((output / ".matplotlib").resolve()))
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    qubit_count = int(math.log2(len(initial)))
    qubits = list(range(qubit_count))
    quantum = Register("q", qubit_count)
    classical = ClassicalRegister("vertex", qubit_count)
    overview = Circuit(quantum, classical, name=f"CTQW search: {graph_name}")
    direction = np.eye(1, len(initial), dtype=complex)[0] - initial
    direction /= np.linalg.norm(direction)
    prepare = Circuit(qubit_count, name="Prepare |s_G>")
    prepare.unitary(
        np.eye(len(initial)) - 2.0 * np.outer(direction, direction.conj()),
        target=qubits,
    )
    evolve = Circuit(qubit_count, name="U_H(t) = exp(-iHt)")
    evolve.append(simulation.circuit, target=qubits)
    overview.append(prepare, target=qubits)
    overview.append(evolve, target=qubits)
    overview.measure(quantum[:], classical[:])
    circuit_path = output / "quantum_walk_circuit.png"
    overview.draw(filename=str(circuit_path), title=f"CTQW search: {graph_name}")
    artifacts = {"circuit_diagram": str(circuit_path.resolve())}
    if full:
        expanded = output / "quantum_walk_circuit_expanded.png"
        simulation.circuit.decompose(n=1).draw(
            filename=str(expanded),
            title=f"CTQW Hamiltonian simulation gates: {graph_name}",
        )
        artifacts["expanded_circuit_diagram"] = str(expanded.resolve())

    vertices = np.arange(len(probabilities))
    mask = np.isin(vertices, marked)
    sampled = np.bincount(samples, minlength=len(probabilities))[
        : len(probabilities)
    ] / len(samples)
    figure, axis = plt.subplots(figsize=(9.0, 4.8))
    axis.bar(
        vertices[~mask],
        probabilities[~mask],
        color="#2563eb",
        alpha=0.82,
        label="unmarked vertex",
    )
    axis.bar(
        vertices[mask],
        probabilities[mask],
        color="#ef4444",
        alpha=0.82,
        label="marked vertex",
    )
    axis.plot(
        vertices,
        sampled,
        color="#111827",
        marker="o",
        linestyle="none",
        label="sampled frequency",
    )
    axis.set(
        title=f"Vertex measurement evidence: {graph_name}",
        xlabel="Vertex",
        ylabel="Probability",
        xticks=vertices,
        ylim=(0.0, min(1.0, max(0.05, float(np.max(probabilities)) * 1.18))),
    )
    axis.legend()
    figure.tight_layout()
    chart = output / "measurement_distribution.png"
    figure.savefig(chart, dpi=160)
    plt.close(figure)
    artifacts["measurement_chart"] = str(chart.resolve())
    return artifacts

"""Serialize and print already computed quantum-walk results."""
import json
from pathlib import Path
from typing import Any


def print_summary(result: Any, elapsed: float, output: Path) -> None:
    top = ", ".join(f"{key}:{value}" for key, value in list(result.counts.items())[:6])
    circuit = result.circuit_summary
    print(f"""Quantum Walk Search
Graph: {result.graph_name}; vertices: {result.num_vertices}; marked: {result.marked_vertices}
Backend: numpy (CPU); method: {result.method}; steps: {result.simulation_steps}
Success probability: simulated={result.success_probability:.4%}; sampled={result.sampled_success_probability:.4%} ({result.measured_marked_count}/{result.shots})
Exact reference: {result.exact_probability_at_time:.4%}; simulation error: {result.simulation_probability_error:.4%}
Most frequent outcomes: {top}
Circuit: {circuit['num_qubits']} qubits; depth={circuit['depth']}; size={circuit['size']}
Total runtime (excluding imports): {elapsed:.6f} s
Result JSON: {(output / 'result.json').resolve()}""")
    for label, path in result.artifacts.items():
        print(f"{label}: {path}")


def write_result_json(result: Any, output: Path) -> None:
    (output / "result.json").write_text(
        json.dumps(result.to_dict(), ensure_ascii=False, indent=2), encoding="utf-8"
    )

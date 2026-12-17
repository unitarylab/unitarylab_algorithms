"""Save already constructed backtracking circuits and measurement evidence."""
import os
from pathlib import Path
from typing import Any


class CircuitArtifacts:
    """Collect rendered circuits, QASM files, and output warnings."""

    def __init__(self, output_dir: Path):
        output_dir.mkdir(parents=True, exist_ok=True)
        os.environ.setdefault("MPLCONFIGDIR", str((output_dir / ".matplotlib").resolve()))
        self.output_dir = output_dir
        self.artifacts: dict[str, str] = {}
        self.warnings: list[str] = []

    def record(self, key: str, filename: str, circuit: Any, title: str) -> None:
        path = self.output_dir / filename
        circuit.draw(filename=str(path), title=title)
        self.artifacts[key] = str(path.resolve())

    def qasm(self, key: str, filename: str, circuit: Any) -> None:
        path = self.output_dir / filename
        try:
            circuit.to_qasm_file(str(path), transpile=True)
        except (TypeError, ValueError) as exc:
            circuit.to_qasm_file(str(path), transpile=False)
            self.warnings.append(
                f"{key}: native-basis transpilation failed; exported high-level OpenQASM 3 instead ({type(exc).__name__}: {exc})"
            )
        self.artifacts[key] = str(path.resolve())

    def finish(self, evidence: Any, phase_bits: int, shots: int, threshold: float) -> dict[str, str]:
        if evidence and evidence.phase_counts:
            import matplotlib

            matplotlib.use("Agg")
            import matplotlib.pyplot as plt

            labels = sorted(evidence.phase_counts)
            values = [evidence.phase_counts[label] for label in labels]
            figure, axis = plt.subplots(figsize=(10, 4.8))
            axis.bar(
                labels,
                values,
                color=[
                    "#ef4444" if label == "0" * phase_bits else "#2563eb"
                    for label in labels
                ],
            )
            axis.axhline(
                shots * threshold,
                color="#111827",
                linestyle="--",
                label=f"threshold {threshold:.3f} = {shots * threshold:.1f} counts",
            )
            axis.set(
                title="Root-subtree QPE measurement evidence",
                xlabel="Phase-register outcome",
                ylabel="Counts",
            )
            axis.tick_params(axis="x", rotation=45)
            axis.legend()
            figure.tight_layout()
            path = self.output_dir / "qpe_measurement_histogram.png"
            figure.savefig(path, dpi=160)
            plt.close(figure)
            self.artifacts["measurement_histogram"] = str(path.resolve())
        if self.warnings:
            path = self.output_dir / "qasm_export_warnings.txt"
            path.write_text("\n".join(self.warnings) + "\n", encoding="utf-8")
            self.artifacts["qasm_export_warnings"] = str(path.resolve())
        return self.artifacts

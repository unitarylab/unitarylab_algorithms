"""Write and print completed backtracking results."""
import json
from pathlib import Path
from typing import Any


def write_result_files(result: Any, output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "result.json").write_text(
        json.dumps(result.to_dict(), ensure_ascii=False, indent=2), encoding="utf-8"
    )
    evidence = [
        f"- prefix `{item.prefix}` — {item.method}: exists=`{item.exists}`, P(phase=0)=`{item.zero_phase_probability}`, zero count=`{item.zero_phase_count}/{item.shots}`"
        for item in result.evidence
    ]
    artifacts = [f"- {key}: `{value}`" for key, value in result.artifacts.items()]
    report = [
        f"# Quantum Backtracking Report: {result.problem}",
        "",
        f"- Exists: `{result.exists}`",
        f"- Solution path: `{result.solution_path}`",
        f"- Business assignment: `{result.solution_assignment}`",
        "",
        "## Measurement evidence",
        "",
        *evidence,
        "",
        "## Resource report",
        "",
        "```json",
        json.dumps(result.resource_report, ensure_ascii=False, indent=2),
        "```",
        "",
        "## Circuit artifacts",
        "",
        *artifacts,
    ]
    (output_dir / "report.md").write_text("\n".join(report) + "\n", encoding="utf-8")


def print_backtracking_summary(
    result: Any, *, load_seconds: float, solve_seconds: float, output_dir: Path
) -> None:
    root = next(
        (
            item
            for item in result.evidence
            if not item.prefix and item.method == "controlled-W QPE"
        ),
        None,
    )
    assignment = json.dumps(result.solution_assignment, ensure_ascii=False)
    print(f"""Quantum Backtracking Search
Problem: {result.problem}
Solution exists: {result.exists}
Solution path: {result.solution_path}
Business assignment: {assignment}""")
    if root:
        measured = root.zero_phase_count / root.shots
        print(
            f"Root QPE evidence: exact P(phase=0)={root.zero_phase_probability:.4%}; sampled={measured:.4%} ({root.zero_phase_count}/{root.shots}); threshold={root.threshold:.4%}"
        )
    print(f"Detection records: {len(result.evidence)}")
    resources = result.resource_report
    if "W_expanded" in resources:
        walk = resources["W_expanded"]
        print(
            f"Expanded W: {walk['num_qubits']} qubits; depth={walk['depth']}; size={walk['size']}"
        )
    if "QPE" in resources:
        qpe = resources["QPE"]
        print(
            f"QPE: {qpe['num_qubits']} qubits; depth={qpe['depth']}; size={qpe['size']}; controlled-W calls={resources['QPE_controlled_W_applications']}"
        )
    print(f"Problem loading: {load_seconds:.6f} s")
    print(f"Solving, sampling and output: {solve_seconds:.6f} s")
    print(f"Total (excluding imports): {load_seconds + solve_seconds:.6f} s")
    print(f"Result JSON: {(output_dir / 'result.json').resolve()}")
    print(f"Readable report: {(output_dir / 'report.md').resolve()}")
    for label, path in result.artifacts.items():
        print(f"{label}: {path}")

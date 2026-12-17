"""Export NEGF circuit diagrams and OpenQASM files."""
from pathlib import Path


def export_circuits(circuits, save_circuit, log):
    """Save computed circuits using the caller's existing output hooks."""
    circuit_paths = []
    qasm_paths = []
    qasm_export_errors = []
    for j, circuit in enumerate(circuits):
        name = "negf_circuit" if j == 0 else f"negf_circuit_{j + 1}"
        circuit_path = save_circuit(circuit, name=name)
        circuit_paths.append(circuit_path)
        path = Path(circuit_path).with_suffix(".qasm")
        try:
            qasm = circuit.to_qasm2(transpile=True)
        except NotImplementedError as exc:
            qasm_export_errors.append({"circuit": name, "reason": str(exc)})
            log(f"  QASM2 未导出（{name}）：{exc}")
            continue
        path.write_text(qasm, encoding="utf-8")
        qasm_paths.append(str(path))
        log(f"  QASM2 circuit saved: {path}")

    return circuit_paths, qasm_paths, qasm_export_errors

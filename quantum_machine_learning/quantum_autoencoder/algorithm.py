"""Quantum autoencoder for four-qubit domain-wall data using UnitaryLab."""

from __future__ import annotations

from numbers import Integral
from pathlib import Path
from time import perf_counter
from typing import Any

import numpy as np

from unitarylab import Circuit
from unitarylab.library.qml.engine.gradients import parameter_shift_gradient

try:
    from ...algo_base import BaseAlgorithm
except ImportError:
    import sys

    _algorithms_dir = str(Path(__file__).resolve().parents[2])
    if _algorithms_dir not in sys.path:
        sys.path.insert(0, _algorithms_dir)
    from algo_base import BaseAlgorithm


DOMAIN_WALL = ((0, 0, 1, 1), (0, 0, 0, 1), (0, 1, 1, 1))
PRETRAINED = (
    1.5227, 0.3588, 0.6905, 1.4777, 1.5718,
    1.5615, 1.5414, 0.6021, 0.1254, 0.9903,
)


def _nonnegative_integer(value: int | str, name: str) -> int:
    if isinstance(value, str):
        try:
            value = int(value)
        except ValueError as exc:
            raise ValueError(f"{name} must be a nonnegative integer.") from exc
    if isinstance(value, bool) or not isinstance(value, Integral) or value < 0:
        raise ValueError(f"{name} must be a nonnegative integer.")
    return int(value)


def _sample_indices(result, shots: int, rng: np.random.Generator) -> np.ndarray:
    seed = int(rng.integers(0, 2**31 - 1))
    samples = result.sample(shots=shots, seed=seed)
    return np.fromiter((int(bits, 2) for bits in samples), dtype=np.intp, count=shots)


class _DomainWallAutoencoder:
    """Variational encoder, loss measurements and reset-based decoder."""

    input_qubits = 4
    code_qubits = 2
    trash_qubits = input_qubits - code_qubits
    weight_count = (input_qubits + 1) * trash_qubits
    test_qubit = input_qubits + trash_qubits

    def encoder(self, weights) -> Circuit:
        circuit = Circuit(self.input_qubits, name="encoder")
        for layer in range(self.trash_qubits):
            for qubit in range(self.input_qubits):
                circuit.ry(float(weights[layer * self.input_qubits + qubit]), qubit)
            for qubit in range(self.input_qubits - 1):
                circuit.cx(qubit, qubit + 1)
        for offset in range(self.trash_qubits):
            angle = weights[self.trash_qubits * self.input_qubits + offset]
            circuit.ry(float(angle), self.code_qubits + offset)
        return circuit

    def encoded_circuit(self, data, encoder: Circuit, qubits: int, name: str) -> Circuit:
        circuit = Circuit(qubits, name=name)
        for qubit, bit in enumerate(data):
            circuit.ry(np.pi * bit, qubit)
        circuit.append(encoder, target=list(range(self.input_qubits)))
        return circuit

    def loss_circuit(self, data, weights, kind: str) -> Circuit:
        encoder = self.encoder(weights)
        if kind == "z":
            return self.encoded_circuit(data, encoder, self.input_qubits, "local_z_loss")

        circuit = self.encoded_circuit(data, encoder, self.test_qubit + 1, "swap_test_loss")
        swap = Circuit(2)
        swap.swap(0, 1)
        circuit.h(self.test_qubit)
        for offset in range(self.trash_qubits):
            circuit.append(
                swap,
                target=[self.code_qubits + offset, self.input_qubits + offset],
                control=self.test_qubit,
            )
        circuit.h(self.test_qubit)
        return circuit

    def decoder_circuit(self, data, weights) -> Circuit:
        encoder = self.encoder(weights)
        circuit = self.encoded_circuit(data, encoder, self.test_qubit, "encode_reset_decode")
        # Exchange the old trash with fresh zero qubits, keeping it as an environment.
        for offset in range(self.trash_qubits):
            circuit.swap(self.code_qubits + offset, self.input_qubits + offset)
        circuit.append(encoder.inverse(), target=list(range(self.input_qubits)))
        return circuit

    def loss(self, data, weights, kind: str, shots: int, rng: np.random.Generator, *, backend="cpp", device="cpu", dtype=np.complex128) -> float:
        result = self.loss_circuit(data, weights, kind).execute(backend=backend, device=device, dtype=dtype)
        if shots:
            indices = _sample_indices(result, shots, rng)
            qubits = (
                (self.test_qubit,) if kind == "swap"
                else range(self.code_qubits, self.input_qubits)
            )
            return float(sum(np.mean((indices >> qubit) & 1) for qubit in qubits))
        if kind == "swap":
            return result.probability("1", qubits=(self.test_qubit,))
        return float(sum(
            (1 - result.expectation("Z", qubits=(qubit,)).real) / 2
            for qubit in range(self.code_qubits, self.input_qubits)
        ))

    def reconstruct(self, data, weights, shots: int, rng: np.random.Generator, *, backend="cpp", device="cpu", dtype=np.complex128) -> dict[str, Any]:
        result = self.decoder_circuit(data, weights).execute(backend=backend, device=device, dtype=dtype)
        output_size = 2**self.input_qubits
        if shots:
            indices = _sample_indices(result, shots, rng) & (output_size - 1)
            probabilities = np.bincount(indices, minlength=output_size) / shots
        else:
            # With q0 as LSB, each row belongs to one value of the old trash register.
            branches = np.asarray(result.state).reshape(-1, output_size)
            probabilities = np.sum(np.abs(branches) ** 2, axis=0)
        mode = int(np.argmax(probabilities))
        decoded = tuple((mode >> qubit) & 1 for qubit in range(self.input_qubits))
        return {
            "input": [float(bit) for bit in data],
            "decoded_mode": [float(bit) for bit in decoded],
            "mode_probability": float(probabilities[mode]),
            "anomaly": decoded != data,
        }


class QuantumAutoencoderAlgorithm(BaseAlgorithm):
    """Train and evaluate a quantum encoder for the built-in domain-wall data."""

    def __init__(self, text_mode: str = "plain", algo_dir: str | Path | None = None):
        if algo_dir is None:
            algo_dir = Path.cwd() / "results" / "quantum_machine_learning" / "quantum_autoencoder"
        Path(algo_dir).mkdir(parents=True, exist_ok=True)
        super().__init__("Quantum Autoencoder", "QAE", text_mode, str(algo_dir))

    def run(
        self,
        cost: str = "both",
        init: str = "random",
        epochs: int | str | None = "auto",
        batch_size: int = 1,
        learning_rate: float = 1.0,
        shots: int = 4096,
        seed: int = 0,
        backend: str = "cpp",
        device: str = "cpu",
        dtype=np.complex128,
    ) -> dict[str, Any]:
        """Return loss histories, trained weights and per-sample reconstruction results."""
        if cost not in ("both", "swap", "z"):
            raise ValueError("cost must be 'both', 'swap', or 'z'.")
        if init not in ("pretrained", "random"):
            raise ValueError("init must be 'pretrained' or 'random'.")
        if epochs is None or epochs == "auto":
            epochs = 0 if init == "pretrained" else 40
        epochs = _nonnegative_integer(epochs, "epochs")
        batch_size = _nonnegative_integer(batch_size, "batch_size")
        shots = _nonnegative_integer(shots, "shots")
        seed = _nonnegative_integer(seed, "seed")
        try:
            learning_rate = float(learning_rate)
        except (ValueError, TypeError, OverflowError) as error:
            raise ValueError("learning_rate must be finite and positive.") from error
        if batch_size == 0:
            raise ValueError("batch_size must be positive.")
        if shots > np.iinfo(np.intp).max // np.dtype(np.intp).itemsize:
            raise ValueError("shots exceeds the platform's maximum NumPy array size.")
        if not np.isfinite(learning_rate) or learning_rate <= 0:
            raise ValueError("learning_rate must be finite and positive.")

        self.info.clear()
        self.update_input({
            "Cost": cost, "Initialization": init, "Epochs": epochs,
            "Batch Size": batch_size, "Learning Rate": learning_rate,
            "Shots": shots, "Seed": seed,
            "Backend": backend, "Device": device, "Dtype": str(dtype),
        })
        self.log("Stage 1/3: Preparing domain-wall samples and initial weights...")
        model = _DomainWallAutoencoder()
        rng = np.random.default_rng(seed)
        initial = (
            np.array(PRETRAINED) if init == "pretrained"
            else rng.uniform(-np.pi, np.pi, model.weight_count)
        )
        kinds = ("swap", "z") if cost == "both" else (cost,)
        models = {}
        started = perf_counter()
        self.log("Stage 2/3: Training the encoders and evaluating reconstructions...")
        for kind in kinds:
            self.log(f"Evaluating the {kind} model for {epochs} training epochs...")
            weights, history = self._train(
                model, initial, kind, epochs, batch_size, learning_rate, shots, seed,
                backend=backend, device=device, dtype=dtype,
            )
            models[kind] = {
                "weights": weights.tolist(),
                "loss_history": history,
                "reconstructions": [model.reconstruct(data, weights, shots, rng, backend=backend, device=device, dtype=dtype) for data in DOMAIN_WALL],
            }
        elapsed = perf_counter() - started
        self.status = "success"
        self.summary = f"Evaluated {len(models)} model(s) on {len(DOMAIN_WALL)} domain-wall samples."
        self.update_output({"models": models, "elapsed_seconds": elapsed})
        self.log("Stage 3/3: Exporting the circuits and results...")
        paths, circuit = self._export_circuits(model, models)
        filename = self.save_txt()
        return self._build_return_dict(
            True, paths[0] if paths else None,
            [filename, *(Path(path).name for path in paths[1:])], circuit,
        )

    def _train(self, model, initial, kind, epochs, batch_size, learning_rate, shots, seed, *, backend="cpp", device="cpu", dtype=np.complex128):
        weights = initial.copy()
        rng = np.random.default_rng(seed)
        history_rng = np.random.default_rng(seed)

        def mean_loss():
            losses = [model.loss(data, weights, kind, shots, history_rng, backend=backend, device=device, dtype=dtype) for data in DOMAIN_WALL]
            return float(np.mean(losses))

        history = [mean_loss()]
        for epoch in range(1, epochs + 1):
            order = rng.permutation(len(DOMAIN_WALL))
            for start in range(0, len(order), batch_size):
                gradients = []
                for index in order[start : start + batch_size]:
                    data = DOMAIN_WALL[index]
                    gradient = parameter_shift_gradient(
                        lambda theta: model.loss(data, theta, kind, shots, rng, backend=backend, device=device, dtype=dtype), weights,
                    )
                    gradients.append(gradient.numpy())
                batch_gradient = np.mean(gradients, axis=0, dtype=weights.dtype)
                try:
                    with np.errstate(over="raise", invalid="raise"):
                        weights -= learning_rate * batch_gradient
                except FloatingPointError as error:
                    raise ValueError(f"Training weights overflowed at epoch {epoch}.") from error
            history.append(mean_loss())
            if epoch % 5 == 0 or epoch == epochs:
                self.log(f"  {kind} epoch {epoch}: mean loss = {history[-1]:.8f}")
        return weights, history

    def _export_circuits(self, model, models):
        first_kind = next(iter(models))
        primary = model.decoder_circuit(DOMAIN_WALL[0], models[first_kind]["weights"])
        for qubit in range(model.input_qubits):
            primary.measure(qubit, qubit)
        paths = []
        try:
            paths.append(self.save_circuit(primary, name=f"{first_kind}_reconstruction"))
            for kind, report in models.items():
                loss_circuit = model.loss_circuit(DOMAIN_WALL[0], report["weights"], kind)
                measured = (
                    (model.test_qubit,) if kind == "swap"
                    else range(model.code_qubits, model.input_qubits)
                )
                for qubit in measured:
                    loss_circuit.measure(qubit, qubit)
                paths.append(self.save_circuit(loss_circuit, name=f"{kind}_loss"))
                if kind != first_kind:
                    decoder = model.decoder_circuit(DOMAIN_WALL[0], report["weights"])
                    for qubit in range(model.input_qubits):
                        decoder.measure(qubit, qubit)
                    paths.append(self.save_circuit(decoder, name=f"{kind}_reconstruction"))
        except ModuleNotFoundError as error:
            if error.name != "pylatexenc":
                raise
            self.log("  Circuit SVG export requires the optional package pylatexenc.")
        return paths, primary


def test(
    cost: str = "both",
    init: str = "random",
    epochs: int | str | None = "auto",
    batch_size: int = 1,
    learning_rate: float = 1.0,
    shots: int = 4096,
    seed: int = 0,
    backend: str = "cpp",
    device: str = "cpu",
    dtype=np.complex128,
) -> dict[str, Any]:
    """Run the public demonstration, including string-valued frontend inputs."""
    return QuantumAutoencoderAlgorithm(text_mode="legacy").run(
        cost=cost, init=init, epochs=epochs, batch_size=batch_size,
        learning_rate=learning_rate, shots=shots, seed=seed,
        backend=backend, device=device, dtype=dtype,
    )


if __name__ == "__main__":
    cost = "both"  # [PARAM]
    init = "random"  # [PARAM]
    epochs = "auto"  # [PARAM]
    batch_size = 1  # [PARAM]
    learning_rate = 1.0  # [PARAM]
    shots = 4096  # [PARAM]
    seed = 0  # [PARAM]
    test(cost, init, epochs, batch_size, learning_rate, shots, seed)

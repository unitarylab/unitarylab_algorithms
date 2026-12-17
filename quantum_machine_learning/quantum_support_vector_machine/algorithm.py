"""Binary support vector classification with UnitaryLab fidelity kernels.

The feature maps and dataset splits follow the QSVM prototype by xiaozhe.
"""

from numbers import Integral
from pathlib import Path
from time import perf_counter

import numpy as np
from unitarylab import Circuit

if __package__:
    from ...algo_base import BaseAlgorithm
else:
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from algo_base import BaseAlgorithm


_MAX_SHOTS = np.iinfo(np.int64).max  # NumPy multinomial trial-count limit.


def _integer(value, name, minimum):
    if isinstance(value, str):
        value = int(value)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral) or value < minimum:
        raise ValueError(f"{name} must be an integer greater than or equal to {minimum}.")
    return int(value)


def _features(data, *, allow_empty=False):
    if np.iscomplexobj(data):
        raise ValueError("Features must be real numbers.")
    matrix = np.asarray(data, dtype=float)
    if matrix.ndim != 2 or matrix.shape[1] == 0:
        raise ValueError("Features must be a two-dimensional matrix with at least one column.")
    if not allow_empty and len(matrix) == 0:
        raise ValueError("At least one sample is required.")
    if not np.isfinite(matrix).all():
        raise ValueError("Features must be finite.")
    return matrix


def _default_data(dataset):
    if dataset == "iris":
        from sklearn.datasets import load_iris
        from sklearn.model_selection import train_test_split
        from sklearn.preprocessing import MinMaxScaler

        iris = load_iris()
        mask = iris.target != 0
        features = iris.data[mask, 2:]
        labels = np.where(iris.target[mask] == 1, -1, 1)
        train_x, test_x, train_y, test_y = train_test_split(
            features, labels, train_size=80, test_size=20, random_state=42, stratify=labels
        )
        scaler = MinMaxScaler().fit(train_x)
        return scaler.transform(train_x), train_y, scaler.transform(test_x), test_y, scaler

    rng = np.random.default_rng(0)
    centers = ((0.0, 0.0), (1.0, 1.0))
    train_x, test_x = (
        np.vstack(
            [rng.normal(center, 0.1, (20, 2)) for _ in range(batches) for center in centers]
        )
        for batches in (1, 2)
    )
    train_y = np.repeat([-1, 1], 20)
    return train_x, train_y, test_x, np.tile(train_y, 2), None


class _QuantumKernel:
    def __init__(self, feature_map, width, reps, shots, seed, *, backend="cpp", device="cpu", dtype=np.complex128):
        from unitarylab.library.qml.backends import UnitaryLabBackend
        from unitarylab.library.qml.kernels import OverlapKernel, StatevectorFidelityKernel
        from unitarylab.library.qml.layers import (
            DenseAngleEncoding,
            FunctionalCircuitLayer,
            ZZFeatureEncoding,
        )

        self.feature_map = feature_map
        self.num_qubits = width
        if feature_map == "bloch":
            self.encoding = DenseAngleEncoding(width, axes=("rx", "rz"))
        else:
            self.encoding = ZZFeatureEncoding(width, num_layers=reps, entanglement="full")
        execution_backend = UnitaryLabBackend(
            shots=shots or None, seed=seed, 
        )
        kernel = OverlapKernel if shots else StatevectorFidelityKernel
        self.impl = kernel(width, encoding=FunctionalCircuitLayer(self.encode), backend=execution_backend)

    def encode(self, circuit, inputs, parameters=None):
        if self.feature_map == "bloch":
            inputs = np.pi * np.concatenate((inputs[::2], inputs[1::2]))
        self.encoding.build(circuit, inputs)

    def matrix(self, left, right=None):
        if right is not None and not len(left):
            return np.empty((0, len(right)))
        values = self.impl.matrix(left, right)
        return values.detach().cpu().numpy()

    def circuit(self, first, second):
        from unitarylab.library.qml.backends import TorchCircuit
        from unitarylab.library.qml.backends.unitarylab.conversion import to_unitarylab_circuit

        features = []
        for sample in (first, second):
            circuit = TorchCircuit(self.num_qubits)
            self.encode(circuit, sample)
            features.append(to_unitarylab_circuit(circuit))
        overlap = Circuit(self.num_qubits)
        wires = list(range(self.num_qubits))
        overlap.append(features[1], target=wires)
        overlap.append(features[0].dagger(), target=wires)
        return overlap.decompose()


class _QSVM:
    def __init__(self, kernel, c, features, labels):
        from sklearn.svm import SVC

        self.kernel_eval = kernel
        self.train_data = features.copy()
        self.train_kernel = kernel.matrix(features)
        self.model = SVC(kernel="precomputed", C=c).fit(self.train_kernel, labels)

    def decision_function(self, data):
        data = _features(data, allow_empty=True)
        if data.shape[1] != self.train_data.shape[1]:
            raise ValueError("Prediction data must match the training feature dimension.")
        support = self.train_data[self.model.support_]
        kernel = self.kernel_eval.matrix(data, support)
        return kernel @ self.model.dual_coef_[0] + self.model.intercept_[0]

    def labels_for(self, scores):
        return np.where(scores >= 0, self.model.classes_[1], self.model.classes_[0])

    def predict(self, data):
        return self.labels_for(self.decision_function(data))


class QuantumSupportVectorMachineAlgorithm(BaseAlgorithm):
    """Fit a classical binary SVM using a quantum feature-state kernel."""

    def __init__(self, text_mode="plain", algo_dir=None):
        if algo_dir is None:
            algo_dir = (
                Path.cwd() / "results" / "quantum_machine_learning"
                / "quantum_support_vector_machine"
            )
        Path(algo_dir).mkdir(parents=True, exist_ok=True)
        super().__init__("Quantum Support Vector Machine", "QSVM", text_mode, str(algo_dir))

    def run(
        self,
        dataset="",
        feature_map="",
        num_qubits=0,
        reps=2,
        c=1.0,
        shots=0,
        seed=0,
        *,
        backend="cpp",
        device="cpu",
        dtype=np.complex128,
        train_data=None,
        train_labels=None,
        test_data=None,
        test_labels=None,
        predict_data=None,
        predict_labels=None,
    ):
        """Train the QSVM and optionally evaluate or predict on prepared features.

        An empty dataset selects the Gaussian demo when there is no custom
        training data. An empty feature map selects Bloch, or Pauli ZZ for Iris.
        Set num_qubits to zero to infer the width, and shots to zero for the
        exact statevector kernel. Result arrays retain the input label values.
        """
        if dataset not in ("", None, "gaussian", "iris"):
            raise ValueError("dataset must be empty, 'gaussian', or 'iris'.")
        if feature_map not in ("", None, "bloch", "pauli_zz"):
            raise ValueError("feature_map must be empty, 'bloch', or 'pauli_zz'.")
        width = _integer(0 if num_qubits is None else num_qubits, "num_qubits", 0)
        reps = _integer(reps, "reps", 1)
        shots = _integer(shots, "shots", 0)
        if shots > _MAX_SHOTS:
            raise ValueError(f"shots must be at most {_MAX_SHOTS} for the NumPy sampler.")
        seed = _integer(seed, "seed", 0)
        c = float(c)
        if not np.isfinite(c) or c <= 0:
            raise ValueError("c must be finite and positive.")

        scaler = None
        if train_data is None and train_labels is None:
            dataset = dataset or "gaussian"
            train_data, train_labels, default_test, default_labels, scaler = _default_data(dataset)
            if test_data is None and test_labels is None:
                test_data, test_labels = default_test, default_labels
        elif train_data is None or train_labels is None:
            raise ValueError("Provide train_data and train_labels together.")
        elif dataset:
            raise ValueError("Choose a built-in dataset or provide custom training data.")
        else:
            dataset = "custom"

        feature_map = feature_map or ("pauli_zz" if dataset == "iris" else "bloch")
        x, y = _features(train_data), np.asarray(train_labels)
        if y.ndim != 1 or len(y) != len(x) or len(np.unique(y)) != 2:
            raise ValueError("Provide one training label per sample, with exactly two classes.")
        if np.issubdtype(y.dtype, np.number) and not np.isfinite(y).all():
            raise ValueError("Training labels must be finite.")
        if (test_data is None) != (test_labels is None):
            raise ValueError("Provide test_data and test_labels together.")
        if predict_labels is not None and predict_data is None:
            raise ValueError("predict_labels requires predict_data.")
        inferred_width = (x.shape[1] + 1) // 2 if feature_map == "bloch" else x.shape[1]
        if width and width != inferred_width:
            raise ValueError(f"The {feature_map} feature map requires {inferred_width} qubits.")
        width = inferred_width

        evaluation_sets = {}
        for name, data, labels in (
            ("test", test_data, test_labels), ("prediction", predict_data, predict_labels)
        ):
            if data is None:
                continue
            data = _features(data, allow_empty=name == "prediction")
            if data.shape[1] != x.shape[1]:
                raise ValueError(f"{name} data must match the training feature dimension.")
            if labels is not None:
                labels = np.asarray(labels)
                if labels.shape != (len(data),) or not np.isin(labels, y).all():
                    raise ValueError(f"{name} labels must match its samples and training classes.")
            evaluation_sets[name] = (data, labels)

        self.input.clear()
        self.output.clear()
        self.info.clear()
        self.update_input({
            "Dataset": dataset, "Feature map": feature_map, "Qubits": width,
            "Training samples": len(x), "Features": x.shape[1],
            "Pauli ZZ layers": reps, "C": c, "Shots": shots, "Seed": seed,
            "Backend": backend, "Device": device, "Dtype": str(dtype),
        })
        start = perf_counter()
        self.log("Building the training kernel and fitting the binary SVM.")
        kernel = _QuantumKernel(
            feature_map, width, reps, shots, seed,
            backend=backend, device=device, dtype=dtype,
        )
        fitted = _QSVM(kernel, c, x, y)
        support = fitted.model.support_.copy()
        signed_coefficients = np.zeros(len(x))
        signed_coefficients[support] = fitted.model.dual_coef_[0]
        bias = float(fitted.model.intercept_[0])
        train_scores = fitted.train_kernel @ signed_coefficients + bias
        train_prediction = fitted.labels_for(train_scores)
        report = {
            "model": fitted,
            "dataset": dataset,
            "preprocessor": scaler,
            "feature_map": feature_map,
            "num_qubits": width,
            "kernel_type": type(kernel.impl).__name__,
            "settings": {"C": c, "reps": reps, "shots": shots, "seed": seed},
            "train_data": x.copy(),
            "train_labels": y.copy(),
            "train_kernel": fitted.train_kernel.copy(),
            "train_scores": train_scores,
            "train_prediction": train_prediction,
            "train_accuracy": float(np.mean(train_prediction == y)),
            "alpha": np.abs(signed_coefficients),
            "signed_coefficients": signed_coefficients,
            "encoded_labels": np.where(y == fitted.model.classes_[1], 1, -1),
            "bias": bias,
            "classes": fitted.model.classes_.copy(),
            "support_indices": support,
            "support_vectors": len(support),
        }
        if evaluation_sets:
            self.log("Predicting with kernels against the fitted support vectors.")
        for name, (data, labels) in evaluation_sets.items():
            scores = fitted.decision_function(data)
            predictions = fitted.labels_for(scores)
            report[f"{name}_data"] = data.copy()
            report[f"{name}_scores"] = scores
            report["test_prediction" if name == "test" else "prediction"] = predictions
            if labels is not None:
                report[f"{name}_truth"] = labels.copy()
                report[f"{name}_accuracy"] = float(np.mean(predictions == labels)) if len(labels) else None

        self.status = "success"
        self.summary = f"Fitted a binary SVM with {len(support)} support vectors."
        self.update_output({
            "Kernel": report["kernel_type"],
            "Support vectors": len(support),
            "Train accuracy": report["train_accuracy"],
            **{f"{name.capitalize()} accuracy": report[f"{name}_accuracy"]
               for name in evaluation_sets if f"{name}_accuracy" in report},
            "Elapsed time (s)": perf_counter() - start,
        })
        circuit = kernel.circuit(x[0], x[-1])
        try:
            circuit_path = self.save_circuit(circuit)
        except ModuleNotFoundError as exc:
            if exc.name != "pylatexenc":
                raise
            self.log("Circuit SVG requires the optional pylatexenc package.")
            circuit_path = None
        filename = self.save_txt()
        return {**self._build_return_dict(True, circuit_path, filename, circuit), **report}


def test(dataset="", feature_map="", num_qubits=0, reps=2, c=1.0, shots=0, seed=0,
         *, backend="cpp", device="cpu", dtype=np.complex128):
    return QuantumSupportVectorMachineAlgorithm(text_mode="legacy").run(
        dataset=dataset, feature_map=feature_map, num_qubits=num_qubits,
        reps=reps, c=c, shots=shots, seed=seed,
        backend=backend, device=device, dtype=dtype,
    )


if __name__ == "__main__":
    dataset = ""      # [PARAM]
    feature_map = ""  # [PARAM]
    num_qubits = 0    # [PARAM]
    reps = 2          # [PARAM]
    c = 1.0           # [PARAM]
    shots = 0         # [PARAM]
    seed = 0          # [PARAM]
    test(dataset=dataset, feature_map=feature_map, num_qubits=num_qubits,
         reps=reps, c=c, shots=shots, seed=seed)

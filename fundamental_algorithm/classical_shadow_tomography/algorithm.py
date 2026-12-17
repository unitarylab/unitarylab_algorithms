"""Local Pauli and uniform global Clifford classical shadow tomography.

The reconstruction and sampling kernels are adapted from the repository's
Classical Shadow Tomography prototype. See Huang, Kueng and Preskill,
Nature Physics 16, 1050-1057 (2020), doi:10.1038/s41567-020-0932-7.
"""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
import math
from pathlib import Path
from time import perf_counter
from typing import Any

import numpy as np

from unitarylab import Circuit
from unitarylab.library.pauli_operator import pauli_string_to_matrix

if __package__:
    from ...algo_base import BaseAlgorithm
else:
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from algo_base import BaseAlgorithm


# Pauli 矩阵使用 UnitaryLab 的公开 Pauli-string API，不依赖内部私有常量。
I, X, Y, Z = (
    np.asarray(pauli_string_to_matrix(label), dtype=np.complex128)
    for label in "IXYZ"
)
H = np.array([[1, 1], [1, -1]], dtype=np.complex128) / np.sqrt(2)
S = np.diag(np.array([1, 1j], dtype=np.complex128))
PAULIS = dict(zip("IXYZ", (I, X, Y, Z)))
# 与附件一致：HS 测量的是 -Y，原始位 0 对应 Y 的 -1 本征值。
UNITARIES = (H, H @ S, I)
BELL_STATE = np.array([1, 0, 0, -1], dtype=complex) / np.sqrt(2)
BELL_DENSITY_MATRIX = np.outer(BELL_STATE, BELL_STATE.conj())


def _positive_int(value, name):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < 1:
        raise ValueError(f"{name} 必须是正整数")
    return int(value)


def _rng(rng):
    return rng if isinstance(rng, np.random.Generator) else np.random.default_rng(rng)


def _kron_all(matrices):
    out = np.ones((1, 1), dtype=complex)
    for matrix in matrices:
        out = np.kron(out, matrix)
    return out


def _density_matrix(rho, n):
    _positive_int(n, "num_qubits")
    if rho is None:
        if n != 2:
            raise ValueError("默认 Bell 态只适用于 2 比特；其他规模请传入 rho")
        rho = BELL_DENSITY_MATRIX
    rho = np.asarray(rho, dtype=complex)
    if rho.shape != (2**n, 2**n) or not np.all(np.isfinite(rho)):
        raise ValueError("rho 必须是尺寸匹配的有限密度矩阵")
    if not np.allclose(rho, rho.conj().T, atol=1e-10, rtol=0):
        raise ValueError("rho 必须是 Hermitian 矩阵")
    if not np.isclose(np.trace(rho), 1, atol=1e-10, rtol=0):
        raise ValueError("rho 的迹必须为 1")
    if np.linalg.eigvalsh(rho).min() < -1e-10:
        raise ValueError("rho 必须半正定")
    return rho


def _terms(observable, n=None):
    terms = {observable: 1.0} if isinstance(observable, str) else dict(observable)
    if not terms:
        raise ValueError("观测量不能为空；零算符可写成 {'II': 0}")
    n = len(next(iter(terms))) if n is None else _positive_int(n, "num_qubits")
    if n < 1 or any(not isinstance(p, str) or len(p) != n or set(p) - set(PAULIS) for p in terms):
        raise ValueError("Pauli 字符串必须等长，且仅含 I、X、Y、Z")
    for p, coefficient in terms.items():
        c = complex(coefficient)
        if not np.isfinite(c) or c.imag != 0:
            raise ValueError("Hermitian Pauli 观测量的系数必须是有限实数")
        terms[p] = c.real
    return terms


def hamiltonian_to_matrix(observable, num_qubits=None):
    """支持 Pauli 字符串、{字符串: 实系数}，或 Hermitian 稠密矩阵。"""
    if isinstance(observable, np.ndarray):
        out = np.asarray(observable, dtype=complex)
        d = out.shape[0] if out.ndim == 2 else 0
        if d < 2 or d & (d - 1) or out.shape != (d, d):
            raise ValueError("观测量矩阵尺寸必须是 2 的正整数次幂")
        if num_qubits is not None and d != 2**num_qubits:
            raise ValueError("观测量矩阵与比特数不匹配")
        if not np.all(np.isfinite(out)) or not np.allclose(out, out.conj().T, atol=1e-10, rtol=0):
            raise ValueError("观测量必须是有限 Hermitian 矩阵")
        return out
    terms = _terms(observable, num_qubits)
    # 本文件字符串左端是逻辑最高位；UnitaryLab 字符串左端是物理 q0
    #（最低位），所以反转字符顺序后再调用公开矩阵构造函数。
    return np.asarray(
        pauli_string_to_matrix({word[::-1]: coefficient for word, coefficient in terms.items()}),
        dtype=np.complex128,
    )


def _snapshots(snapshots, n):
    _positive_int(n, "num_qubits")
    a = np.asarray(snapshots)
    if a.ndim != 2 or a.shape[0] == 0 or a.shape[1] != n or not np.all(np.isin(a, [0, 1])):
        raise ValueError("快照必须是非空的 N×n 二进制数组")
    return a.astype(int)


def _pauli_data(snapshots, ids, n):
    bits = _snapshots(snapshots, n)
    ids = np.asarray(ids)
    if ids.shape != bits.shape or not np.all(np.isin(ids, [0, 1, 2])):
        raise ValueError("测量基编号必须与快照同形，且属于 {0,1,2}")
    return bits, ids.astype(int)


def snapshot_reconstruction_pauli(snapshot, snapshot_ids, num_qubits):
    bits, ids = _pauli_data([snapshot], [snapshot_ids], num_qubits)
    return _kron_all(3 * np.outer(UNITARIES[i][b].conj(), UNITARIES[i][b]) - I
                     for b, i in zip(bits[0], ids[0]))


def reconstruction_pauli(in_snapshots, in_ids, num_qubits):
    bits, ids = _pauli_data(in_snapshots, in_ids, num_qubits)
    return sum((snapshot_reconstruction_pauli(b, i, num_qubits) for b, i in zip(bits, ids)),
               np.zeros((2**num_qubits, 2**num_qubits), complex)) / len(bits)


def median_of_means(values, div):
    values = np.asarray(values, dtype=float)
    K = _positive_int(div, "div")
    if values.ndim != 1 or len(values) < K or not np.all(np.isfinite(values)):
        raise ValueError("需要至少 div 个有限的一维样本值")
    L = len(values) // K
    # 恰好 K 个等长组；余下样本不用于此估计，与文档定义一致。
    return float(np.median(values[:K * L].reshape(K, L).mean(axis=1)))


def estimate_observable_pauli(in_snapshots, in_ids, observable, div, num_qubits):
    bits, ids = _pauli_data(in_snapshots, in_ids, num_qubits)
    values = np.zeros(len(bits))
    for word, coefficient in _terms(observable, num_qubits).items():
        factors = np.ones(bits.shape)
        for q, p in enumerate(word):
            if p != "I":
                basis = "XYZ".index(p)
                sign = -1 if p == "Y" else 1
                factors[:, q] = np.where(ids[:, q] == basis, 3 * sign * (1 - 2 * bits[:, q]), 0)
        values += coefficient * factors.prod(axis=1)
    # 先对整个观测量求逐样本值，再取分组均值的中位数。
    return median_of_means(values, div)


def _append_clifford_sequence(circuit, seq, num_qubits):
    """把逻辑最高位优先的 H/S/CX 序列映射到 UnitaryLab 线路。"""
    for label, q1, q2 in seq:
        if not 0 <= q1 < num_qubits:
            raise ValueError("比特索引越界")
        physical = num_qubits - 1 - q1
        if label == "H":
            circuit.h(physical)
        elif label == "S":
            circuit.s(physical)
        elif label == "CX":
            if q1 == q2 or not 0 <= q2 < num_qubits:
                raise ValueError("CNOT 的控制位和目标位必须不同且不越界")
            circuit.cx(physical, num_qubits - 1 - q2)
        else:
            raise ValueError(f"未知门：{label}")
    return circuit


def sequence_to_unitary(seq, num_qubits, *, backend="cpp", device="cpu", dtype=np.complex128):
    """使用 UnitaryLab Circuit 生成 Clifford 序列的稠密酉矩阵。"""
    _positive_int(num_qubits, "num_qubits")
    circuit = _append_clifford_sequence(
        Circuit(num_qubits, name="Clifford sequence"), seq, num_qubits
    )
    return circuit.get_matrix(backend=backend, device=device, dtype=dtype)


def sample_clifford_circuit(num_qubits, depth=20, rng=None):
    """保留附件的随机门序列生成器；不保证均匀，默认影子采集不使用它。"""
    n, rng = _positive_int(num_qubits, "num_qubits"), _rng(rng)
    if isinstance(depth, bool) or not isinstance(depth, (int, np.integer)) or depth < 0:
        raise ValueError("depth 必须是非负整数")
    seq = []
    for _ in range(depth):
        kind = int(rng.integers(3 if n > 1 else 2))
        if kind < 2:
            seq.append(("H" if kind == 0 else "S", int(rng.integers(n)), -1))
        else:
            c, t = rng.choice(n, 2, replace=False)
            seq.append(("CX", int(c), int(t)))
    return seq


@lru_cache(maxsize=2)
def clifford_group(num_qubits, *, backend="cpp", device="cpu", dtype=np.complex128):
    """用生成元穷举 Clifford 群（模全局相位），仅用于小规模教学。"""
    n = _positive_int(num_qubits, "num_qubits")
    if n > 2:
        raise ValueError("精确 Clifford 枚举仅支持 1、2 比特")
    generators = [(label, q, -1) for q in range(n) for label in ("H", "S")]
    generators += [("CX", c, t) for c in range(n) for t in range(n) if c != t]
    gates = [sequence_to_unitary([g], n, backend=backend, device=device, dtype=dtype) for g in generators]

    def canonical(U):
        pivot = U.flat[np.flatnonzero(np.abs(U.ravel()) > 1e-8)[0]]
        V = U * np.conj(pivot / abs(pivot))
        key = np.rint(np.stack([V.real, V.imag]) * 1e8).astype(np.int64).tobytes()
        return key, V

    key, U = canonical(np.eye(2**n, dtype=complex))
    seen, group = {key}, [(U, ())]
    for U, seq in group:
        for g, A in zip(generators, gates):
            key, V = canonical(A @ U)
            if key not in seen:
                seen.add(key)
                group.append((V, seq + (g,)))
    expected = 2**(n * n + 2 * n) * math.prod(4**j - 1 for j in range(1, n + 1))
    if len(group) != expected:
        raise RuntimeError("Clifford 枚举未达到预期群大小")
    for U, _ in group:
        U.setflags(write=False)
    return tuple(group)


def snapshot_reconstruction_clifford(snapshot, U, num_qubits):
    bits = _snapshots([snapshot], num_qubits)[0]
    U = np.asarray(U, dtype=complex)
    d = 2**num_qubits
    if U.shape != (d, d) or not np.all(np.isfinite(U)):
        raise ValueError("U 必须是尺寸匹配的有限矩阵")
    index = sum(int(b) << (num_qubits - 1 - q) for q, b in enumerate(bits))
    v = U[index]
    return (d + 1) * np.outer(v.conj(), v) - np.eye(d)


def _clifford_data(snapshots, sequences, n):
    bits = _snapshots(snapshots, n)
    if len(bits) != len(sequences):
        raise ValueError("快照与 Clifford 序列数量必须相同")
    return bits


def reconstruction_clifford(in_snapshots, in_sequences, num_qubits, *, backend="cpp", device="cpu", dtype=np.complex128):
    bits = _clifford_data(in_snapshots, in_sequences, num_qubits)
    return sum((snapshot_reconstruction_clifford(b, sequence_to_unitary(seq, num_qubits, backend=backend, device=device, dtype=dtype), num_qubits)
                for b, seq in zip(bits, in_sequences)),
               np.zeros((2**num_qubits, 2**num_qubits), complex)) / len(bits)


def estimate_observable_clifford(
    in_snapshots, in_sequences, observable, div, num_qubits, *, backend="cpp", device="cpu", dtype=np.complex128
):
    bits = _clifford_data(in_snapshots, in_sequences, num_qubits)
    O = hamiltonian_to_matrix(observable, num_qubits)
    values = []
    for b, seq in zip(bits, in_sequences):
        U = sequence_to_unitary(seq, num_qubits, backend=backend, device=device, dtype=dtype)
        index = sum(int(x) << (num_qubits - 1 - q) for q, x in enumerate(b))
        v = U[index]
        values.append(((2**num_qubits + 1) * (v @ O @ v.conj()) - np.trace(O)).real)
    return median_of_means(values, div)


def _sample_bound(error, bounds, delta):
    if not np.isfinite(error) or error <= 0 or not np.isfinite(delta) or not 0 < delta < 1:
        raise ValueError("要求 error>0 且 0<delta<1，均为有限数")
    if not bounds:
        raise ValueError("观测量列表不能为空")
    K = math.ceil(2 * (math.log(2 * len(bounds)) - math.log(delta)))
    L = math.ceil(34 * Fraction(float(max(bounds))) / Fraction(float(error))**2)
    return K * L, K


def error_bound_pauli(error, observables, delta):
    bounds = []
    dimensions = set()
    for obs in observables:
        terms = _terms(obs)
        dimensions.add(len(next(iter(terms))))
        bounds.append(sum(abs(c) * 3**(sum(p != "I" for p in word) / 2)
                          for word, c in terms.items() if set(word) != {"I"})**2)
    if len(dimensions) > 1:
        raise ValueError("所有观测量必须作用于同一比特数")
    return _sample_bound(error, bounds, delta)


def error_bound_clifford(error, observables, delta):
    bounds, dimensions = [], set()
    for obs in observables:
        O = hamiltonian_to_matrix(obs)
        dimensions.add(O.shape[0])
        O0 = O - np.trace(O) / len(O) * np.eye(len(O))
        bounds.append(3 * float(np.vdot(O0, O0).real))
    if len(dimensions) > 1:
        raise ValueError("所有观测量必须作用于同一比特数")
    return _sample_bound(error, bounds, delta)


def measurement_circuit(num_qubits, rho, ids=None, sequence=None):
    """制备目标态并添加测量基旋转；原逻辑 q0 对应最高有效位。

    默认 Bell 态实际使用 H/CX/Z 制备。一般密度矩阵通过谱分解
    构造纯化初态，环境寄存器不测量；这保留混合态测量分布。
    """
    n = num_qubits
    initial = None
    if n == 2 and np.array_equal(rho, BELL_DENSITY_MATRIX):
        circuit = Circuit(n, name="Bell_shadow_measurement")
        circuit.h(1)
        circuit.cx(1, 0)
        circuit.z(1)
    else:
        eigenvalues, eigenvectors = np.linalg.eigh(rho)
        eigenvalues = np.clip(eigenvalues, 0, None)
        eigenvalues /= eigenvalues.sum()
        # state[env*d+system] = sqrt(lambda_env)*eigenvector[system,env]
        initial = (eigenvectors * np.sqrt(eigenvalues)).T.reshape(-1)
        circuit = Circuit(2 * n, name="Purified_shadow_measurement")
    if ids is not None:
        for logical, basis in enumerate(ids):
            physical = n - 1 - logical
            if basis == 0:
                circuit.h(physical)
            elif basis == 1:
                # 时间顺序 S 后 H，对应原文件的 H@S，即测量 -Y。
                circuit.s(physical)
                circuit.h(physical)
    if sequence is not None:
        _append_clifford_sequence(circuit, sequence, n)
    return circuit, initial


def _unitarylab_samples(
    n, rho, rng, ids=None, sequences=None, *, backend="cpp", device="cpu", dtype=np.complex128
):
    """相同测量设置分组执行，再恢复快照顺序；每个快照独立采样。"""
    settings = ids if ids is not None else sequences
    grouped = {}
    for index, setting in enumerate(settings):
        key = tuple(int(x) for x in setting) if ids is not None else tuple(setting)
        grouped.setdefault(key, []).append(index)
    snapshots = np.empty((len(settings), n), dtype=int)
    for key, indices in grouped.items():
        circuit, initial = measurement_circuit(
            n, rho, ids=key if ids is not None else None,
            sequence=key if sequences is not None else None
        )
        result = circuit.execute(initial_state=initial, backend=backend, device=device, dtype=dtype)
        samples = result.sample(shots=len(indices), qubits=list(range(n)),
                                seed=int(rng.integers(0, 2**32)))
        # UnitaryLab 字符串为 q_(n-1)...q0，恰好对应原逻辑 q0...q_(n-1)。
        snapshots[indices] = np.array([[int(bit) for bit in bits] for bits in samples])
    return snapshots


def calculate_shadow_pauli(num_snapshots, num_qubits=2, rho=None, rng=None,
                           backend="cpp", device="cpu", dtype=np.complex128):
    N = _positive_int(num_snapshots, "num_snapshots")
    n = _positive_int(num_qubits, "num_qubits")
    rho, rng = _density_matrix(rho, n), _rng(rng)
    ids = rng.integers(3, size=(N, n))
    bits = _unitarylab_samples(n, rho, rng, ids=ids, backend=backend, device=device, dtype=dtype)
    return bits, ids


def calculate_shadow_clifford(num_snapshots, num_qubits=2, rho=None, rng=None,
                              backend="cpp", device="cpu", dtype=np.complex128):
    N = _positive_int(num_snapshots, "num_snapshots")
    n = _positive_int(num_qubits, "num_qubits")
    rho, rng = _density_matrix(rho, n), _rng(rng)
    group = clifford_group(n, backend=backend, device=device, dtype=dtype)
    selected = [group[int(i)] for i in rng.integers(len(group), size=N)]
    sequences = [list(seq) for _, seq in selected]
    bits = _unitarylab_samples(n, rho, rng, sequences=sequences, backend=backend, device=device, dtype=dtype)
    return bits, sequences


def self_test(*, backend="cpp", device="cpu", dtype=np.complex128):
    """核对真实测量分布、Y 基符号及两类影子逆通道的无偏性。"""
    from itertools import product
    states = [(2, BELL_DENSITY_MATRIX),
              (1, np.array([[1, -1j], [1j, 1]], complex) / 2),
              (1, np.eye(2) / 2),
              (2, 0.6 * BELL_DENSITY_MATRIX + 0.4 * np.eye(4) / 4)]
    for n, rho in states:
        recovered = np.zeros_like(rho, dtype=complex)
        for ids in product(range(3), repeat=n):
            circuit, initial = measurement_circuit(n, rho, ids=ids)
            result = circuit.execute(initial_state=initial, backend=backend, device=device, dtype=dtype)
            measured = result.marginal_probabilities(qubits=list(range(n)))
            U = _kron_all(UNITARIES[i] for i in ids)
            expected = np.diag(U @ rho @ U.conj().T).real
            for bits, probability in measured.items():
                np.testing.assert_allclose(probability, expected[int(bits, 2)],
                                           rtol=0, atol=1e-12)
                recovered += probability / 3**n * snapshot_reconstruction_pauli(
                    list(map(int, bits)), ids, n)
        np.testing.assert_allclose(recovered, rho, rtol=0, atol=1e-12)
    group = clifford_group(2, backend=backend, device=device, dtype=dtype)
    assert len(group) == 11520
    recovered = np.zeros((4, 4), dtype=complex)
    for U, _ in group:
        probabilities = np.diag(U @ BELL_DENSITY_MATRIX @ U.conj().T).real
        for index, probability in enumerate(probabilities):
            if probability > 1e-12:
                recovered += probability / len(group) * snapshot_reconstruction_clifford(
                    [index >> 1, index & 1], U, 2)
    np.testing.assert_allclose(recovered, BELL_DENSITY_MATRIX, rtol=0, atol=1e-10)
    for index in np.random.default_rng(7).choice(len(group), 24, replace=False):
        U, sequence = group[index]
        circuit, initial = measurement_circuit(2, BELL_DENSITY_MATRIX, sequence=sequence)
        actual = circuit.execute(initial_state=initial, backend=backend, device=device, dtype=dtype).probabilities
        expected = np.diag(U @ BELL_DENSITY_MATRIX @ U.conj().T).real
        np.testing.assert_allclose([actual[f"{i:02b}"] for i in range(4)], expected,
                                   rtol=0, atol=1e-12)
    print("Self-test passed: Pauli distributions, -Y sign, mixed states, "
          "11520 uniform Cliffords and both unbiased reconstruction channels.")



class ClassicalShadowTomographyAlgorithm(BaseAlgorithm):
    """Compare two classical shadow schemes on the Bell state |Phi->."""

    def __init__(
        self, text_mode: str = "plain", algo_dir: str | None = None
    ) -> None:
        folder = Path(algo_dir) if algo_dir is not None else (
            Path("results") / "fundamental_algorithm" / "classical_shadow_tomography"
        )
        folder.mkdir(parents=True, exist_ok=True)
        super().__init__(
            name="Classical Shadow Tomography",
            prefix="CST",
            text_mode=text_mode,
            algo_dir=str(folder),
        )

    def run(
        self,
        pauli_samples: int = 4000,
        clifford_samples: int = 1000,
        pauli_groups: int = 2,
        clifford_groups: int = 10,
        seed: int = 552,
        error: float = 0.2,
        delta: float = 0.01,
        backend: str = "cpp",
        device: str = "cpu",
        dtype=np.complex128,
    ) -> dict[str, Any]:
        """Estimate the Bell-state ZZ expectation and reconstruct both shadows."""
        pauli_samples = _positive_int(
            int(pauli_samples) if isinstance(pauli_samples, str) else pauli_samples,
            "pauli_samples",
        )
        clifford_samples = _positive_int(
            int(clifford_samples) if isinstance(clifford_samples, str) else clifford_samples,
            "clifford_samples",
        )
        pauli_groups = _positive_int(
            int(pauli_groups) if isinstance(pauli_groups, str) else pauli_groups,
            "pauli_groups",
        )
        clifford_groups = _positive_int(
            int(clifford_groups) if isinstance(clifford_groups, str) else clifford_groups,
            "clifford_groups",
        )
        seed = int(seed) if isinstance(seed, str) else seed
        if (
            isinstance(seed, (bool, np.bool_))
            or not isinstance(seed, (int, np.integer))
            or seed < 0
        ):
            raise ValueError("seed must be a non-negative integer")
        if pauli_groups > pauli_samples or clifford_groups > clifford_samples:
            raise ValueError("each group count must be at most its sample count")
        error, delta = float(error), float(delta)

        started = perf_counter()
        observable = "ZZ"
        pauli_bound = error_bound_pauli(error, [observable], delta)
        clifford_bound = error_bound_clifford(error, [observable], delta)
        rng = np.random.default_rng(seed)
        self.update_input({
            "pauli_samples": pauli_samples,
            "clifford_samples": clifford_samples,
            "pauli_groups": pauli_groups,
            "clifford_groups": clifford_groups,
            "seed": seed,
            "error": error,
            "delta": delta,
            "backend": backend, "device": device, "dtype": str(dtype),
        })

        self.log("Stage 1/4: Collecting local Pauli snapshots...")
        pauli_bits, pauli_settings = calculate_shadow_pauli(pauli_samples, rng=rng, backend=backend, device=device, dtype=dtype)
        self.log("Stage 2/4: Collecting uniform global Clifford snapshots...")
        clifford_bits, sequences = calculate_shadow_clifford(clifford_samples, rng=rng, backend=backend, device=device, dtype=dtype)

        self.log("Stage 3/4: Reconstructing density matrices and estimating ZZ...")
        pauli_density = reconstruction_pauli(pauli_bits, pauli_settings, 2)
        clifford_density = reconstruction_clifford(clifford_bits, sequences, 2, backend=backend, device=device, dtype=dtype)
        pauli_estimate = estimate_observable_pauli(
            pauli_bits, pauli_settings, observable, pauli_groups, 2
        )
        clifford_estimate = estimate_observable_clifford(
            clifford_bits, sequences, observable, clifford_groups, 2,
            backend=backend, device=device, dtype=dtype
        )
        oracle = np.trace(BELL_DENSITY_MATRIX @ hamiltonian_to_matrix(observable)).real
        self.update_output({
            "pauli_density": pauli_density,
            "clifford_density": clifford_density,
            "pauli_estimate": pauli_estimate,
            "clifford_estimate": clifford_estimate,
            "exact_expectation": float(oracle),
            "pauli_frobenius_error": float(np.linalg.norm(pauli_density - BELL_DENSITY_MATRIX)),
            "clifford_frobenius_error": float(np.linalg.norm(clifford_density - BELL_DENSITY_MATRIX)),
            "pauli_sample_bound": pauli_bound[0],
            "pauli_bound_groups": pauli_bound[1],
            "clifford_sample_bound": clifford_bound[0],
            "clifford_bound_groups": clifford_bound[1],
            "elapsed_seconds": perf_counter() - started,
        })

        self.log("Stage 4/4: Exporting circuit diagrams and results...")
        pauli_circuit, _ = measurement_circuit(2, BELL_DENSITY_MATRIX, ids=pauli_settings[0])
        clifford_circuit, _ = measurement_circuit(2, BELL_DENSITY_MATRIX, sequence=sequences[0])
        paths = []
        for circuit, name in (
            (pauli_circuit, "classical_shadow_pauli"),
            (clifford_circuit, "classical_shadow_clifford"),
        ):
            try:
                paths.append(self.save_circuit(circuit, name=name))
            except ModuleNotFoundError as exc:
                if exc.name != "pylatexenc":
                    raise
                self.log("Circuit diagram export requires pylatexenc.")
                break
        self.status = "success"
        self.summary = "Reconstructed both Bell-state shadows and estimated ZZ."
        return self._build_return_dict(True, paths, self.save_txt(), pauli_circuit)


def test(
    pauli_samples: int = 4000,
    clifford_samples: int = 1000,
    pauli_groups: int = 2,
    clifford_groups: int = 10,
    seed: int = 552,
    error: float = 0.2,
    delta: float = 0.01,
    backend: str = "cpp",
    device: str = "cpu",
    dtype=np.complex128,
) -> dict[str, Any]:
    """Run the standard Bell-state experiment."""
    return ClassicalShadowTomographyAlgorithm(text_mode="legacy").run(
        pauli_samples=pauli_samples,
        clifford_samples=clifford_samples,
        pauli_groups=pauli_groups,
        clifford_groups=clifford_groups,
        seed=seed,
        error=error,
        delta=delta,
        backend=backend, device=device, dtype=dtype,
    )


if __name__ == "__main__":
    pauli_samples = 4000  # [PARAM]
    clifford_samples = 1000  # [PARAM]
    pauli_groups = 2  # [PARAM]
    clifford_groups = 10  # [PARAM]
    seed = 552  # [PARAM]
    error = 0.2  # [PARAM]
    delta = 0.01  # [PARAM]
    test(pauli_samples, clifford_samples, pauli_groups, clifford_groups, seed, error, delta)

"""Standalone VarQITE MaxCut algorithm wrapper.

This module contains the VarQITE core implementation and only depends on
standard-library modules, NumPy, Matplotlib, and UnitaryLab.
"""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
from itertools import combinations
import json
from numbers import Integral
from pathlib import Path
import random
import sys
from time import perf_counter

import numpy as np

import os
from typing import Any, Dict

from unitarylab import Circuit
from unitarylab.library.pauli_operator import pauli_string_evolution

try:
    from ...algo_base import BaseAlgorithm
except ImportError:
    _algorithms_dir = os.path.dirname(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    )
    if _algorithms_dir not in sys.path:
        sys.path.insert(0, _algorithms_dir)
    from algo_base import BaseAlgorithm

def _integer(value, name, minimum):
    if isinstance(value, bool) or not isinstance(value, Integral) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return int(value)


@dataclass(frozen=True)
class MaxCutProblem:
    """小规模对角问题；位串最右端是顶点 0，Pauli 串最左端是 qubit 0。"""

    num_qubits: int
    edges: tuple[tuple[int, int, float], ...]
    observables: tuple[str, ...]
    coefficients: np.ndarray
    offset: float
    eigenvalues: np.ndarray  # shape (number of edges, 2**num_qubits)
    energies: np.ndarray  # H 的对角元；仅作模拟器内经典数据处理

    def cut_value(self, bitstring: str) -> float:
        """从完整测量位串计算割权，不使用边缘均值舍入。"""
        if len(bitstring) != self.num_qubits or set(bitstring) - {"0", "1"}:
            raise ValueError("bitstring must contain exactly num_qubits binary digits")
        bits = tuple(int(bit) for bit in reversed(bitstring))
        return float(sum(w for u, v, w in self.edges if bits[u] != bits[v]))


def make_maxcut_problem(num_qubits: int, edges) -> MaxCutProblem:
    """由 (u,v,weight) 构造正权简单无向图；允许孤立点，限制 2..12 比特。

    本教学模拟器显式存储 2**n 个基态上的经典函数值，不能据此声称量子加速。
    常数项保留在能量中，但不加入 G 的恒零行。
    """
    num_qubits = _integer(num_qubits, "num_qubits", 2)
    if num_qubits > 12:
        raise ValueError(
            "this dense educational implementation supports at most 12 qubits"
        )
    checked = {}
    for u, v, weight in edges:
        u = _integer(u, "edge endpoint", 0)
        v = _integer(v, "edge endpoint", 0)
        weight = float(weight)
        if u == v or max(u, v) >= num_qubits:
            raise ValueError("edge endpoints must be distinct and within the register")
        if not np.isfinite(weight) or weight <= 0:
            raise ValueError("edge weights must be finite and strictly positive")
        pair = tuple(sorted((u, v)))
        if pair in checked:
            raise ValueError("duplicate undirected edge")
        checked[pair] = weight
    if not checked:
        raise ValueError("provide at least one edge")
    ordered = tuple((u, v, weight) for (u, v), weight in sorted(checked.items()))
    indices = np.arange(2**num_qubits, dtype=np.int64)
    eigenvalues, words, coefficients = [], [], []
    for u, v, weight in ordered:
        parity = ((indices >> u) ^ (indices >> v)) & 1
        eigenvalues.append(1.0 - 2.0 * parity)
        word = ["I"] * num_qubits
        word[u] = word[v] = "Z"
        words.append("".join(word))
        coefficients.append(weight / 2)
    values = np.asarray(eigenvalues)
    coeffs = np.asarray(coefficients)
    offset = -float(np.sum(coeffs))
    energies = offset + coeffs @ values
    for array in (values, coeffs, energies):
        array.setflags(write=False)
    return MaxCutProblem(
        num_qubits, ordered, tuple(words), coeffs, offset, values, energies
    )


def make_nws_problem(num_qubits: int = 4, seed: int = 0) -> MaxCutProblem:
    """构造 NWS 风格的 ``k=4, p=0.5`` 加权小世界 MaxCut 图。

    先建立环形四近邻格，再为每条原始格边以概率 ``p`` 尝试增加一条
    捷径边。实现只使用局部 :class:`random.Random`，故不需要 NetworkX；
    同一 ``seed`` 下图结构和边权均可复现。顶点数不超过四时，四近邻格
    退化为完全图。
    """
    num_qubits = _integer(num_qubits, "num_qubits", 2)
    seed = _integer(seed, "seed", 0)
    if num_qubits > 12:
        raise ValueError("num_qubits must be <= 12")
    rng = random.Random(seed)
    k, shortcut_probability = 4, 0.5
    edge_set: set[tuple[int, int]] = set()

    def add_edge(u: int, v: int) -> None:
        if u != v:
            edge_set.add(tuple(sorted((u, v))))

    if num_qubits <= k:
        for u, v in combinations(range(num_qubits), 2):
            add_edge(u, v)
    else:
        for u in range(num_qubits):
            for distance in range(1, k // 2 + 1):
                add_edge(u, (u + distance) % num_qubits)

        lattice_edges = tuple(sorted(edge_set))
        for u, _ in lattice_edges:
            if rng.random() < shortcut_probability:
                v = rng.randrange(num_qubits)
                if v != u:
                    add_edge(u, v)

    edges = [(u, v, 1.0 - rng.random()) for u, v in sorted(edge_set)]
    return make_maxcut_problem(num_qubits, edges)


def ansatz_generators(
    problem: MaxCutProblem, *, all_pairs: bool = True
) -> tuple[str, ...]:
    """按加权顶点度排序，低度端为 Z、高度端为 Y；同度时较大编号为 Z。"""
    vertex_weights = np.zeros(problem.num_qubits)
    for u, v, weight in problem.edges:
        vertex_weights[u] += abs(weight)
        vertex_weights[v] += abs(weight)
    pairs = (
        list(combinations(range(problem.num_qubits), 2))
        if all_pairs
        else [(u, v) for u, v, _ in problem.edges]
    )
    pairs.sort(key=lambda pair: tuple(sorted(vertex_weights[list(pair)])))
    words = []
    for u, v in pairs:
        z_qubit, y_qubit = (u, v) if vertex_weights[u] < vertex_weights[v] else (v, u)
        word = ["I"] * problem.num_qubits
        word[z_qubit], word[y_qubit] = "Z", "Y"
        words.append("".join(word))
    return tuple(words)


def make_ansatz(num_qubits: int, generators, parameters) -> Circuit:
    """制备 U_p ... U_1 |+>^n，每个 U_j=exp(-i theta_j P_j)。"""
    parameters = np.asarray(parameters, dtype=float)
    generators = tuple(generators)
    if parameters.shape != (len(generators),) or not np.all(np.isfinite(parameters)):
        raise ValueError("parameters must be a finite vector matching generators")
    circuit = Circuit(num_qubits, name="VarQITE Max-Cut")
    targets = list(range(num_qubits))
    circuit.h(targets)
    for word, theta in zip(generators, parameters):
        if (
            len(word) != num_qubits
            or set(word) - set("IYZ")
            or word.count("Y") != 1
            or word.count("Z") != 1
        ):
            raise ValueError("each generator must contain one Y, one Z and otherwise I")
        circuit.append(pauli_string_evolution(word, float(theta)), target=targets)
    return circuit


class CircuitEvaluator:
    """仅经 UnitaryLab 线路生成量子态；同一组 Z 样本复用到所有对角观测量。

    shots=None 用完整概率计算期望值；shots>0 用 result.sample 的经验分布。
    state 仅为基线诊断而保留，不参与有限 shots 更新。
    """

    def __init__(self, problem, generators, *, shots=None, seed=42, backend, device, dtype):
        if shots is not None:
            shots = _integer(shots, "shots", 1)
        seed = _integer(seed, "seed", 0)
        self.problem = problem
        self.generators = tuple(generators)
        self.shots = shots
        self.backend = backend
        self.device = device
        self.dtype = dtype
        self.rng = np.random.default_rng(seed)
        self.evaluations = 0
        self.build_seconds = 0.0
        self.execute_seconds = 0.0
        self.sample_seconds = 0.0

    def __call__(self, parameters):
        started = perf_counter()
        circuit = make_ansatz(self.problem.num_qubits, self.generators, parameters)
        built = perf_counter()
        result = circuit.execute(backend=self.backend, device=self.device, dtype=self.dtype)
        executed = perf_counter()
        state = np.asarray(result.state)
        probabilities = np.abs(state) ** 2
        probabilities /= probabilities.sum()
        if self.shots is not None:
            seed = int(self.rng.integers(0, 2**32))
            samples = result.sample(shots=self.shots, seed=seed)
            counts = np.bincount(
                [int(bits, 2) for bits in samples], minlength=len(state)
            )
            probabilities = counts / self.shots
        finished = perf_counter()
        self.evaluations += 1
        self.build_seconds += built - started
        self.execute_seconds += executed - built
        self.sample_seconds += finished - executed
        return probabilities, result


def imaginary_time_force(problem: MaxCutProblem, probabilities):
    """D_a=E <P_a>-<P_a H>，能量与相关函数使用同一个当前态分布。"""
    probabilities = np.asarray(probabilities, dtype=float)
    energy = float(probabilities @ problem.energies)
    centered = problem.energies - energy
    force = -(problem.eigenvalues @ (probabilities * centered))
    variance = float(probabilities @ centered**2)
    return force, energy, variance


def parameter_shift_matrix(evaluator: CircuitEvaluator, parameters) -> np.ndarray:
    """G_aj=1/2 d<P_a>/d theta_j；exp(-i theta P) 要求 pi/4 移位、差值除以 2。

    每个参数在独立的一次 Pauli 指数中出现。不能对参数共享的线路直接沿用。
    """
    parameters = np.asarray(parameters, dtype=float)
    matrix = np.empty((len(evaluator.problem.edges), len(parameters)))
    for j in range(len(parameters)):
        plus, minus = parameters.copy(), parameters.copy()
        plus[j] += np.pi / 4
        minus[j] -= np.pi / 4
        p_plus, _ = evaluator(plus)
        p_minus, _ = evaluator(minus)
        matrix[:, j] = evaluator.problem.eigenvalues @ (p_plus - p_minus) / 2
    return matrix


def solve_svd(matrix, force, rcond: float = 0.01):
    """截断 SVD 最小二乘解；零矩阵返回零速度，不对零奇异值求倒数。"""
    matrix, force = np.asarray(matrix, dtype=float), np.asarray(force, dtype=float)
    if matrix.ndim != 2 or min(matrix.shape) == 0 or force.shape != (matrix.shape[0],):
        raise ValueError("matrix must be nonempty and force must match its row count")
    if not np.all(np.isfinite(matrix)) or not np.all(np.isfinite(force)):
        raise ValueError("linear system must be finite")
    if not np.isfinite(rcond) or not 0 <= rcond < 1:
        raise ValueError("rcond must be finite and in [0,1)")
    left, singular, right = np.linalg.svd(matrix, full_matrices=False)
    threshold = max(rcond, np.finfo(float).eps * max(matrix.shape)) * singular[0]
    keep = singular > threshold
    velocity = np.zeros(matrix.shape[1])
    if np.any(keep):
        velocity = right[keep].T @ ((left[:, keep].T @ force) / singular[keep])
    diagnostics = {
        "rank": int(keep.sum()),
        "singular_values": singular.tolist(),
        "residual_norm": float(np.linalg.norm(matrix @ velocity - force)),
        "force_norm": float(np.linalg.norm(force)),
    }
    return velocity, diagnostics


@dataclass
class VarQITEResult:
    """已优化参数、逐步记录和实际末态测量计数。"""

    problem: MaxCutProblem
    generators: tuple[str, ...]
    parameters: np.ndarray
    initial_state: np.ndarray
    final_state: np.ndarray
    history: list[dict]
    counts: dict[str, int]
    timing: dict
    settings: dict

    @property
    def best_bitstring(self) -> str:
        """只在真实采样到的位串中选择割权最大者，同权时按字典序确定。"""
        return min(self.counts, key=lambda bits: (-self.problem.cut_value(bits), bits))

    @property
    def partition(self):
        """按顶点编号输出两组顶点；位串需先翻转到 q0,q1,...。"""
        bits = self.best_bitstring[::-1]
        return (
            [q for q, bit in enumerate(bits) if bit == "0"],
            [q for q, bit in enumerate(bits) if bit == "1"],
        )


def run_varqite(
    problem: MaxCutProblem,
    *,
    steps: int = 120,
    delta_tau: float = 0.2,
    schedule: str = "constant",
    rcond: float = 0.01,
    max_parameter_step: float | None = 0.2,
    shots: int | None = None,
    readout_shots: int = 4096,
    seed: int = 42,
    all_pairs: bool = True,
    initial_parameters=None,
    progress: bool = False,
    backend, device, dtype,
) -> VarQITEResult:
    """运行固定步数的 VAR-IT；穷举最优解不参与训练、步长或停止条件。

    max_parameter_step 对整个速度向量统一缩小步长，保留其方向；累计 tau
    记录实际步长。有限步 Euler、SVD 截断和 shots 均可能破坏能量单调性。
    history 包含初态及每次更新后的态，最后一行确实对应返回的参数。
    """
    steps = _integer(steps, "steps", 0)
    readout_shots = _integer(readout_shots, "readout_shots", 1)
    seed = _integer(seed, "seed", 0)
    if not np.isfinite(delta_tau) or delta_tau <= 0:
        raise ValueError("delta_tau must be finite and positive")
    if schedule not in ("constant", "sqrt"):
        raise ValueError("schedule must be constant or sqrt")
    if not np.isfinite(rcond) or not 0 <= rcond < 1:
        raise ValueError("rcond must be finite and in [0,1)")
    if max_parameter_step is not None and (
        not np.isfinite(max_parameter_step) or max_parameter_step <= 0
    ):
        raise ValueError("max_parameter_step must be finite and positive or None")
    started = perf_counter()
    generators = ansatz_generators(problem, all_pairs=all_pairs)
    parameters = (
        np.zeros(len(generators))
        if initial_parameters is None
        else np.array(initial_parameters, dtype=float, copy=True)
    )
    evaluator = CircuitEvaluator(
        problem, generators, shots=shots, backend=backend, seed=seed,
        device=device, dtype=dtype,
    )
    history, tau = [], 0.0
    initial_state = None
    for iteration in range(steps + 1):
        probabilities, execution = evaluator(parameters)
        force, energy, variance = imaginary_time_force(problem, probabilities)
        state = np.asarray(execution.state)
        if initial_state is None:
            initial_state = state.copy()
        # 以下精确诊断不参与 G、D、步长或终止判断。
        exact_probabilities = np.abs(state) ** 2
        exact_probabilities /= exact_probabilities.sum()
        row = {
            "iteration": iteration,
            "tau": tau,
            "energy": energy,
            "energy_exact": float(exact_probabilities @ problem.energies),
            "variance": variance,
            "parameters": parameters.tolist(),
            "step_size": None,
            "rank": None,
            "residual_norm": None,
        }
        history.append(row)
        if progress and (iteration % 10 == 0 or iteration == steps):
            print(f"step={iteration:3d} tau={tau:8.4f} E={energy:.9f}", flush=True)
        if iteration == steps:
            break
        matrix = parameter_shift_matrix(evaluator, parameters)
        velocity, diagnostics = solve_svd(matrix, force, rcond)
        dt = delta_tau if schedule == "constant" else delta_tau / np.sqrt(iteration + 1)
        max_velocity = float(np.max(np.abs(velocity)))
        if max_parameter_step is not None and max_velocity > 0:
            dt = min(dt, max_parameter_step / max_velocity)
        row.update(diagnostics)
        row["step_size"] = float(dt)
        parameters += dt * velocity
        tau += float(dt)
    trained = perf_counter()
    counts = dict(
        sorted(Counter(execution.sample(shots=readout_shots, seed=seed)).items())
    )
    finished = perf_counter()
    return VarQITEResult(
        problem,
        generators,
        parameters.copy(),
        initial_state,
        state.copy(),
        history,
        counts,
        {
            "training_seconds": trained - started,
            "readout_seconds": finished - trained,
            "total_seconds_excluding_imports_and_problem": finished - started,
            "circuit_build_seconds": evaluator.build_seconds,
            "circuit_execute_seconds": evaluator.execute_seconds,
            "distribution_and_sampling_seconds": evaluator.sample_seconds,
            "circuit_evaluations": evaluator.evaluations,
            "training_shots": 0 if shots is None else evaluator.evaluations * shots,
        },
        {
            "steps": steps,
            "delta_tau": delta_tau,
            "schedule": schedule,
            "rcond": rcond,
            "max_parameter_step": max_parameter_step,
            "shots": shots,
            "readout_shots": readout_shots,
            "seed": seed,
            "backend": backend,
            "all_pairs": all_pairs,
        },
    )


def exact_imaginary_time(problem: MaxCutProblem, tau: float, initial_state=None):
    """小规模经典验证：归一化 exp(-tau H)|psi0>，绝不用于参数训练。"""
    if not np.isfinite(tau) or tau < 0:
        raise ValueError("tau must be finite and non-negative")
    size = len(problem.energies)
    state = (
        np.ones(size, dtype=complex) / np.sqrt(size)
        if initial_state is None
        else np.asarray(initial_state, dtype=complex)
    )
    if (
        state.shape != (size,)
        or not np.all(np.isfinite(state))
        or not np.isclose(np.linalg.norm(state), 1, rtol=1e-10, atol=1e-12)
    ):
        raise ValueError("initial_state must be a finite normalized statevector")
    # 只在初态非零支撑上平移能量，避免缺少基态分量时整体下溢。
    support = np.abs(state) > 0
    shift = np.min(problem.energies[support])
    evolved = np.zeros_like(state)
    evolved[support] = state[support] * np.exp(
        -tau * (problem.energies[support] - shift)
    )
    return evolved / np.linalg.norm(evolved)


def classical_diagnostics(result: VarQITEResult) -> dict:
    """训练后穷举验证与精确 ITE 对照；所有最优割互补位串一并计入。"""
    problem = result.problem
    minimum = float(np.min(problem.energies))
    mask = np.isclose(problem.energies, minimum, rtol=1e-10, atol=1e-12)
    ground_indices = np.flatnonzero(mask)
    times = [row["tau"] for row in result.history]
    reference = [
        exact_imaginary_time(problem, tau, result.initial_state) for tau in times
    ]
    final_p = np.abs(result.final_state) ** 2
    final_p /= final_p.sum()
    reference_energy = [
        float(np.abs(state) ** 2 @ problem.energies) for state in reference
    ]
    return {
        "optimal_cut": -minimum,
        "ground_energy": minimum,
        "optimal_bitstrings": [
            format(int(index), f"0{problem.num_qubits}b") for index in ground_indices
        ],
        "ground_probability": float(final_p[mask].sum()),
        "final_energy": float(final_p @ problem.energies),
        "energy_gap_to_optimum": float(final_p @ problem.energies) - minimum,
        "best_sampled_bitstring": result.best_bitstring,
        "best_sampled_cut": problem.cut_value(result.best_bitstring),
        "partition": result.partition,
        "sampled_mean_cut": sum(
            problem.cut_value(bits) * count for bits, count in result.counts.items()
        )
        / sum(result.counts.values()),
        "reference_energies": reference_energy,
        "reference_ground_probabilities": [
            float(np.sum(np.abs(state[mask]) ** 2)) for state in reference
        ],
        "final_ite_fidelity": float(
            abs(np.vdot(reference[-1], result.final_state)) ** 2
        ),
    }


def plot_convergence(result: VarQITEResult, diagnostics=None):
    """能量曲线和末态测量直方图；明确区分期望值、单次候选与经典基线。"""
    import matplotlib.pyplot as plt

    diagnostics = classical_diagnostics(result) if diagnostics is None else diagnostics
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), constrained_layout=True)
    times = [row["tau"] for row in result.history]
    axes[0].plot(
        times,
        [row["energy_exact"] for row in result.history],
        label="VarQITE (statevector)",
    )
    if result.settings["shots"] is not None:
        axes[0].plot(
            times,
            [row["energy"] for row in result.history],
            alpha=0.5,
            label="Training estimate (shots)",
        )
    axes[0].plot(
        times, diagnostics["reference_energies"], "--", label="Exact imaginary time"
    )
    axes[0].axhline(
        diagnostics["ground_energy"],
        color="black",
        linestyle=":",
        label="Exhaustive optimum",
    )
    axes[0].set(
        xlabel="Accumulated imaginary time",
        ylabel="Energy = - expected cut",
        title="VarQITE convergence",
    )
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.25)
    observed = sorted(result.counts, key=lambda bits: (-result.counts[bits], bits))[:16]
    ground = set(diagnostics["optimal_bitstrings"])
    total = sum(result.counts.values())
    axes[1].bar(
        observed,
        [result.counts[bits] / total for bits in observed],
        color=["#df8c3b" if bits in ground else "#4477aa" for bits in observed],
    )
    axes[1].set(
        xlabel="Measured bitstring (q[n-1] ... q[0])",
        ylabel="Observed frequency",
        title="Final samples (orange = optimal cut; top 16)",
    )
    axes[1].tick_params(axis="x", rotation=60)
    return fig



class VarQITEAlgorithm(BaseAlgorithm):
    """Variational quantum imaginary-time evolution for weighted MaxCut."""

    def __init__(self, text_mode: str = "plain", algo_dir: str = None):
        if algo_dir is None:
            _this = os.path.abspath(__file__)
            _directory = os.path.dirname(_this)
            algo_dir = os.path.join(
                os.getcwd(), "results",
                os.path.basename(os.path.dirname(_directory)),
                os.path.basename(_directory),
            )
        os.makedirs(algo_dir, exist_ok=True)
        super().__init__(
            name="VarQITE Algorithm",
            prefix="VARQITE",
            text_mode=text_mode,
            algo_dir=algo_dir,
        )

    def run(
        self,
        qubits: int = 4,
        steps: int = 120,
        delta_tau: float = 0.2,
        readout_shots: int = 4096,
        backend: str = 'cpp',
        device='cpu', dtype=np.complex128,
    ) -> Dict[str, Any]:
        """Run VarQITE on a reproducible Newman-Watts-Strogatz MaxCut graph."""
        qubits = int(qubits)
        steps = int(steps)
        delta_tau = float(delta_tau)
        readout_shots = int(readout_shots)
        backend = str(backend).lower()
        self.update_input(
            {
                "Graph Qubits": qubits,
                "VarQITE Steps": steps,
                "Imaginary Time Step": delta_tau,
                "Readout Shots": readout_shots,
                "Backend": backend,
            }
        )
        self.log("Stage 1/4: Generating the weighted NWS MaxCut instance...")
        problem = make_nws_problem(qubits, seed=0)
        self.log(f"  Graph edges: {len(problem.edges)}")
        self.log("Stage 2/4: Building the ZY ansatz and running VarQITE updates...")
        started = perf_counter()
        result = run_varqite(
            problem,
            steps=steps,
            delta_tau=delta_tau,
            readout_shots=readout_shots,
            seed=42,
            backend=backend,
            progress=False,
            device=device, dtype=dtype,
        )
        elapsed = perf_counter() - started
        self.log("Stage 3/4: Computing exact-imaginary-time and MaxCut diagnostics...")
        diagnostics = classical_diagnostics(result)
        self.log("Stage 4/4: Exporting the final ansatz and convergence diagnostics...")
        self.log(f"  Final energy: {diagnostics['final_energy']:.9f}")
        self.log(f"  Best sampled cut: {diagnostics['best_sampled_cut']:.9f}")
        self.log(f"  Ground-space probability: {diagnostics['ground_probability']:.6f}")

        self.status = "success"
        self.summary = (
            f"VarQITE completed for {qubits}-qubit MaxCut. "
            f"Final energy = {diagnostics['final_energy']:.6f}; "
            f"best sampled cut = {diagnostics['best_sampled_cut']:.6f}."
        )
        output = {
            "Final Energy": diagnostics["final_energy"],
            "Optimal Cut": diagnostics["optimal_cut"],
            "Energy Gap to Optimum": diagnostics["energy_gap_to_optimum"],
            "Ground-space Probability": diagnostics["ground_probability"],
            "Best Sampled Bitstring": diagnostics["best_sampled_bitstring"],
            "Best Sampled Cut": diagnostics["best_sampled_cut"],
            "Partition": diagnostics["partition"],
            "Final ITE Fidelity": diagnostics["final_ite_fidelity"],
            "Circuit Evaluations": result.timing["circuit_evaluations"],
            "Training Time (s)": result.timing["training_seconds"],
            "Total Time (s)": result.timing["total_seconds_excluding_imports_and_problem"],
            "Wall Time (s)": elapsed,
        }
        self.update_output(output)

        ansatz = make_ansatz(problem.num_qubits, result.generators, result.parameters)
        try:
            circuit_path = self.save_circuit(ansatz, name="varqite_ansatz")
        except ModuleNotFoundError as error:
            if error.name != "pylatexenc":
                raise
            circuit_path = None
            self.log(
                "  Circuit SVG was skipped because optional dependency "
                "'pylatexenc' is unavailable. Install it with: "
                "py -3 -m pip install pylatexenc"
            )

        figure = plot_convergence(result, diagnostics)
        convergence_path = os.path.join(self.algo_dir, "varqite_convergence.svg")
        figure.savefig(convergence_path, format="svg", bbox_inches="tight")
        import matplotlib.pyplot as plt
        plt.close(figure)
        self.log(f"  Convergence plot saved: {convergence_path}")

        filename = self.save_txt()
        return self._build_return_dict(
            True, circuit_path, [filename, convergence_path], ansatz
        )


def test(
    qubits: int = 4,
    steps: int = 120,
    delta_tau: float = 0.2,
    readout_shots: int = 4096,
) -> Dict[str, Any]:
    """Test entry point for the VarQITE MaxCut workflow."""
    return VarQITEAlgorithm(text_mode="legacy").run(
        qubits=int(qubits),
        steps=int(steps),
        delta_tau=float(delta_tau),
        readout_shots=int(readout_shots),
    )


if __name__ == "__main__":
    qubits = 4  # [PARAM]
    steps = 120  # [PARAM]
    delta_tau = 0.2  # [PARAM]
    readout_shots = 4096  # [PARAM]
    test(qubits, steps, delta_tau, readout_shots)


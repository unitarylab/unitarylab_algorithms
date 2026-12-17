# 变分量子线性求解器（VQLS）

## 算法简介

VQLS 使用参数化量子线路和经典优化器近似求解

$$A|x\rangle=|b\rangle.$$

矩阵 $A$ 首先分解为 Pauli 算符线性组合，硬件高效 Ansatz 制备候选态 $|x(\theta)\rangle$，随后由 COBYLA 优化参数，使 $A|x(\theta)\rangle$ 与归一化右端态 $|b\rangle$ 尽可能一致。

## 参数设置

| 参数 | 含义 | 默认值 |
|---|---|---:|
| `n_qubits` | 演示问题的系统量子比特数，矩阵维数为 $2^n$ | `2` |
| `cost_function` | `local_ht`、`local_classical` 或 `global` | `local_ht` |
| `n_layers` | 硬件高效 Ansatz 层数 | `2` |
| `maxiter` | COBYLA 最大目标函数计算次数 | `200` |
| `tol` | COBYLA 收敛容差 | `1e-6` |
| `seed` | 变分参数初始化随机种子 | `42` |

标准 `test()` 和前端入口自动构造条件良好的对角矩阵：

$$A=\operatorname{diag}(1,\ldots,2),\qquad b_i=1/\sqrt{2^n}.$$

## 三种代价函数

- `local_ht`：使用 Hadamard-test 量子线路计算局部代价，能够返回代表性 Hadamard-test 电路，但模拟较慢。
- `local_classical`：使用等价的经典矩阵运算计算局部代价，适合快速验证。
- `global`：最小化 $1-|\langle b|A|x\rangle/\|A|x\rangle\||^2$，计算最直接。

## 标准用法

```python
from algorithms.linear_algebra.vqls import test

result = test(
    n_qubits=2,
    cost_function="local_ht",
    n_layers=2,
    maxiter=200,
    tol=1e-6,
    seed=42,
)
```

## 自定义矩阵

高级 Python 用户可以直接调用 `run()`：

```python
import numpy as np
from algorithms.linear_algebra.vqls import VQLSAlgorithm

A = np.array([[1.5, 0.2], [0.2, 1.8]])
b = np.array([1.0, 0.5])
result = VQLSAlgorithm().run(
    A=A,
    b=b,
    cost_function="local_classical",
    n_layers=2,
    maxiter=200,
    tol=1e-6,
    seed=42,
)
```

`A` 必须为边长是 2 的整数次幂的方阵，`b` 的长度必须与矩阵维数一致且不能为零向量。

## 运行流程

1. 验证并归一化输入，计算矩阵条件数。
2. 将 $A$ 分解为 Pauli 字符串线性组合。
3. 构造由单量子比特旋转和环形 CNOT 组成的硬件高效 Ansatz。
4. 根据选定方法构造代价函数。
5. 使用 COBYLA 优化参数。
6. 比较量子解态和经典解态，并导出代表性电路与结果。

## 输出

主要输出包括解态保真度、$A|x\rangle$ 与 $|b\rangle$ 的保真度、条件数、优化器收敛状态、函数计算次数、最终代价、量子解态、经典参考解态、代价历史和计算时间。

## 使用边界

- VQLS 输出的是归一化量子态，不直接恢复经典解向量的整体模长。
- 收敛效果取决于 Ansatz 表达能力、初始参数、矩阵条件数和优化预算。
- 增加 `n_layers` 可以提高表达能力，也会增加参数数量和优化难度。
- `local_ht` 的电路模拟开销通常高于另外两种模式。
- `run()` 的 `epsilon` 设置局部代价目标。`Cost Target Reached` 记录是否达到该目标，COBYLA 按自身条件完成优化。
- 封装通过求解器的缩放因子恢复归一化量子态。缩放因子为零时，报告中的量子解态字段为空。
- 算法不固定后端，执行时遵循当前 UnitaryLab 的默认 backend 配置。

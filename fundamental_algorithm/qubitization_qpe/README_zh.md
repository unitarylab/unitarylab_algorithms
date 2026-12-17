# Qubitization QPE 量子化相位估计

## 算法简介

本模块使用 UnitaryLab 实现基于 LCU 块编码和 qubitization walk 的量子相位估计。输入为实系数 Pauli Hamiltonian

$$H=\sum_j a_jP_j,$$

令 $s=\sum_j|a_j|$，算法从 QPE 相位 $\phi$ 恢复能量

$$E=E_{\mathrm{offset}}+s\cos(2\pi\phi).$$

内置示例为 4 个系统量子比特、15 个 Pauli 项的 H₂ Hamiltonian。

## 运行流程

1. 验证并合并 Pauli 项，将负系数符号吸收到对应 Pauli 酉算符中。
2. 使用 UnitaryLab `LCU` 构造 PREPARE–SELECT–PREPARE† 块编码。
3. 在标签寄存器上构造零态反射，并组成 qubitization walk。
4. 使用 `standard` 或 `optimized` QPE 提取本征相位。
5. 将相位分布转换为能量分布，并与经典精确对角化结果比较。

## 参数设置

| 参数 | 含义 | 默认值 |
|---|---|---:|
| `problem_type` | `h2` 或 `custom` | `h2` |
| `terms` | custom 模式的 Pauli 项 JSON | 空 |
| `phase_bits` | QPE 相位寄存器位数 | `5` |
| `initial_basis` | 初始计算基整数；留空使用预设值 | 空 |
| `method` | `standard` 或 `optimized` | `optimized` |
| `shots` | `0` 为精确概率，否则为采样次数 | `0` |
| `seed` | 有限 shots 随机种子 | `42` |
| `energy_offset` | 能量平移量 | `0.0` |

自定义 Pauli 项示例：

```json
[["ZI", -0.7], ["IZ", -0.7], ["XX", 0.3]]
```

所有 Pauli 字符串必须等长，只能包含 `I`、`X`、`Y`、`Z`，系数必须为有限实数。字符串从左到右表示 $q_0,q_1,\ldots$。

## 标准封装用法

```python
from algorithms import QubitizationQPEAlgorithm

result = QubitizationQPEAlgorithm().run(
    problem_type="custom",
    terms='[["Z", -1.0]]',
    phase_bits=3,
    initial_basis=0,
    method="optimized",
    shots=0,
)
print(result["QPE Ground Candidate"])
```

## 高级 Python 接口

模块还提供 `block_encoding`、`build_qpe`、`run_qpe`、`build_unitary_qpe`、`run_unitary_qpe` 和 `exact_ground_energy`。一般酉矩阵或 UnitaryLab `Circuit` 可通过 `run_unitary_qpe` 直接估计本征相位；该高级接口不作为前端参数暴露。

## Standard 与 Optimized

| 方法 | 受控 walk | 无控制 walk | 额外受控反射 |
|---|---:|---:|---:|
| `standard` | $2^t-1$ | 0 | 0 |
| `optimized` | 1 | $2^{t-1}-1$ | $2(t-1)$ |

`optimized` 利用 qubitization walk 的反射共轭关系。对本模块自己构造的 Pauli qubitization walk，该条件成立；对一般未知酉算符应使用 `standard`，除非同时提供满足条件的 Hermitian 反射。

## 输出

输出包括相位概率、能量分布、经典基态能量、QPE 基态候选、候选概率、绝对误差、标签零态概率、寄存器宽度和 walk 调用统计。文本结果始终保存；缺少可选依赖 `pylatexenc` 时只跳过 SVG 绘图。

## 使用边界

- 最大概率峰不一定对应基态。QPE 能否观察到基态取决于初态和基态子空间的重叠。
- `phase_bits` 每增加 1，格点数翻倍，同时线路和态向量模拟成本显著增加。
- 经典 baseline 使用稠密矩阵，只支持最多 10 个系统量子比特。
- 模拟保护阈值默认为总计 20 个量子比特，这不是算法理论上限。
- 一般酉矩阵验证最多支持 8 个目标量子比特。
- H₂ 系数已包含常数贡献，不应再次通过 `energy_offset` 加入同一常数。
- 当前执行使用理想 NumPy 状态向量；有限 shots 仅模拟抽样，不包含硬件噪声。

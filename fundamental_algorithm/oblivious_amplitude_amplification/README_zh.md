# 无感知振幅放大（OAA）

## 算法简介

无感知振幅放大（Oblivious Amplitude Amplification，OAA）用于放大 LCU block encoding 中 block 辅助寄存器为全零的 good 分支。与普通振幅放大不同，OAA 的反射只识别 block 子空间，不依赖数据态的具体制备线路。

对于 Pauli LCU

$$A=\sum_j\alpha_jP_j,\qquad s=\sum_j|\alpha_j|,$$

UnitaryLab `LCU` 构造的编码满足

$$W|0^l\rangle|\psi\rangle=|0^l\rangle\frac{A|\psi\rangle}{s}+|\mathrm{bad}\rangle.$$

OAA 使用 block 全零反射 $S_0$ 和迭代

$$Q=-WS_0W^\dagger S_0$$

放大 good block。

## 参数设置

| 参数 | 含义 | 默认值 |
|---|---|---:|
| `pauli_terms` | 逗号分隔的等长 Pauli 字符串 | `ZX,XZ,XX,ZZ` |
| `coefficients` | 与 Pauli 项一一对应的实系数 | `0.5,0.5,0.5,0.5` |
| `reps` | OAA 迭代次数 | `1` |
| `shots` | `0` 不采样，否则为采样次数 | `4096` |
| `seed` | 采样随机种子 | `42` |

所有 Pauli 字符串只能包含 `I`、`X`、`Y`、`Z` 且长度相同。重复项会合并，负系数通过 Pauli 子线路的全局相位处理。

## 标准用法

```python
from algorithms import ObliviousAmplitudeAmplificationAlgorithm

result = ObliviousAmplitudeAmplificationAlgorithm().run(
    pauli_terms="ZX,XZ,XX,ZZ",
    coefficients="0.5,0.5,0.5,0.5",
    reps=1,
    shots=4096,
    seed=42,
)
print(result["Probability Before OAA"])
print(result["Probability After OAA"])
```

## 高级接口

Python 用户可以调用 `run_oaa(..., psi=state)` 或 `analyze(...)` 传入自定义归一化数据态。标准前端自动使用维数匹配的 $|0\cdots0\rangle$，不暴露复数状态向量参数。

## 标准 OAA 条件

统一的二维旋转公式要求

$$A^\dagger A=c^2I,$$

即 $A/c$ 为酉矩阵。此时令 $\sin\theta=c/s$，执行 $r$ 次后的理论成功概率为

$$p_r=\sin^2((2r+1)\theta).$$

封装会输出 `Standard OAA Promise Satisfied` 和理论概率。若条件不成立，线路仍可模拟，但不会声称具有标准 OAA 的精确放大保证，理论概率返回空值。这不等于 Robust OAA。

## 输出

输出包括放大前后成功概率、采样成功频率、理论成功概率、条件输出保真度、LCU 缩放、酉比例因子、迭代次数以及 data/block 量子比特数。完整状态向量和实际执行线路保留在返回字典的 `result` 中，不写入普通文本日志。

算法按 `reps` 执行完整线路，但电路图固定展示一轮 OAA，避免迭代次数较大时图像过长。缺少可选依赖 `pylatexenc` 时只跳过 SVG 绘图。

## 使用边界

- OAA 概率周期振荡，`reps` 越大不一定越好，过度旋转可能降低成功概率。
- 单项非零 Pauli LCU 不需要 block 辅助量子比特，成功概率已经为 1，只允许 `reps=0`。
- 一般 Hermitian 算符不一定满足标准 OAA 条件；哈密顿量模拟通常对近似酉演化使用 Robust OAA。
- 当前实现为理想 NumPy 状态向量模拟，不包含硬件噪声，资源随量子比特数指数增长。

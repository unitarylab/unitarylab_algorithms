# 快速量子梯度估计

## 算法简介

本模块封装 Jordan 快速量子梯度估计算法。算法在估计点附近建立离散坐标叠加态，将函数值编码为相位，再对各坐标寄存器执行逆量子傅里叶变换，从测量峰值中读取梯度。实现完全位于 `algorithms` 目录内，不依赖原始交付目录。

## 运行流程

1. 按 `n` 为每个坐标轴建立均匀网格，并制备等幅叠加态。
2. 在 `x0` 附近计算函数值，通过 `direct` 或 `kickback` 方式写入相位。
3. 对每个坐标寄存器执行 IQFT。
4. 从联合概率分布或有限 shots 采样中读取梯度，并保存结果与可选电路图。

## 参数

| 参数 | 含义 | 默认值 |
|---|---|---:|
| `function_type` | 内置测试函数：`linear_1d` 或 `cross_term_2d` | `linear_1d` |
| `n` | 每个坐标轴的量子比特数；多维时用逗号分隔 | `3` |
| `l` | 估计点附近的局部采样尺度，必须为正数 | `0.5` |
| `m` | 各轴梯度周期，可用单值或逗号分隔 | `2.0` |
| `x0` | 梯度估计位置，多维时用逗号分隔 | `0.0` |
| `phase_method` | `direct` 或 `kickback` | `direct` |
| `phase_bits` | kickback 辅助相位寄存器位数 | `3` |
| `shots` | `0` 使用精确概率，正整数进行采样 | `0` |

## Python 用法

```python
from algorithms import FastGradientEstimationAlgorithm

result = FastGradientEstimationAlgorithm().run(
    function_type="cross_term_2d",
    n="2,3",
    l=0.1,
    m="1.0,2.0",
    x0="0.0,0.0",
    phase_method="direct",
    shots=0,
)
print(result["Quantum Gradient Estimate"])
```

自定义 Python 函数可直接使用核心接口：

```python
def f(x):
    return 0.5 * x + 0.25

result = FastGradientEstimationAlgorithm.run_gradient(
    f, n=3, l=0.5, m=2.0, x0=[0.0]
)
print(result["gradient_estimate"])
```

## 输出

封装入口返回梯度估计、精确参考梯度、L2 误差、峰值概率、分辨率、梯度区间、量子比特数和函数求值次数，并保存文本结果。若安装了 `pylatexenc`，还会保存 SVG 电路图；未安装时仅跳过绘图，不影响算法运行。

## 使用边界

- 相位编码表示周期量，梯度需落在 `m` 定义的可解析区间内，否则会发生混叠。
- `n` 越大分辨率越高，但状态向量规模和函数求值次数按指数增长。
- `kickback` 额外使用 `phase_bits` 个量子比特，适合验证相位回踢构造；大规模模拟时资源需求更高。
- 算法依赖函数在 `x0` 附近近似线性。曲率较大时应减小 `l`，并检查概率峰是否集中。

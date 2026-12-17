# Schrödingerization 线性方程求解器

## 参数设置

- `A`：实对称正定系数矩阵；非 2 的幂维度会在内部自动补齐。
- `b`：有限且非零的右端向量。
- `epsilon`：目标相对残差，要求位于 `(0, 1)`，默认 `1e-5`。
- `n_p`：p 寄存器量子比特数，默认 `11`。
- `smoothness`：初态包络光滑度，可选 `c2`、`c4`、`c6` 或 `cinf`，默认 `c6`。
- Python 调用可选 `backend`、`device` 和 `dtype`；未指定后端时使用 `Circuit.execute()` 的默认后端。例如可传 `backend="numpy"` 在 CPU 上运行。

> **总结**：该求解器将实 SPD 线性方程映射为 Schrödingerization 演化，使用 Nagy 块编码和 QSVT 演化，并从指定 p 网格点恢复近似解。

---

## 运行流程

1. 检查输入线性方程是否为实对称正定系统，并在需要时补齐到 2 的幂维度。
2. 构造矩阵与频率算子的 Nagy 块编码。
3. 根据谱界、目标误差和包络光滑度生成 Schrödingerization 网格。
4. 为偶、奇两个 QSVT 通道合成相位序列。
5. 通过 `Circuit.execute()` 执行电路，并在选定 p 网格点恢复解向量。
6. 输出实际相对残差；算法不会使用经典残差校正改变量子结果。

## 核心思想

对于 `Ax=b`，算法把求逆问题嵌入到 Schrödingerization 演化中。p 寄存器离散辅助坐标，矩阵项和频率项采用 Nagy 块编码，QSVT 逼近演化多项式；在满足条件的 p 读出点提取振幅即可得到解的近似。

## 复杂度与限制

- 总量子比特数为 `n + n_p + 7`，其中 `n = ceil(log2(dim(A)))`。
- 增大 `n_p` 会提高 p 网格分辨率，但 statevector 内存开销指数增长。
- 输入矩阵必须为实对称正定矩阵。
- 数值构建使用 NumPy 和 SciPy；电路模拟还需要所选 UnitaryLab 后端的依赖。

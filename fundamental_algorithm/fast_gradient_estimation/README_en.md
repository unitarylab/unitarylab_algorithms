# Fast Quantum Gradient Estimation

## Overview

This module packages Jordan's fast quantum gradient-estimation algorithm. It prepares a coordinate-grid superposition around an evaluation point, encodes function values as phases, applies an inverse QFT to every coordinate register, and decodes the gradient from the resulting probability peak. The implementation is self-contained under `algorithms` and does not import the original delivery package.

## Workflow

1. Build a uniform grid with `n` qubits per coordinate axis.
2. Encode sampled function values with a `direct` diagonal phase oracle or a `kickback` phase register.
3. Apply IQFT independently to each coordinate register.
4. Decode the joint distribution exactly or from finite-shot samples and export the result.

## Parameters

| Parameter | Meaning | Default |
|---|---|---:|
| `function_type` | Built-in example: `linear_1d` or `cross_term_2d` | `linear_1d` |
| `n` | Qubits per axis; comma-separated for multiple axes | `3` |
| `l` | Positive local sampling scale | `0.5` |
| `m` | Gradient period for each axis | `2.0` |
| `x0` | Evaluation coordinates | `0.0` |
| `phase_method` | `direct` or `kickback` | `direct` |
| `phase_bits` | Ancillary phase-register width for kickback | `3` |
| `shots` | `0` for exact probabilities, otherwise sample count | `0` |

## Usage

```python
from algorithms import FastGradientEstimationAlgorithm

result = FastGradientEstimationAlgorithm().run(
    function_type="cross_term_2d", n="2,3", l=0.1,
    m="1.0,2.0", x0="0.0,0.0", phase_method="direct", shots=0,
)
print(result["Quantum Gradient Estimate"])
```

For a custom callable, use `run_gradient` directly:

```python
def f(x):
    return 0.5 * x + 0.25

result = FastGradientEstimationAlgorithm.run_gradient(
    f, n=3, l=0.5, m=2.0, x0=[0.0]
)
```

## Outputs and limitations

The wrapper reports the estimated and reference gradients, L2 error, peak probability, resolution, gradient interval, qubit count, and function-evaluation count. A text report is always saved. SVG export is optional and requires `pylatexenc`; a missing renderer only skips drawing.

Gradient values must lie within the periodic interval selected by `m`, otherwise aliasing occurs. Increasing `n` improves resolution but increases statevector and oracle costs exponentially. Kickback mode adds `phase_bits` ancillary qubits. For strongly curved functions, reduce `l` and inspect whether the probability mass remains concentrated around one peak.

# Quantum Autoencoder

## Parameter Settings

- `cost` selects `swap`, `z`, or `both`. The default is `both`.
- `init` selects seeded `random` weights or the built-in `pretrained` weights. The default is `random`.
- `epochs` is a nonnegative training epoch count. The default `auto` uses 40 epochs for random weights and 0 for pretrained weights.
- `batch_size` is the number of samples per update. The default is `1`. A value of `3` or more uses all training samples in one update per epoch.
- `learning_rate` is a finite positive step size. The default is `1.0`.
- `shots` is the sample count per evaluation. The default is `4096`. Use `0` for exact statevector probabilities.
- `seed` is a nonnegative integer controlling initialization, batch order, and sampling. The default is `0`.

> **Summary** Given the three built-in four-qubit domain-wall samples and training settings, the algorithm applies parameter-shift gradient training to a variational encoder and outputs loss histories, reconstructions, runtime, and circuit diagrams.

---

## Table of Contents

- [Execution Flow](#execution-flow)
- [Core Idea](#core-idea)
- [Mathematical Principles](#mathematical-principles)
- [Algorithm Steps](#algorithm-steps)
- [Quantum Advantage](#quantum-advantage)
- [Complexity Analysis](#complexity-analysis)
- [Applications and Impact](#applications-and-impact)

---

## Execution Flow

1. **Prepare the data and initialization.** Load the built-in domain-wall samples and select the initial weights.
2. **Train and reconstruct.** Train one independent encoder per loss. `result["models"]` contains `weights`, `loss_history`, and `reconstructions` for each model. A reconstruction records its input, most probable decoded bit string, its probability, and whether it matches the input.
3. **Export the results.** The default output directory is `results/quantum_machine_learning/quantum_autoencoder/`. `circuit_path` points to the first model's reconstruction SVG. Other diagrams are listed under `plot`.

Import `QuantumAutoencoderAlgorithm` from `algorithms` and call `QuantumAutoencoderAlgorithm().run(init="pretrained", shots=0)` to evaluate the pretrained weights using exact probabilities.

---

## Core Idea

The same encoder processes `[0,0,1,1]`, `[0,0,0,1]`, and `[0,1,1,1]`. It concentrates information on `q0, q1` and steers `q2, q3` toward the all-zero state. The samples share a parameterized circuit, so the same inverse circuit can reconstruct them. The output probabilities sum over the discarded register.

---

## Mathematical Principles

### Input encoding

$R_Y(\pi x_q)$ loads feature $x_q$ onto qubit $q$. `q0` is the least significant statevector bit.

### Loss functions

Let $F_T=\Pr(q_2q_3=00)$. The test qubit in the SWAP test has Z expectation $F_T$. The local loss directly adds the probabilities of measuring each trash qubit in state 1. The losses are

$$
\ell_{\mathrm{swap}}=\frac{1-F_T}{2},\qquad
\ell_Z=\sum_{q=2}^3\frac{1-\langle Z_q\rangle}{2}.
$$

Both are zero when the trash register is in the all-zero state.

---

## Algorithm Steps

1. Build two layers of $R_Y$ rotations and nearest-neighbor CX chains, followed by one $R_Y$ on each trash qubit, for ten trainable angles.
2. Train each selected loss independently. Update weights with the mean parameter-shift gradient over each batch.
3. Encode each input, swap old trash qubits with fresh zero-state qubits, and apply the inverse encoder.
4. Marginalize the old trash register or tally measured samples to report the most probable decoded bit string.

---

## Quantum Advantage

| Task | Classical | Quantum |
| --- | --- | --- |
| Represent the compressed $m$-qubit pure state | $2^m$ complex amplitudes in a dense representation | $m$ qubits, with $m=2$ here |

This comparison describes a storage representation. A runtime speedup would require separate evidence.

---

## Complexity Analysis

- **Qubit count.** The SWAP-test, local loss, and reconstruction circuits use seven, four, and six qubits, respectively.
- **Circuit depth.** For $n$ input qubits and $t$ trash qubits, the encoder's $t$ sequential CX chains have $O(nt)$ depth.
- **Circuit evaluations.** For each loss, $M$ examples, $P$ parameters, and $E$ epochs require $2PME$ shifted-circuit evaluations, plus $M(E+1)$ evaluations to track the loss. Finite sampling adds work to each evaluation.

---

## Applications and Impact

- Demonstrate compression and recovery of domain-wall states with shared variational parameters.
- Use `anomaly` to flag mismatches between the most probable reconstruction and the input bit string.
- Compare how random initialization and finite sampling affect the loss and reconstruction.

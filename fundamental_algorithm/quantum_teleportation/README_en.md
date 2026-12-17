# Quantum Teleportation

## Parameter Settings

- `alpha` and `beta` are the finite real or complex input amplitudes. Both default to `0.7071067811865475`, which prepares the state $|+\rangle$. The squared magnitudes must sum to one.
- `shots` defaults to `2048`. Use `0` to skip count sampling.
- `seed` defaults to `2026` and controls the projective measurement and sampling.

> **Summary** — Teleport a single-qubit state and verify Bob's corrected state for every Bell measurement outcome.

## Table of Contents

- [Execution Flow](#execution-flow)
- [Core Idea](#core-idea)
- [Mathematical Principles](#mathematical-principles)
- [Algorithm Steps](#algorithm-steps)
- [Quantum Advantage](#quantum-advantage)
- [Complexity Analysis](#complexity-analysis)
- [Applications and Impact](#applications-and-impact)

## Execution Flow

Run `python -m algorithms.fundamental_algorithm.quantum_teleportation.algorithm` from the repository root. To specify amplitudes in Python, call `QuantumTeleportationAlgorithm().run(alpha=0.6, beta=0.8j)` after importing the class from `algorithms`.

The result contains the four branch probabilities and fidelities, the sampled Alice bits in $(q_0,q_1)$ order, Bob's corrected state, and Alice and Bob counts. The SVG and returned circuit show the equivalent coherent corrections with deferred measurement. The simulation of classical feedback measures Alice's bits before applying corrections.

## Core Idea

Alice and Bob share an entangled pair. Alice measures her two qubits in the Bell basis and sends the two bits to Bob. Those bits select the correction on Bob's qubit.

## Mathematical Principles

For input $|\psi\rangle=\alpha|0\rangle+\beta|1\rangle$ and Alice outcomes $(a,b)$, Bob initially holds $X^b Z^a|\psi\rangle$. Applying $X^b$ and then $Z^a$ restores $|\psi\rangle$. Each outcome has probability $1/4$.

## Algorithm Steps

1. Prepare the input on $q_0$ and a Bell pair on $(q_1,q_2)$.
2. Apply the Bell basis transform and projectively measure $(q_0,q_1)$.
3. Apply the Pauli corrections to $q_2$ and verify its fidelity against the input.
4. Sample Alice's outcomes and Bob's corrected computational-basis counts if requested.

## Quantum Advantage

The protocol transfers an unknown quantum state using shared entanglement and two classical bits. Bob's measurement counts alone cannot distinguish input states with identical computational-basis probabilities.

## Complexity Analysis

One teleportation uses three qubits including the input, one shared Bell pair, and a constant number of gates. The simulator verifies four branches and uses $O(\text{shots})$ sampling and counting work.

## Applications and Impact

Teleportation is a component of quantum networking and measurement-based quantum computation.

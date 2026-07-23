# Topological Qubits

A "learning by computing" essay on topological qubits, written for the Wolfram Quantum Framework. It answers three questions, each demonstrated by evaluable Wolfram Language code rather than asserted:

1. **What physical order can be represented with topological qubits?** Topological order — orthogonal ground states with identical local reduced density matrices, torus-dependent degeneracy, anyonic braiding statistics.
2. **What are their features?** Nonlocal encoding (Majorana pairs, loop operators), gap protection, degeneracy splitting of order $h^L$, zero modes robust to arbitrary deformations.
3. **Why should one care?** They are the blueprint for quantum error correction: the surface code and Majorana hardware both implement this physics.

## Contents

- [`topological-qubits.md`](topological-qubits.md) — the essay. The arc: fragile qubits → Kitaev chain edge modes → winding-number invariant → a *PDE route* where a zero mode is the solution of one differential equation (Jackiw–Rebbi) → Majorana parity qubit → toric code on a 2×2 torus (star and plaquette stabilizers, anyons, logical loops) → robustness under perturbation → syndrome extraction.

## Running the code

The multi-qubit sections use the Quantum Framework paclet:

```wolfram
PacletInstall["https://www.wolfr.am/DevWQCF", ForceVersionInstall -> True];
Needs["Wolfram`QuantumFramework`"]
```

Single-particle (BdG) and continuum (ODE) sections use core Wolfram Language only. Cells are meant to be evaluated top to bottom; the largest objects are 256×256 matrices, so everything runs in seconds on a laptop.

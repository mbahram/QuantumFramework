# Essay on Topological Qubits

*A learning-by-computing tour with the Wolfram Quantum Framework*

This essay answers three questions about topological qubits: what physical order can be represented with them, what their characteristic features and properties are, and why one should care about them. The rule of the house is computation-first: every claim we make is immediately demonstrated with a short, evaluable piece of Wolfram Language code, so that each result can be tested, modified, and extended. In a sense, if we cannot compute it, we cannot claim to understand it.

We start with the fragility of an ordinary qubit, meet the Kitaev chain and its unpaired Majorana edge modes, take a *PDE route* in which a topological zero mode appears as the solution of a single differential equation, and then build the toric code — star and plaquette stabilizers, anyons, and logical loop operators — on a small torus. Along the way we will see, in explicit numbers, what "topological order" means: quantum states that are macroscopically distinct yet locally indistinguishable. We close with the error-correction payoff that makes all of this the leading blueprint for fault-tolerant quantum computing.

All multi-qubit computations use the Wolfram Quantum Framework. Load it first:

```wolfram
PacletInstall["https://www.wolfr.am/DevWQCF", ForceVersionInstall -> True];
Needs["Wolfram`QuantumFramework`"]
```

The cells are meant to be evaluated in order, like a continuous experiment. Change the numbers, break the claims, and see what happens — that is the point.

## 1. A qubit is fragile

An ordinary qubit stores quantum information in a local degree of freedom, and local degrees of freedom are exactly what the environment couples to. The failure mode is worse than it first appears: a single local error can destroy a superposition *without changing any measured probability*, so the damage is invisible to populations. Let us see this concretely on a 3-qubit GHZ state, the standard cartoon of a fragile "cat" superposition.

Create the GHZ state and inspect its measurement probabilities:

```wolfram
cat = QuantumState[{"GHZ", 3}];
cat["Probabilities"]
```

The state is an equal superposition of $|000\rangle$ and $|111\rangle$, each with probability $1/2$. Now apply a single phase error on the middle qubit and look at the probabilities again:

```wolfram
flipped = QuantumOperator["Z", {2}][cat];
flipped["Probabilities"]
```

The probabilities are identical. Yet the state is not. Compute the overlap between the original and the corrupted state:

```wolfram
Chop[Conjugate[cat["StateVector"]] . flipped["StateVector"]]
```

The overlap is $0$: one local error on one qubit turned the state into an *orthogonal* one, while every population stayed untouched. Any quantum algorithm that relied on the relative phase of this superposition is now silently ruined.

One might hope to fix this by redundancy, as classical codes do. But qubits suffer two complementary error types, and naive redundancy trades one for the other. Show that an $X$ error is harmless on $|+\rangle$ but flips $|0\rangle$, while a $Z$ error does the reverse:

```wolfram
{Chop[Abs[Conjugate[#["StateVector"]] . (QuantumOperator["X"][#])["StateVector"]]] & /@
   {QuantumState["+"], QuantumState["0"]},
 Chop[Abs[Conjugate[#["StateVector"]] . (QuantumOperator["Z"][#])["StateVector"]]] & /@
   {QuantumState["+"], QuantumState["0"]}}
```

The overlaps $\{1,0\}$ and $\{0,1\}$ say it plainly: a basis that protects against bit flips exposes phases, and vice versa. Protecting against *both* requires storing the information in a way no single local operator can reach. This is the idea of a topological qubit: encode the information *nonlocally*, so that local noise cannot even see it. The rest of this essay builds such encodings and measures their properties.

## 2. Two kinds of order

Before building anything topological, let us fix what "order" usually means. In Landau's paradigm, phases of matter are distinguished by a *local order parameter*: some observable measurable in a small region whose expectation value differs between the phases, like the magnetization of a ferromagnet. Two ordered states are then locally distinguishable — a single-site measurement betrays which phase you are in.

Verify that a single-site measurement distinguishes the two "ferromagnetic" states $|000\rangle$ and $|111\rangle$:

```wolfram
QuantumMeasurementOperator[QuantumOperator["Z", {1}]][QuantumState[#]]["Mean"] & /@
  {"000", "111"}
```

The means are $+1$ and $-1$: one look at one site tells the states apart. Now pose the question that drives everything that follows. *Can two quantum states be macroscopically distinct — orthogonal, in different "sectors" — while no local measurement whatsoever can tell them apart?* If yes, information stored in the choice between them is invisible to local noise, precisely the resource Section 1 asked for. Such states exhibit **topological order**, an order with no local order parameter. Our job now is to construct them and check every part of this claim by computation.

## 3. The Kitaev chain: a topological phase in one dimension

The simplest home of a topological qubit is Kitaev's chain of spinless fermions with $p$-wave pairing,

$$H = \sum_j \left[ -\mu\, c_j^\dagger c_j - t \left( c_j^\dagger c_{j+1} + \text{h.c.} \right) + \Delta \left( c_j c_{j+1} + \text{h.c.} \right) \right],$$

with chemical potential $\mu$, hopping $t$, and pairing $\Delta$. Because the Hamiltonian is quadratic, its full physics is captured by the $2N \times 2N$ Bogoliubov–de Gennes (BdG) matrix acting on the mode space $(c_1,\dots,c_N,c_1^\dagger,\dots,c_N^\dagger)$ — a single-particle object, not a $2^N$-dimensional qubit operator, so plain matrix tools are the natural instrument here (we return to the Quantum Framework for many-body physics in Section 7).

Define the BdG matrix of an open chain:

```wolfram
ClearAll[kitaevBdG]
kitaevBdG[n_, mu_, t_, del_] := Module[{h, dm},
  h  = SparseArray[{Band[{1, 1}] -> -mu, Band[{1, 2}] -> -t, Band[{2, 1}] -> -t}, {n, n}];
  dm = SparseArray[{Band[{1, 2}] -> del, Band[{2, 1}] -> -del}, {n, n}];
  ArrayFlatten[{{h, dm}, {-dm, -h}}]/2]
```

A BdG matrix must have a symmetric spectrum: particle–hole symmetry pairs every eigenvalue $E$ with $-E$. Verify this on a random instance:

```wolfram
With[{ev = Eigenvalues[N @ kitaevBdG[24, 0.7, 1, 1]]},
 Chop[Sort[ev] + Reverse[Sort[ev]]] == ConstantArray[0, 48]]
```

The output `True` confirms the $E \leftrightarrow -E$ pairing. Now compute the spectrum of a 24-site chain as a function of $\mu$ at $t = \Delta = 1$:

```wolfram
spectra = Flatten[Table[{mu, #} & /@ Eigenvalues[N @ kitaevBdG[24, mu, 1, 1]],
    {mu, 0, 4, 0.05}], 1];
ListPlot[spectra, PlotStyle -> PointSize[Tiny],
 AxesLabel -> {"mu", "E"}, PlotLabel -> "BdG spectrum, N = 24, t = del = 1"]
```

Two regimes are visible: for $\mu < 2t$ a pair of levels sits pinned at exactly zero energy inside the gap, and for $\mu > 2t$ they are gone. The gap between the bulk bands closes at $\mu = 2t$ and reopens — the signature of a phase transition without any symmetry breaking. To see that the transition point is exactly $\mu = 2t$, compute the bulk dispersion in closed form for $\Delta = t$:

```wolfram
FullSimplify[(mu + 2 t Cos[k])^2 + 4 t^2 Sin[k]^2]
```

The result $\mu^2 + 4 t \mu \cos k + 4 t^2$ is minimized at $k = \pi$, giving a bulk gap $|\mu - 2t|/2$ — which vanishes precisely at $\mu = 2t$. Two gapped regions separated by an unavoidable gap closing: two distinct phases. The question is what distinguishes them.

## 4. Zero-energy edge modes

Let us zoom in on the phase with $\mu < 2t$ and look at those mid-gap levels. Compute the four smallest eigenvalues (in magnitude) at $\mu = 1/2$:

```wolfram
{vals, vecs} = Eigensystem[N @ kitaevBdG[24, 0.5, 1, 1]];
Sort[Abs[vals]][[;; 4]]
```

Two eigenvalues are smaller than the bulk gap $0.75$ by many orders of magnitude — zero for every practical purpose — while the next two sit at the gap edge. Now ask *where* these two zero modes live. Plot the site-resolved weight $|u_j|^2 + |v_j|^2$ of the two near-zero eigenvectors:

```wolfram
edgePair = vecs[[Ordering[Abs[vals], 2]]];
ListLinePlot[(Abs[#[[;; 24]]]^2 + Abs[#[[25 ;;]]]^2) & /@ edgePair,
 PlotRange -> All, AxesLabel -> {"site j", "weight"},
 PlotLabel -> "The two near-zero modes are edge-localized"]
```

The weight is exponentially concentrated at the two ends of the chain. Repeat the eigenvalue computation in the other phase, $\mu = 3$:

```wolfram
Sort[Abs[Eigenvalues[N @ kitaevBdG[24, 3, 1, 1]]]][[;; 4]]
```

No zero modes — the smallest excitation energy is the bulk gap $0.5$. Therefore something appears *at the boundary* exactly when the *bulk* is in the $\mu < 2t$ phase. This bulk–boundary correspondence is our first genuinely topological phenomenon, and it demands an explanation that involves only bulk quantities. That explanation is an integer.

## 5. The bulk knows: a winding number

For the translation-invariant bulk, the BdG Hamiltonian at momentum $k$ is a $2\times 2$ matrix $H(k) = z(k)\,\tau_z + y(k)\,\tau_y$ with $z(k) = -\mu - 2t\cos k$ and $y(k) = \Delta \sin k$. As $k$ runs through the Brillouin zone, the vector $(z(k), y(k))$ traces a closed curve in a plane, and the origin of that plane is where the gap would close. Visualize the curve in both phases:

```wolfram
ParametricPlot[{{-(1/2) - 2 Cos[k], Sin[k]}, {-3 - 2 Cos[k], Sin[k]}}, {k, -Pi, Pi},
 PlotLegends -> {"mu = 1/2 (encircles origin)", "mu = 3 (does not)"},
 Epilog -> {Red, PointSize[Medium], Point[{0, 0}]}, AxesLabel -> {"z", "y"}]
```

In the topological phase the curve encircles the origin; in the trivial phase it does not. The number of times the curve winds around the origin is an integer — the winding number $W$ — and an integer cannot change under any smooth deformation that keeps the gap open (the curve would have to cross the origin). Define $W$ as an integral over the Brillouin zone and evaluate it across the transition:

```wolfram
ClearAll[winding]
winding[mu_, t_, del_] := NIntegrate[
    (del Sin[k] (2 t Sin[k]) - (-mu - 2 t Cos[k]) (del Cos[k])) /
      ((-mu - 2 t Cos[k])^2 + (del Sin[k])^2),
    {k, -Pi, Pi}]/(2 Pi)
Table[Round @ winding[mu, 1., 1.], {mu, {0., 1., 1.9, 2.1, 3.}}]
```

The result $\{1, 1, 1, 0, 0\}$ jumps from $1$ to $0$ exactly at $\mu = 2t$. (The overall sign of $W$ is an orientation convention; the invariant content is $W \neq 0$ versus $W = 0$.) This is the bulk–boundary correspondence in its cleanest form: the bulk integer $W$ counts the protected zero modes per edge. Because no local perturbation can change an integer while the gap stays open, the edge modes of Section 4 are not an accident of fine tuning — they are *topologically protected*. To feel how robust that protection really is, we now take the promised PDE route.

## 6. The PDE route: a zero mode from one differential equation

Near the transition, the lattice model linearizes to a continuum BdG Hamiltonian — a Dirac-type operator

$$H = -i v\, \tau_y \, \partial_x + m(x)\, \tau_z,$$

where the mass $m$ is proportional to $2t - \mu$: positive in one phase, negative in the other. A boundary between the two phases is then a point where $m(x)$ changes sign. Model it with a smooth domain wall $m(x) = m_0 \tanh(x/\xi)$ and look for a zero-energy solution, following Jackiw and Rebbi. The operator $\tau_x$ anticommutes with $H$, so we may seek the zero mode in a $\tau_x$ eigensector; for the eigenvector $\chi_- = (1,-1)/\sqrt{2}$ the equation $H\psi = 0$ with $\psi(x) = f(x)\,\chi_-$ collapses to a first-order ODE, $v f'(x) = -m(x) f(x)$.

Solve it symbolically:

```wolfram
DSolve[v f'[x] == -m0 Tanh[x/xi] f[x], f[x], x]
```

The solution is $f(x) \propto \cosh(x/\xi)^{-m_0 \xi / v}$ — normalizable precisely when $m_0/v > 0$, i.e. when the mass really changes sign from negative to positive. Set $m_0 = v = \xi = 1$, normalize, and confirm the normalization:

```wolfram
psi0[x_] := Sech[x]/Sqrt[2];
Integrate[psi0[x]^2, {x, -Infinity, Infinity}]
```

The integral is $1$. Now verify by direct substitution that the full spinor solves $H \psi = 0$:

```wolfram
psi[x_] := Sech[x]/Sqrt[2] {1, -1}/Sqrt[2];
FullSimplify[-I PauliMatrix[2] . psi'[x] + Tanh[x] PauliMatrix[3] . psi[x]]
```

The output $\{0, 0\}$: a bound state at exactly zero energy, trapped on the domain wall. Here is the crucial point — nothing about this construction depended on the *shape* of the wall. Solve the same equation numerically for a completely different profile and overlay the two normalized bound states:

```wolfram
m2[x_] := (2/Pi) ArcTan[x];
sol2 = NDSolveValue[{f'[x] == -m2[x] f[x], f[0] == 1}, f, {x, -12, 12}];
norm2 = Sqrt[NIntegrate[sol2[x]^2, {x, -12, 12}]];
Plot[{psi0[x], sol2[x]/norm2}, {x, -8, 8},
 PlotLegends -> {"Tanh wall", "ArcTan wall"}, AxesLabel -> {"x", "f(x)"}]
```

The profiles differ in detail, but the zero-energy bound state exists in both cases — it survives *any* deformation of $m(x)$ that keeps the asymptotic signs $m(\pm\infty)$ fixed. Finally, check that the anti-wall ($m_0 \to -m_0$) supports no such state in this sector:

```wolfram
DSolve[f'[x] == Tanh[x] f[x], f[x], x]
```

The solution now *grows* like $\cosh(x)$ — not normalizable, no bound state (it reappears in the opposite chirality sector instead). This single ODE is topological protection in miniature: the existence of the zero mode is decided by boundary conditions at infinity — topology — not by any local detail of the potential. The Kitaev-chain edge modes of Section 4 are exactly these Jackiw–Rebbi states, living on the "wall" between the topological bulk and the vacuum.

Before moving on, let us summarize what we have computed so far:

- A single local $Z$ error turns a GHZ state into an orthogonal state while leaving all probabilities unchanged — local encodings are invisibly fragile.
- Landau phases are distinguished by local order parameters ($\langle Z_1 \rangle = \pm 1$ for $|000\rangle$ vs $|111\rangle$); topological order will require distinctness without any such local witness.
- The Kitaev chain has two gapped phases separated by a gap closing at $\mu = 2t$, with a pair of zero-energy, edge-localized BdG modes existing only for $|\mu| < 2t$.
- A bulk winding number $W$ jumps from $1$ to $0$ at the transition and counts the protected edge modes — the bulk–boundary correspondence.
- In the continuum, a zero mode is the normalizable solution of $v f' = -m(x) f$ on a mass domain wall; it exists for every wall profile with fixed asymptotic signs.

## 7. Two Majoranas make one nonlocal fermion

What *is* the edge zero mode, as a quantum degree of freedom? Each fermion mode $c_j$ splits into two Majorana operators $\gamma_{2j-1} = c_j + c_j^\dagger$ and $\gamma_{2j} = -i(c_j - c_j^\dagger)$ — Hermitian "half-fermions" satisfying $\gamma^2 = 1$. In the topological phase, one Majorana at each *end* of the chain is left out of the pairing, and together the two ends form a single fermion mode that is spatially split across the whole chain. This is the topological qubit in its rawest form, and it is small enough to build explicitly.

Under the Jordan–Wigner mapping, the four Majorana operators of a two-site chain become Pauli strings. Build them in the Quantum Framework and verify $\gamma^2 = 1$:

```wolfram
{g1, g2, g3, g4} = QuantumOperator /@ {"XI", "YI", "ZX", "ZY"};
AllTrue[{g1, g2, g3, g4}, # @ # == QuantumOperator["II"] &]
```

Verify that distinct Majoranas anticommute (the table is `True` off the diagonal; the diagonal is `False` because $\gamma\gamma = +1 \neq -1$):

```wolfram
Outer[#1 @ #2 == -(#2 @ #1) &, {g1, g2, g3, g4}, {g1, g2, g3, g4}, 1]
```

At the "sweet spot" $\mu = 0$, $t = \Delta$, the two-site Kitaev Hamiltonian pairs only the two *inner* Majoranas: $H = i\gamma_2\gamma_3$ (up to scale). Show that this is the two-qubit operator $-XX$:

```wolfram
h2 = I (g2 @ g3);
h2 == -QuantumOperator["XX"]
```

Now the key structural fact — the two *end* Majoranas $\gamma_1$ and $\gamma_4$ do not appear in $H$ at all. Verify that both commute with it:

```wolfram
{h2 @ g1 == g1 @ h2, h2 @ g4 == g4 @ h2}
```

Two commuting zero-energy operators mean a degenerate ground space. Construct the two ground states of $-XX$ with definite fermion parity $P = ZZ$ and check their parities:

```wolfram
gEven = (QuantumState["++"] + QuantumState["--"])["Normalized"];
gOdd  = (QuantumState["++"] - QuantumState["--"])["Normalized"];
QuantumMeasurementOperator[QuantumOperator["ZZ"]][#]["Mean"] & /@ {gEven, gOdd}
```

The parities are $+1$ and $-1$: two orthogonal ground states, distinguished by whether the nonlocal fermion mode is empty or occupied. (In the computational basis these are the entangled states $(|00\rangle + |11\rangle)/\sqrt 2$ and $(|01\rangle + |10\rangle)/\sqrt 2$.) Here is the property we asked for in Section 2 — verify that *every* single-site Pauli expectation is identical (zero) in both states:

```wolfram
Table[QuantumMeasurementOperator[QuantumOperator[p, {i}]][s]["Mean"],
 {s, {gEven, gOdd}}, {p, {"X", "Y", "Z"}}, {i, {1, 2}}]
```

All twelve expectations vanish. Push it further: compute the full reduced density matrix of a single site in both states:

```wolfram
{QuantumPartialTrace[gEven, {2}]["DensityMatrix"],
 QuantumPartialTrace[gOdd, {2}]["DensityMatrix"]}
```

Both are the maximally mixed state $I/2$ — *no* measurement on either site alone, however clever, can tell the two ground states apart. Yet one operator can: the one built from the two ends jointly. Show that $i\gamma_1\gamma_4$ is the end-to-end string $YY$ and that it cleanly reads out the stored bit:

```wolfram
endParity = I (g1 @ g4);
{endParity == QuantumOperator["YY"],
 QuantumMeasurementOperator[endParity][#]["Mean"] & /@ {gEven, gOdd}}
```

The means $\{-1, +1\}$ distinguish the states perfectly. This is a topological qubit in miniature: the information is fermion parity shared between two spatially separated Majorana modes, invisible to any local probe, readable only by an operator that touches both ends. What this two-site toy cannot yet show is *stability* — for that we need a genuinely many-body model with an energy gap protecting the degeneracy. Enter the toric code.

## 8. The toric code: stars and plaquettes

Kitaev's toric code places qubits on the *edges* of a square lattice wrapped on a torus. On the smallest nontrivial torus, $2 \times 2$, there are 8 edge qubits — 4 horizontal (labels 1–4) and 4 vertical (labels 5–8) — and the full Hilbert space has dimension $2^8 = 256$, comfortably computable. Draw the lattice with its labels (opposite sides of the square are identified):

```wolfram
edgeCoords = <|1 -> {{0, 0}, {1, 0}}, 2 -> {{1, 0}, {2, 0}}, 3 -> {{0, 1}, {1, 1}},
   4 -> {{1, 1}, {2, 1}}, 5 -> {{0, 0}, {0, 1}}, 6 -> {{1, 0}, {1, 1}},
   7 -> {{0, 1}, {0, 2}}, 8 -> {{1, 1}, {1, 2}}|>;
Graphics[{
  {LightGray, Dashed, Line[{{2, 0}, {2, 2}}], Line[{{0, 2}, {2, 2}}]},
  KeyValueMap[{Line[#2], Text[Style[#1, 14, Bold], Mean[#2], Background -> White]} &,
   edgeCoords],
  {PointSize[Large], Point[{{0, 0}, {1, 0}, {0, 1}, {1, 1}}]}}, ImageSize -> 300]
```

The model is defined by two families of commuting operators. A **star operator** $A_v$ acts with $X$ on the four edges meeting at a vertex $v$; a **plaquette operator** $B_p$ acts with $Z$ on the four edges bounding a face $p$. On our labeled lattice (with periodic wrapping) the index sets are:

```wolfram
starIdx = {{1, 2, 5, 7}, {1, 2, 6, 8}, {3, 4, 5, 7}, {3, 4, 6, 8}};
plaqIdx = {{1, 3, 5, 6}, {2, 4, 5, 6}, {1, 3, 7, 8}, {2, 4, 7, 8}};
stars = QuantumOperator["X", #] & /@ starIdx;
plaqs = QuantumOperator["Z", #] & /@ plaqIdx;
```

Everything hinges on these eight operators commuting — an $X$-string and a $Z$-string commute exactly when they overlap on an even number of edges, and each star shares 0 or 2 edges with each plaquette. Verify all 64 commutators at once:

```wolfram
ops = Join[stars, plaqs];
And @@ Flatten[Outer[#1 @ #2 == #2 @ #1 &, ops, ops, 1]]
```

`True` — the eight operators are simultaneously diagonalizable. On a torus they are not independent, though: each edge belongs to exactly two stars and two plaquettes. Verify the two global constraints $\prod_v A_v = \prod_p B_p = I$:

```wolfram
{Fold[#2[#1] &, stars] == QuantumOperator["I", Range[8]],
 Fold[#2[#1] &, plaqs] == QuantumOperator["I", Range[8]]}
```

Both `True`. So we have $8 - 2 = 6$ independent commuting constraints on 8 qubits — bookkeeping we are about to convert into a ground-state degeneracy.

## 9. The Hamiltonian and its four-fold ground space

The toric code Hamiltonian simply rewards every star and plaquette for being in its $+1$ eigenstate:

$$H = -\sum_v A_v \; - \; \sum_p B_p.$$

Quantum Framework operators add natively (identities are padded automatically), so the Hamiltonian is one line. Build it and compute its full spectrum:

```wolfram
hToric = -Total[stars] - Total[plaqs];
evals = Sort @ Eigenvalues[N @ hToric["MatrixRepresentation"]];
{evals[[1]], Count[Round[evals], -8], Round[evals[[5]] - evals[[4]]]}
```

The result $\{-8., 4, 4\}$ says: the ground energy is $-8$ (all eight stabilizers satisfied), the ground state is exactly **4-fold degenerate**, and a gap of $4$ separates the ground space from everything else. Cross-check the degeneracy without diagonalizing, by projecting onto the joint $+1$ eigenspace and taking the trace:

```wolfram
proj = Fold[#2[#1] &, (QuantumOperator["I", Range[8]] + #)/2 & /@ Join[stars, plaqs]];
Tr[proj["MatrixRepresentation"]]
```

The trace is $4$. The counting explains it: 6 independent stabilizers on 8 qubits leave $2^{8-6} = 4$ states — *two* encoded qubits. Notice what produced the degeneracy: not a symmetry, not a local field, but the two constraint relations, which exist because every edge is shared by two stars and two plaquettes *on a torus*. On a sphere there are no such relations and the ground state is unique: the degeneracy is a property of the topology of the surface the model lives on. That is topological order announcing itself in the spectrum.

## 10. Logical operators are noncontractible loops

If the ground space encodes two qubits, some operators must act within it as logical $\bar X$ and $\bar Z$. They are strings: products of $Z$ along loops of the lattice, and products of $X$ along loops of the dual lattice. Strings that bound a region are products of stabilizers and act trivially; strings that *wrap the torus* cannot be built from stabilizers, and they are the logical operators. On our lattice, the horizontal $Z$-loop and its crossing dual $X$-loop (and the vertical pair) are:

```wolfram
zbar1 = QuantumOperator["Z", {1, 2}]; xbar1 = QuantumOperator["X", {1, 3}];
zbar2 = QuantumOperator["Z", {5, 7}]; xbar2 = QuantumOperator["X", {5, 6}];
```

Logical operators must commute with the Hamiltonian (they must not create excitations). Verify this for all four:

```wolfram
AllTrue[{zbar1, xbar1, zbar2, xbar2}, # @ hToric == hToric @ # &]
```

Verify that each crossing pair anticommutes — the algebra of a qubit — while non-crossing pairs commute:

```wolfram
{xbar1 @ zbar1 == -(zbar1 @ xbar1), xbar2 @ zbar2 == -(zbar2 @ xbar2),
 xbar1 @ zbar2 == zbar2 @ xbar1, xbar2 @ zbar1 == zbar1 @ xbar2}
```

All `True`: two independent anticommuting pairs, i.e. two logical qubits, exactly matching the degeneracy count. Now construct an actual ground state by projecting the all-zeros state onto the $+1$ eigenspace of every star (it already satisfies every plaquette), and act on it with a logical:

```wolfram
g = Fold[#2[#1] &, QuantumState[{"Register", 8}],
    (QuantumOperator["I", Range[8]] + #)/2 & /@ stars]["Normalized"];
g2 = xbar1[g];
{Chop[Conjugate[g["StateVector"]] . g2["StateVector"]],
 QuantumMeasurementOperator[hToric][#]["Mean"] & /@ {g, g2}}
```

The overlap is $0$ and both energies are $-8$: the wrapping loop $\bar X_1$ maps one ground state to an *orthogonal* ground state. Local strings would have merely rearranged stabilizers; the noncontractible loop navigates between the encoded basis states. The encoded information literally lives in the global, topological data of the state — which loops of the torus carry a string and which do not.

## 11. Anyons: the excitations remember topology too

Topological order is visible not only in the ground space but in the excitations. Apply a single $Z$ error to a ground state and measure all four star operators:

```wolfram
psi = QuantumOperator["Z", {5}][g];
QuantumMeasurementOperator[#][psi]["Mean"] & /@ stars
```

The syndrome $\{-1, 1, -1, 1\}$ shows *two* stars violated — the two endpoints of the (length-one) error string. A single $Z$ always creates excitations in pairs, called $e$ anyons, at a total energy cost equal to the gap. Verify the energy:

```wolfram
QuantumMeasurementOperator[hToric][psi]["Mean"]
```

The energy is $-4 = -8 + 4$: two flipped stars. Now extend the error string with a second $Z$ and watch the excitation *move* rather than multiply:

```wolfram
psi2 = QuantumOperator["Z", {1}][psi];
QuantumMeasurementOperator[#][psi2]["Mean"] & /@ stars
```

The syndrome is now $\{1, -1, -1, 1\}$ — the excitation that sat on star 1 hopped to star 2, paying no additional energy. Anyons are the *endpoints* of strings; the string itself is invisible. Close the string around the torus and measure again:

```wolfram
psi3 = QuantumOperator["Z", {7}][psi];
QuantumMeasurementOperator[#][psi3]["Mean"] & /@ stars
```

All stars are back to $+1$: the pair has annihilated and we are back in the ground space. But we did not come back unchanged — the closed string is precisely the logical loop $\bar Z_2 = Z_5 Z_7$. Show that on the encoded superposition $(g + \bar X_2 g)/\sqrt2$ this loop acts as a logical flip to the orthogonal state $(g - \bar X_2 g)/\sqrt2$:

```wolfram
gPlus = (g + xbar2[g])["Normalized"]; gMinus = (g - xbar2[g])["Normalized"];
Chop @ Abs[Conjugate[gMinus["StateVector"]] . (zbar2[gPlus])["StateVector"]]
```

The overlap is $1$: dragging an anyon pair all the way around the torus and annihilating it *rotates the encoded qubit*. Creation, transport, annihilation — and the net effect depends only on the topology of the path.

The second family of excitations, $m$ anyons, lives on plaquettes and is created by $X$ errors. Their defining property is mutual statistics: carrying an $e$ around an $m$ yields a phase $-1$ that neither particle has by itself. The smallest closed $e$-path is the boundary of a single plaquette, i.e. the plaquette operator itself, so the braiding phase is the commutation phase between $B_p$ and the $X$ error sitting inside it:

```wolfram
xErr = QuantumOperator["X", {1}];
{plaqs[[1]] @ xErr == -(xErr @ plaqs[[1]]),
 QuantumMeasurementOperator[plaqs[[1]]][xErr[g]]["Mean"]}
```

`True`, and the plaquette expectation drops from $+1$ on `g` to $-1$ once the $m$ is present: encircling it flips the sign of the loop. Particles whose braiding — not collision, mere *encirclement* — produces observable phases are called anyons, and they exist only in two dimensions. Their statistics is the physical order parameter-that-isn't-local: it is measurable, but only along closed loops.

## 12. No local order parameter: topological order, verified

We can now answer the essay's first question precisely. The four ground states of the toric code are macroscopically distinct — orthogonal, labeled by loop quantum numbers. Topological order means *no local measurement can tell them apart*. Let us verify this the strong way, with full reduced density matrices. Define a helper that keeps a chosen set of edges and traces out the rest:

```wolfram
ClearAll[rdm]
rdm[qs_, keep_] := QuantumPartialTrace[qs, Complement[Range[8], keep]]
```

Compare the one-edge reduced states of the two orthogonal ground states `g` and `g2`:

```wolfram
{rdm[g, {1}]["DensityMatrix"],
 Chop @ Norm[rdm[g, {1}]["DensityMatrix"] - rdm[g2, {1}]["DensityMatrix"]]}
```

The reduced state is $I/2$ and the difference is $0$ — exactly as in the Majorana toy model, but now gap-protected. Try a *two*-edge region that does not support any wrapping loop:

```wolfram
Chop @ Norm[rdm[g, {1, 6}]["DensityMatrix"] - rdm[g2, {1, 6}]["DensityMatrix"]]
```

Still $0$. Now try the region $\{1, 2\}$ — which on this small torus happens to carry the entire wrapping loop $\bar Z_1$:

```wolfram
Chop @ Norm[rdm[g, {1, 2}]["DensityMatrix"] - rdm[g2, {1, 2}]["DensityMatrix"]]
```

This one is nonzero ($1/2$): the region distinguishes the states because $\langle \bar Z_1 \rangle = +1$ on `g` and $-1$ on `g2`, and $\bar Z_1$ fits inside it. The honest caveat is that our torus is tiny — here a wrapping loop is only two edges long. On an $L \times L$ torus the shortest distinguishing operator is a loop of length $L$: as the system grows, the states remain orthogonal while becoming indistinguishable to *any* observable in *any* region of bounded size. Distinctness without a local order parameter — the definition of topological order, now computed rather than asserted.

Entanglement offers a complementary diagnostic. Compute the entanglement entropy (in bits) of one-, two-, and three-edge regions of `g`, and check that `g2` gives identical values:

```wolfram
{Table[rdm[g, k]["VonNeumannEntropy", 2], {k, {{1}, {1, 6}, {1, 2}}}],
 Table[rdm[g2, k]["VonNeumannEntropy", 2], {k, {{1}, {1, 6}, {1, 2}}}]}
```

Both lists read $\{1, 2, 1\}$. Two features are worth savoring: the entropies of the two ground states are *identical* (entanglement cannot distinguish them either), and the region $\{1,2\}$ has *less* entropy than $\{1,6\}$ because it contains a full loop — the stabilizer $\bar Z_1$ it supports is a constraint that reduces its uncertainty by exactly one bit. This "loops reduce entropy by a constant" phenomenon is, on large lattices, the celebrated topological entanglement entropy of Kitaev–Preskill and Levin–Wen; our $2\times2$ torus is too small for their three-region extraction, so we point to it rather than fake it.

## 13. Robustness: perturb it and watch the degeneracy hold

A degeneracy is only as good as its stability. In a Landau ferromagnet, the two-fold ground degeneracy of $|000\rangle$/$|111\rangle$ is split *linearly* by any stray field coupling to the order parameter. The toric code's degeneracy has no local order parameter to couple to — so let us measure how it splits. Perturb with a uniform longitudinal field $h \sum_i Z_i$ and track the eight lowest levels:

```wolfram
hm = hToric["MatrixRepresentation"];
zm = Total[Table[QuantumOperator["Z", {i}], {i, 8}]]["MatrixRepresentation"];
levels = Flatten[Table[{h, #} & /@ Sort[Eigenvalues[N[hm + h zm]]][[;; 8]],
    {h, 0, 0.5, 0.025}], 1];
ListPlot[levels, AxesLabel -> {"h", "E"}, PlotLabel -> "8 lowest levels vs field"]
```

The four ground levels stay tightly grouped, well separated from the excited band, even at fields a tenth of the gap. First-order perturbation theory explains the flatness: every local $Z_i$ kicks a ground state into the two-anyon sector, so its matrix elements *within* the ground space vanish. Verify that the projected perturbation is exactly zero:

```wolfram
pm = proj["MatrixRepresentation"];
Chop @ Norm[pm . zm . pm]
```

Zero — the perturbation is invisible in the ground space at first order. Measure the actual splitting of the four ground levels as a function of $h$ on a log–log scale:

```wolfram
split = Table[{h, Max[#] - Min[#] & @ Sort[Eigenvalues[N[hm + h zm]]][[;; 4]]},
   {h, 0.05, 0.4, 0.05}];
Fit[Log @ split, {1, x}, x]
```

The slope is $\approx 2$: the splitting grows as $h^2$, because splitting the ground space requires the perturbation to build a full wrapping loop, and on our $L = 2$ torus that takes two powers of $h$. On an $L \times L$ torus it takes $L$ powers — the splitting is $O(h^L)$, *exponentially small in system size*. This is the feature that makes the phrase "topological protection" quantitative: local noise must conspire coherently across the entire system before it can touch the encoded qubit.

Let us bank the second round of results:

- Two end Majoranas form one nonlocal fermion: two parity ground states with identical local reduced density matrices ($I/2$ everywhere), distinguishable only by the end-to-end operator $i\gamma_1\gamma_4 = YY$.
- The toric code's 8 star and plaquette stabilizers on the $2\times 2$ torus all commute, obey two torus constraints, and yield a gapped, exactly 4-fold degenerate ground space: two encoded qubits from topology alone.
- Logical operators are noncontractible loops: they commute with $H$, anticommute in crossing pairs, and map ground states to orthogonal ground states.
- Anyons are string endpoints: created in pairs, moved for free along the string, annihilated around the torus enacting a logical gate; braiding $e$ around $m$ gives the $-1$ phase that defines their mutual statistics.
- Ground states are locally identical (reduced density matrices and entanglement entropies match on all non-wrapping regions); only wrapping loops — macroscopic on large lattices — distinguish them.
- A local field splits the degeneracy only at order $h^2$ here, and $O(h^L)$ in general: exponential protection, computed.

## 14. Why care: measure the errors, not the qubit

Everything above converges on one practical punchline. Because the stabilizers commute with the logical operators, one can *measure every star and plaquette without disturbing the encoded information* — and those measurements reveal errors. This is quantum error correction in its most natural habitat. Prepare an encoded superposition (an arbitrary "logical qubit state"), corrupt it, and extract the syndrome:

```wolfram
gL = (g + g2)["Normalized"];
syndrome[state_] := QuantumMeasurementOperator[#][state]["Mean"] & /@ stars
syndrome[QuantumOperator["Z", {5}][gL]]
```

The syndrome $\{-1, 1, -1, 1\}$ flags the two stars adjacent to edge 5: the measurement has *located* the error. Apply the indicated correction and verify the state is perfectly restored:

```wolfram
recovered = QuantumOperator["Z", {5}][QuantumOperator["Z", {5}][gL]];
Chop @ Abs[Conjugate[recovered["StateVector"]] . gL["StateVector"]]
```

Fidelity $1$. Now the deeper point — verify that the syndrome is *identical* no matter which encoded state was stored:

```wolfram
syndrome /@ {QuantumOperator["Z", {5}][g], QuantumOperator["Z", {5}][g2],
  QuantumOperator["Z", {5}][gL]}
```

Three identical syndromes: the measurement learned everything about the *error* and nothing about the *information*. This is the trick classical redundancy could never pull off in Section 1 — observation without disturbance, made possible because the information is stored where no stabilizer (and no environment) can see it. Finally, tabulate the syndromes of all eight possible single-edge $Z$ errors:

```wolfram
TableForm[Table[syndrome[QuantumOperator["Z", {i}][g]], {i, 8}],
 TableHeadings -> {Range[8], {"A1", "A2", "A3", "A4"}}]
```

Every error is detected, but the syndromes come in equal pairs — edges 5 and 7, for instance, are indistinguishable, and their product $Z_5 Z_7$ is precisely the logical $\bar Z_2$. Our $2\times 2$ torus is a *distance-2* code: it detects any single error but cannot always correct it unambiguously. The remedy is simply size — on an $L\times L$ torus the code distance is $L$, correction succeeds for all error clusters smaller than $L/2$, and the logical error rate falls exponentially as the lattice grows.

That scaling is why one should care. The **surface code** — this very construction on a planar patch — is the error-correcting architecture at the center of essentially every serious roadmap to fault-tolerant quantum computing (Kitaev 2003; Dennis, Kitaev, Landahl & Preskill 2002; Fowler, Mariantoni, Martinis & Cleland 2012), and below-threshold surface-code memories have now been demonstrated on real superconducting hardware. The Majorana physics of Sections 3–7 is the same idea pushed into the hardware itself: nanowire and topological-superconductor platforms aim to make each *physical* qubit a pair of spatially separated Majorana modes, protected before any code is even applied. Software topology and hardware topology are two ends of one strategy: store quantum information where local noise cannot reach it. For going further computationally, the Quantum Framework's `PauliStabilizer` machinery handles exactly the stabilizer bookkeeping we did here by brute-force linear algebra, and scales it far beyond 8 qubits.

## 15. Where This Leaves Us

We close by answering the three opening questions, each backed by something we actually computed.

**What physical order can be represented with topological qubits?** Topological order: phases whose distinct ground states are orthogonal yet locally identical. We computed reduced density matrices and entanglement entropies that agree exactly between orthogonal ground states, a ground-state degeneracy ($4$ on the torus) dictated by the surface's topology rather than any symmetry, a bulk integer invariant (winding number) enforcing protected edge modes, and anyonic excitations whose $-1$ braiding phase is the order's only — and intrinsically nonlocal — fingerprint.

**What are their features?** Nonlocal encoding (fermion parity split between two end Majoranas; loop quantum numbers on the torus), an energy gap ($4$ here) separating the code space from excitations, degeneracy splitting that vanishes at first order and scales as $O(h^L)$, zero modes that survive arbitrary deformation of the confining profile (one `DSolve` call per wall shape), and stabilizer measurements that commute with the encoded information.

**Why should one care?** Because these features are precisely the specification sheet for a quantum memory: the surface code turns them into an engineering roadmap with an error threshold, and Majorana hardware aims to build them into the device physics. Fault tolerance is not an add-on to quantum computing; on current evidence it *is* the path — and topological qubits are its language.

The toolkit we built along the way — BdG spectra (`kitaevBdG`), a winding-number integral, a Jackiw–Rebbi zero mode from `DSolve`, Majorana algebra, star/plaquette stabilizers, ground-space projectors, `QuantumPartialTrace` diagnostics, and syndrome extraction — is deliberately small and modifiable. Natural next experiments: rebuild everything on a $3\times 3$ torus with sparse matrices, open the torus into a planar surface-code patch and find its single logical qubit, or replace our brute-force stabilizer algebra with the framework's `PauliStabilizer` and push to dozens of qubits. Every one of those is a weekend of computing away — which is exactly how understanding is supposed to feel.

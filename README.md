# Sharp Complexity Thresholds for Non-Overlapping Uni-Domination

This repository contains complete analytical proofs resolving the open complexity threshold gap for **Non-Overlapping Uni-Domination** posed by Florent Foucaud, Yan Gerard, Christian Laforest, and Le Vu Pham in *Full-Cover and Non-Overlapping Uni-domination in Graphs: Bounds and Complexity* ([arXiv:2611.21210](https://arxiv.org/abs/2611.21210), November 2026, Section 6).

## Problem Statement

Let $`G = (V, E)`$ be a finite, simple, undirected graph of order $`n = |V|`$. A vertex $`v \in V`$ is *uni-dominated* by a subset $`S \subseteq V`$ if $`|N[v] \cap S| = 1`$, where $`N[v] = N(v) \cup \{v\}`$ is the closed neighborhood of $`v`$. A subset $`S \subseteq V`$ is *non-overlapping* (a $`2`$-packing) if $`|N[v] \cap S| \le 1`$ for every $`v \in V`$, equivalently, if the closed neighborhoods $`\{N[u] : u \in S\}`$ are pairwise disjoint. The **non-overlapping uni-domination number** is

```math
\mathrm{ud}_+^*(G) = \max\left\lbrace \sum_{u \in S} |N[u]| : S \subseteq V \text{ is a } 2\text{-packing}\right\rbrace.
```

Every graph of order $`n \ge 1`$ satisfies $`\mathrm{ud}_+^*(G) \ge 1 + \sqrt{n - 1}`$ (Goddard and Henning, 2000), and this bound is sharp. Foucaud, Gerard, Laforest, and Pham proved that deciding $`\mathrm{ud}_+^*(G) \ge 4\sqrt{n}`$ is NP-complete (even on split graphs), leaving open the complexity of all intermediate thresholds $`c\sqrt{n}`$ with $`1 < c < 4`$.

## Main Results

All results below are proved purely analytically in [`proof.tex`](proof.tex).

| Graph class | Threshold regime | Complexity / Bound | Reference |
| :--- | :--- | :--- | :--- |
| All graphs (connected or not) | $`c \le 1`$ | $`\mathsf{P}`$ (always YES for $`n \ge 1`$) | Goddard–Henning (2000) |
| **Connected graphs** | **Every fixed rational $`c > 1`$** | **$`\mathsf{NP}`$-complete** | **Theorem 1** |
| **Connected graphs** | **$`\sqrt{n} + a n^{\delta}`$ ($`a > 0, \delta \in (0, 1/2)`$)** | **$`\mathsf{NP}`$-complete** | **Theorem 1 (Sub-multiplicative)** |
| **All split graphs** | **Lower bound** | **$`\mathrm{ud}_+^*(G) \ge \lceil 2\sqrt{n} - 1 \rceil`$ (sharp)** | **Theorem 2** |
| **Split graphs** | **Every fixed $`c < 2`$** | **$`\mathsf{P}`$ ($`O(1)`$ time)** | **Corollary 1** |
| **Connected split graphs** | **Every fixed rational $`c > 2`$** | **$`\mathsf{NP}`$-complete** | **Theorem 3** |

### Overview of Proofs

1. **Theorem 1 (Complete Threshold Dichotomy for Connected Graphs):**
   Given an instance $`I = (X, \mathcal{C})`$ of Restricted Exact Cover by 3-Sets (RX3C) with $`|X| = |\mathcal{C}| = 3p`$, we construct a connected graph $`H`$ by joining a $`6p`$-vertex RX3C split gadget $`G_0`$ (with $`\mathrm{ud}_+^*(G_0) = 4p`$ for YES instances and $`\mathrm{ud}_+^*(G_0) \le 4p - 4`$ for NO instances) to the Erdős–Rényi polarity graph $`ER_q`$ over $`\mathbb{F}_q`$ (prime $`q`$, order $`q^2 + q + 1`$, diameter $`2`$, maximum degree $`q + 1`$, hence $`\mathrm{ud}_+^*(ER_q) = q + 2`$) via a $`5`$-edge bridge attached at an isotropic vertex $`y_0 \in V(ER_q)`$ (of degree $`q`$), with $`t`$ pendant leaves attached to the central bridge vertex $`b`$. We prove that for $`p \ge 7`$ and $`t \ge 5`$,
   $$\mathrm{ud}_+^*(H) = \mathrm{ud}_+^*(G_0) + q + t + 5.$$
   Choosing a prime $`q = \Theta_c(p)`$ (via Bertrand's postulate) and the smallest integer $`t^* > 10`$ satisfying $`4p + q + t^* + 5 \ge c\sqrt{n}`$ places the threshold $`c\sqrt{n}`$ strictly between the NO upper bound $`4p + q + t^* + 1`$ and the YES value $`4p + q + t^* + 5`$. The same construction with $`q = \Theta(p^{1/(2\delta)})`$ establishes NP-completeness for $`\sqrt{n} + a n^{\delta}`$ for every fixed rational $`a > 0`$ and $`\delta \in (0, 1/2)`$.

2. **Theorem 2 (Sharp Lower Bound on Split Graphs):**
   Every split graph $`G = (K \sqcup I, E)`$ of order $`n \ge 1`$ satisfies $`\mathrm{ud}_+^*(G) \ge \lceil 2\sqrt{n} - 1 \rceil`$ (by averaging $`\deg_I(u)`$ over $`u \in K`$ and AM–GM). The bound is attained exactly by the infinite family $`F_k`$ ($`k \ge 1`$) consisting of a clique $`K_k`$ with $`k - 1`$ pendant leaves on each of $`k - 1`$ clique vertices and $`0`$ leaves on the remaining clique vertex: $`|V(F_k)| = k^2 - k + 1`$ and $`\mathrm{ud}_+^*(F_k) = 2k - 1 = \lceil 2\sqrt{n} - 1 \rceil < 2\sqrt{n}`$ (for $`k \ge 2`$).

3. **Theorem 3 (Complete Threshold Dichotomy on Connected Split Graphs):**
   For any fixed rational $`c > 2`$, pick an integer $`A \ge 0`$ with $`(2A + 4)/(A + 1) < c`$, extend the RX3C clique $`X`$ by $`M = Ap`$ auxiliary clique vertices $`Y`$ with pendant leaves $`r_j \in [1, M + p - 2]`$, and give each $`C_i \in \mathcal{C}`$ a gadget of $`s_i \in [1, \lfloor (M + p - 2)/3 \rfloor]`$ independent vertices. Adjusting $`s_i, r_j`$ hits the exact order $`n^* = \lfloor T^2 / c^2 \rfloor`$ where $`T = (2A + 4)p`$, giving a connected split graph with $`\mathrm{ud}_+^*(G) = T \ge c\sqrt{n^*}`$ on YES instances and $`\mathrm{ud}_+^*(G) \le T - 2 < c\sqrt{n^*}`$ on NO instances.

## What Remains Open

- **Boundary case $`c = 2`$ on split graphs:** Because $`\mathrm{ud}_+^*(F_k) = 2k - 1 < 2\sqrt{n}`$, deciding whether $`\mathrm{ud}_+^*(G) \ge 2\sqrt{n}`$ on split graphs is nontrivial and remains open.
- **Additive constant thresholds above $`1 + \sqrt{n - 1}`$ on general graphs:** Deciding whether $`\mathrm{ud}_+^*(G) \ge 1 + \sqrt{n - 1} + k`$ for a fixed constant $`k \ge 1`$ (as opposed to $`a n^{\delta}`$) remains open.
- **Planar and chordal graphs:** Complexity and threshold behavior on planar graphs and general chordal graphs remain open, as noted in [arXiv:2611.21210](https://arxiv.org/abs/2611.21210).

## Computational Cross-Checks

The proofs in [`proof.tex`](proof.tex) are purely analytical and do not rely on computation. As an independent sanity check, [`verify.py`](verify.py) implements both a zero-dependency exact brute-force $`2`$-packing solver (for small graphs) and an optional SciPy HiGHS MILP solver (for larger reduction instances), verifying:

- Exact properties of $`ER_q`$ (order, isotropic/non-isotropic degrees, diameter $`2`$, and $`\mathrm{ud}_+^*(ER_q) = q + 2`$) for primes $`q \in \{2, 3, 5, 7, 11\}`$;
- Exact $`\mathrm{ud}_+^*(H)`$ on YES and NO RX3C reductions for Theorem 1 (connected graphs, $`c \in \{3, 2\}`$);
- Theorem 2 lower bound on $`200`$ random split graphs (brute-force exact) and exact sharpness of $`F_k`$ for $`k = 1, \dots, 9`$;
- Exact $`\mathrm{ud}_+^*(G)`$ on YES and NO RX3C reductions for Theorem 3 (connected split graphs, $`c \in \{5/2, 3, 5\}`$).

### Running Verification

```bash
python3 -W error verify.py
python3 -W error -m unittest test_verify.py
```

## Files

- `proof.tex`: Complete LaTeX paper containing formal definitions and full analytical proofs of Theorems 1–3 and Corollary 1.
- `verify.py`: Independent exact brute-force and optional MILP computational cross-checks.
- `test_verify.py`: Unit test suite covering the exact solvers and all reduction sanity checks.

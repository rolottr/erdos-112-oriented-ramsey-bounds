# Erdős Problem #112 — New Explicit Lower Bounds for Oriented Ramsey Numbers $k(10,3)$, $k(7,4)$, $k(5,5)$, and $k(4,6)$

For integers $n, m \ge 1$, the oriented Ramsey number (Erdős–Rado number) $k(n, m)$ — also written $r(I_n, L_m)$ — is the least integer $k$ such that every oriented graph (directed graph with no loops and no 2-cycles) on $k$ vertices contains either an independent set of size $n$ (no arc in either direction between any two of the $n$ vertices) or a transitive tournament $TT_m$ on $m$ vertices.

[Erdős Problem #112](https://www.erdosproblems.com/112) asks to determine $k(n, m)$. The general problem remains **open**; this repository contributes **four new explicit partial lower bounds** via verified circulant oriented graphs, all reproducible from scratch in under one second using only the Python standard library.

## Headline Results

Each bound $k(n, m) \ge N + 1$ is witnessed by a circulant oriented graph $\operatorname{Cay}(\mathbb{Z}_N, S)$ on vertex set $\{0, 1, \dots, N-1\}$ with directed arc $u \to v$ iff $(v - u) \bmod N \in S$, where $S \subseteq \{1, \dots, N-1\}$ satisfies $S \cap (-S \bmod N) = \emptyset$.

| $(n, m)$ | New lower bound | Witness order $N$ | Out-degree $|S|$ | Arcs | Exact $\alpha(G)$ | Exact $\mathrm{tt}(G)$ | Total $TT_{m-1}$ | Prior best available lower bound |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| $(10, 3)$ | **$k(10, 3) \ge$ <!-- const:k10_3_bound -->68<!-- /const -->** | <!-- const:k10_3_order -->67<!-- /const --> | <!-- const:k10_3_outdeg -->9<!-- /const --> | <!-- const:k10_3_arcs -->603<!-- /const --> | 9 | 2 | <!-- const:k10_3_tt_prev_total -->603<!-- /const --> | $61$ (monotonicity from $k(9,3) \ge 61$; $R(3,10) \ge 40$; blowup $28$) |
| $(7, 4)$ | **$k(7, 4) \ge$ <!-- const:k7_4_bound -->100<!-- /const -->** | <!-- const:k7_4_order -->99<!-- /const --> | <!-- const:k7_4_outdeg -->20<!-- /const --> | <!-- const:k7_4_arcs -->1980<!-- /const --> | 6 | 3 | <!-- const:k7_4_tt_prev_total -->6930<!-- /const --> | $84$ (disjoint-union baseline $k(7,4) \ge 84$, gain $+16$; note $k(6,4) \ge 78$ with $k(2,4)=8$ gives $85$, gain $+15$) |
| $(5, 5)$ | **$k(5, 5) \ge$ <!-- const:k5_5_bound -->111<!-- /const -->** | <!-- const:k5_5_order -->110<!-- /const --> | <!-- const:k5_5_outdeg -->28<!-- /const --> | <!-- const:k5_5_arcs -->3080<!-- /const --> | 4 | 4 | <!-- const:k5_5_tt_prev_total -->32120<!-- /const --> | $91$ (disjoint-union baseline $k(5,5) \ge 91$ via $k(4,5) \ge 78$ and $k(2,5) = 14$, gain $+20$) |
| $(4, 6)$ | **$k(4, 6) \ge$ <!-- const:k4_6_bound -->112<!-- /const -->** | <!-- const:k4_6_order -->111<!-- /const --> | <!-- const:k4_6_outdeg -->35<!-- /const --> | <!-- const:k4_6_arcs -->3885<!-- /const --> | 3 | 5 | <!-- const:k4_6_tt_prev_total -->168054<!-- /const --> | $82$ (blowup $3 \cdot 27 + 1 = 82$; monotonicity $k(4,5) \ge 78, k(3,6) \ge 73$) |

Baseline reproduction included in `witnesses.json`: $k(3, 4) \ge$ <!-- const:baseline_k34_bound -->21<!-- /const --> via a <!-- const:baseline_k34_order -->20<!-- /const -->-vertex circulant matching the exact value $k(3, 4) = 21$.

Canonical witness file digest (`witnesses.json`): `<!-- const:witnesses_sha256 -->449363812d84922ee74d790ec18ee34d74da91ea3c5e1b1be2d52527abde74d9<!-- /const -->` (<!-- const:witness_count -->4<!-- /const --> new records).

## Explicit Circulant Generator Sets $S$

- **$k(10, 3) \ge$ <!-- const:k10_3_bound -->68<!-- /const -->** ($N =$ <!-- const:k10_3_order -->67<!-- /const -->, $|S| =$ <!-- const:k10_3_outdeg -->9<!-- /const -->):
  `S = [6, 9, 22, 23, 36, 39, 49, 56, 63]`
- **$k(7, 4) \ge$ <!-- const:k7_4_bound -->100<!-- /const -->** ($N =$ <!-- const:k7_4_order -->99<!-- /const -->, $|S| =$ <!-- const:k7_4_outdeg -->20<!-- /const -->):
  `S = [3, 6, 10, 11, 13, 22, 25, 29, 32, 38, 39, 45, 56, 57, 59, 64, 75, 78, 91, 95]`
- **$k(5, 5) \ge$ <!-- const:k5_5_bound -->111<!-- /const -->** ($N =$ <!-- const:k5_5_order -->110<!-- /const -->, $|S| =$ <!-- const:k5_5_outdeg -->28<!-- /const -->):
  `S = [1, 4, 16, 20, 22, 28, 29, 38, 41, 46, 48, 49, 52, 60, 65, 66, 68, 70, 74, 84, 85, 86, 89, 93, 95, 103, 105, 107]`
- **$k(4, 6) \ge$ <!-- const:k4_6_bound -->112<!-- /const -->** ($N =$ <!-- const:k4_6_order -->111<!-- /const -->, $|S| =$ <!-- const:k4_6_outdeg -->35<!-- /const -->):
  `S = [9, 11, 14, 15, 18, 19, 20, 22, 28, 40, 42, 43, 49, 53, 54, 56, 59, 60, 63, 65, 74, 77, 78, 80, 82, 85, 86, 87, 88, 94, 99, 103, 105, 106, 108]`

## Dual Independent Verification (< 1 second, stdlib-only)

Two completely independent pure-Python (standard library only, Python 3.9+) verifiers agree identically on every baseline and every new witness:

1. **Primary verifier (`verify.py`)** (~0.08 s): validates domain/anti-symmetry/loop-freeness on every vertex pair, runs exact bitmask backtracking (full unreduced check on the $N = 20$ baseline, vertex-transitivity reduction anchored at vertex $0$ on all four new records), checks tightness ($\alpha(G) = n - 1$ and $\mathrm{tt}(G) = m - 1$), and includes a direction-aware planted-fault negative-control suite (`--self-test` and `--self-test-violation`).
2. **Independent zero-shared-code verifier (`independent/crosscheck.py`)** (~0.47 s): constructs the explicit $N \times N$ boolean adjacency matrix from scratch, checks every pair for anti-symmetry and translation invariance, computes the **full unreduced** independence number $\alpha(G)$ across all $N$ vertices via Bron–Kerbosch with Tomita pivoting on the complement graph (no symmetry reduction assumed), and computes the **full unreduced** count of transitive $m$-tournaments and $(m-1)$-tournaments across all $N$ vertices via set-intersection DFS (no symmetry reduction assumed).

```sh
python3 verify.py
python3 verify.py --self-test
python3 independent/crosscheck.py
```

## Context & Credits

Prior work and public records checked on 25 December 2026:
- Erdős Problem #112 statement & tracker: [erdosproblems.com/112](https://www.erdosproblems.com/112), [erdosproblemaday.com/problem/112](https://erdosproblemaday.com/problem/112), OEIS [A403296](https://oeis.org/A403296) ($k(n,3)$) and [A122026](https://oeis.org/A122026) ($r(I_2, L_m)$).
- Ihringer, Rajendraprasad, and Weinert, *New bounds on the Ramsey number $r(I_m, L_n)$*, Discrete Math. 344 (2021) 112268 ($k(4,3) = 15$, $k(5,3) = 23$, $k(n,3) \le n^2 - n + 3$).
- Daniel Kirtchakov (exact $k(3,4) = 21$, $k(3,6) \ge 73$ via $\mathbb{Z}_{24}\times\mathbb{Z}_3$), Tyler Satchel Orden ($30 \le k(6,3) \le 32$, $k(7,3) \ge 39$, $k(8,3) \ge 47$, $k(6,4) \ge 78$), Nickanbe ($k(6,3) \le 31$), Jesús Sánchez Santamaría (circulant/bicirculant maxima for $k(7,3), k(8,3), k(9,3)$), `rsvaultpudgy-create` ($k(4,4) \ge 40$, $k(3,5) \ge 43$, $k(5,4) \ge 61$, $k(9,3) \ge 61$), and Zenodo record 25430871 ($k(4,5) \ge 78$).

## Provenance & Scope

- **Scope:** Partial computational lower bounds only; Erdős Problem #112 remains open.
- **Tooling:** Witnesses discovered via simulated annealing over circulant oriented graphs; verified deterministically by two independent stdlib-only Python verifiers.
- **License:** MIT / CC0-compatible public research artifact.

#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Erdős Problem #112 witnesses.

Uses an explicit adjacency matrix, Bron-Kerbosch with Tomita pivoting on the
complement graph for exact independence number alpha(G), and full unreduced
all-vertex transitive-tournament DFS (no symmetry reduction for TT_m).
"""

from __future__ import annotations

import json
import pathlib
import sys
from typing import List, Set, Tuple


def build_adj_matrix(N: int, S: List[int]) -> Tuple[List[List[bool]], List[Set[int]], List[Set[int]]]:
    if len(S) != len(set(S)):
        raise ValueError("Duplicate generator in S")
    adj = [[False] * N for _ in range(N)]
    out_sets: List[Set[int]] = [set() for _ in range(N)]
    for u in range(N):
        for s in S:
            if not (1 <= s < N):
                raise ValueError(f"Invalid generator {s}")
            v = (u + s) % N
            adj[u][v] = True
            out_sets[u].add(v)
    for u in range(N):
        if adj[u][u]:
            raise ValueError(f"Self-loop at {u}")
        for v in range(u + 1, N):
            if adj[u][v] and adj[v][u]:
                raise ValueError(f"2-cycle on ({u}, {v})")
    comp_adj: List[Set[int]] = [set() for _ in range(N)]
    for u in range(N):
        for v in range(N):
            if u != v and not adj[u][v] and not adj[v][u]:
                comp_adj[u].add(v)
    return adj, out_sets, comp_adj


def bron_kerbosch_max_clique(adj: List[Set[int]], candidates: Set[int]) -> int:
    """Exact maximum clique size inside candidates via Bron-Kerbosch with pivoting."""
    best = 0

    def bk(R_size: int, P: Set[int], X: Set[int]) -> None:
        nonlocal best
        if not P and not X:
            if R_size > best:
                best = R_size
            return
        if R_size + len(P) <= best:
            return
        # Tomita pivot maximizing |P & N(u)|
        pivot = max(P | X, key=lambda u: len(P & adj[u]))
        for v in list(P - adj[pivot]):
            nv = adj[v]
            bk(R_size + 1, P & nv, X & nv)
            P.remove(v)
            X.add(v)

    bk(0, set(candidates), set())
    return best


def count_tt_all_vertices(N: int, out_sets: List[Set[int]], k: int) -> int:
    """Full unreduced count of transitive k-tournaments across ALL N vertices."""
    total = 0

    def dfs(cand: Set[int], rem: int) -> None:
        nonlocal total
        if rem == 0:
            total += 1
            return
        if rem == 1:
            total += len(cand)
            return
        if len(cand) < rem:
            return
        for v in cand:
            nxt = cand & out_sets[v]
            if len(nxt) >= rem - 1:
                dfs(nxt, rem - 1)

    for src in range(N):
        dfs(out_sets[src], k - 1)
    return total


def check_entry(name: str, N: int, S: List[int], n: int, m: int, unreduced_alpha: bool) -> None:
    adj, out_sets, comp_adj = build_adj_matrix(N, S)

    # Verify translation invariance of complement graph before using vertex 0 anchor
    for u in range(N):
        shifted = {(v + 1) % N for v in comp_adj[u]}
        if shifted != comp_adj[(u + 1) % N]:
            raise ValueError("Graph is not translation invariant")

    if unreduced_alpha:
        alpha = bron_kerbosch_max_clique(comp_adj, set(range(N)))
    else:
        # Vertex-transitive: max independent set equals 1 + max clique in N_comp(0)
        alpha = 1 + bron_kerbosch_max_clique(comp_adj, comp_adj[0])

    if alpha >= n:
        raise ValueError(f"{name}: alpha={alpha} >= {n}")

    # FULL unreduced TT_m and TT_{m-1} count over ALL N vertices (no symmetry reduction!)
    tt_m_all = count_tt_all_vertices(N, out_sets, m)
    if tt_m_all != 0:
        raise ValueError(f"{name}: found {tt_m_all} transitive {m}-tournaments")
    tt_prev_all = count_tt_all_vertices(N, out_sets, m - 1)
    if tt_prev_all == 0:
        raise ValueError(f"{name}: expected at least one TT_{m-1}")
    if tt_prev_all % N != 0:
        raise ValueError(f"{name}: TT_{m-1} count {tt_prev_all} not divisible by N={N}")

    print(
        f"CROSSCHECK PASS: {name} | N={N} | alpha={alpha} (<{n}) | "
        f"TT_{m}_all={tt_m_all} | TT_{m-1}_all={tt_prev_all} (per_vertex={tt_prev_all // N})"
    )


def main() -> int:
    wpath = pathlib.Path(__file__).resolve().parent.parent / "witnesses.json"
    data = json.loads(wpath.read_text(encoding="utf-8"))
    for e in data["baselines"]:
        check_entry(e["name"], e["N"], e["S"], e["n"], e["m"], unreduced_alpha=True)
    for e in data["records"]:
        check_entry(e["name"], e["N"], e["S"], e["n"], e["m"], unreduced_alpha=True)
    print("INDEPENDENT CROSSCHECK ALL PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Deterministic stdlib-only verifier for Erdős Problem #112 oriented Ramsey bounds.

Verifies explicit circulant oriented graphs on Z_N avoiding both an independent
n-set (I_n) and a transitive m-tournament (TT_m), establishing k(n, m) >= N + 1.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import sys
from typing import Dict, List, Optional, Tuple


class VerificationViolation(Exception):
    """Raised when an oriented-graph witness violates any defining condition."""


def popcount(x: int) -> int:
    """Python 3.9+ compatible exact popcount."""
    return bin(x).count("1")


def build_circulant_masks(N: int, S: List[int]) -> Tuple[List[int], List[int]]:
    """Validate generator set S and return (out_mask, nonadj_mask) bitsets."""
    if N < 1:
        raise VerificationViolation(f"Invalid order N={N}")
    seen = set()
    for s in S:
        if not isinstance(s, int) or s <= 0 or s >= N:
            raise VerificationViolation(f"Generator {s} out of valid range 1..{N - 1}")
        if s in seen:
            raise VerificationViolation(f"Duplicate generator {s} in S")
        seen.add(s)
    for s in seen:
        inv = (N - s) % N
        if inv in seen:
            raise VerificationViolation(f"2-cycle detected: both {s} and {inv} in S (mod {N})")

    all_mask = (1 << N) - 1
    out_mask = [0] * N
    nonadj_mask = [all_mask ^ (1 << u) for u in range(N)]
    for u in range(N):
        om = 0
        nm = all_mask ^ (1 << u)
        for s in S:
            v = (u + s) % N
            om |= 1 << v
            nm &= ~(1 << v)
            w = (u - s) % N
            nm &= ~(1 << w)
        out_mask[u] = om
        nonadj_mask[u] = nm

    # Explicit translation-invariance and orientation sanity check
    for u in range(N):
        if (out_mask[u] >> u) & 1:
            raise VerificationViolation(f"Loop detected at vertex {u}")
        for v in range(u + 1, N):
            uv = (out_mask[u] >> v) & 1
            vu = (out_mask[v] >> u) & 1
            if uv and vu:
                raise VerificationViolation(f"Bidirectional arc between {u} and {v}")
            expected_nonadj = 0 if (uv or vu) else 1
            if ((nonadj_mask[u] >> v) & 1) != expected_nonadj:
                raise VerificationViolation(f"Adjacency mismatch on pair ({u}, {v})")
    return out_mask, nonadj_mask


def find_ind_set_rec(cand: int, rem: int, nonadj: List[int], prefix: List[int]) -> Optional[List[int]]:
    """Return an independent set extending prefix by rem vertices from cand, or None."""
    if rem == 0:
        return list(prefix)
    if popcount(cand) < rem:
        return None
    if rem == 1:
        lsb = cand & -cand
        v = lsb.bit_length() - 1
        return prefix + [v]
    c = cand
    while c:
        lsb = c & -c
        v = lsb.bit_length() - 1
        c ^= lsb
        nxt = c & nonadj[v]
        if popcount(nxt) >= rem - 1:
            res = find_ind_set_rec(nxt, rem - 1, nonadj, prefix + [v])
            if res is not None:
                return res
    return None


def find_tt_rec(cand: int, rem: int, out_mask: List[int], prefix: List[int]) -> Optional[List[int]]:
    """Return a transitive tournament extending prefix by rem vertices from cand, or None."""
    if rem == 0:
        return list(prefix)
    if popcount(cand) < rem:
        return None
    if rem == 1:
        lsb = cand & -cand
        v = lsb.bit_length() - 1
        return prefix + [v]
    it = cand
    while it:
        lsb = it & -it
        v = lsb.bit_length() - 1
        it ^= lsb
        nxt = cand & out_mask[v]
        if popcount(nxt) >= rem - 1:
            res = find_tt_rec(nxt, rem - 1, out_mask, prefix + [v])
            if res is not None:
                return res
    return None


def count_tt_rec(cand: int, rem: int, out_mask: List[int]) -> int:
    """Exact count of transitive rem-tournaments inside cand."""
    if rem == 0:
        return 1
    if rem == 1:
        return popcount(cand)
    total = 0
    it = cand
    while it:
        lsb = it & -it
        v = lsb.bit_length() - 1
        it ^= lsb
        nxt = cand & out_mask[v]
        if rem - 1 == 1:
            total += popcount(nxt)
        elif popcount(nxt) >= rem - 1:
            total += count_tt_rec(nxt, rem - 1, out_mask)
    return total


def verify_circulant(
    N: int, S: List[int], n: int, m: int, *, full_unreduced: bool = False
) -> Dict[str, object]:
    """Verify Cay(Z_N, S) is (I_n, TT_m)-free and compute tight tightness diagnostics."""
    out_mask, nonadj_mask = build_circulant_masks(N, S)
    all_mask = (1 << N) - 1

    if full_unreduced:
        # Exhaustive unreduced check over every vertex as anchor (no symmetry assumed)
        for u in range(N):
            gt = all_mask & ~((1 << (u + 1)) - 1)
            bad_ind = find_ind_set_rec(nonadj_mask[u] & gt, n - 1, nonadj_mask, [u])
            if bad_ind is not None:
                raise VerificationViolation(
                    f"Independent {n}-set found at N={N}: {bad_ind}"
                )
            bad_tt = find_tt_rec(out_mask[u], m - 1, out_mask, [u])
            if bad_tt is not None:
                raise VerificationViolation(
                    f"Transitive {m}-tournament found at N={N}: {bad_tt}"
                )
    else:
        # Vertex-transitivity reduction: any I_n can be shifted to contain 0 (with others > 0),
        # and any TT_m can be shifted so its unique source is vertex 0.
        bad_ind = find_ind_set_rec(nonadj_mask[0], n - 1, nonadj_mask, [0])
        if bad_ind is not None:
            raise VerificationViolation(
                f"Independent {n}-set found at N={N}: {bad_ind}"
            )
        bad_tt = find_tt_rec(out_mask[0], m - 1, out_mask, [0])
        if bad_tt is not None:
            raise VerificationViolation(
                f"Transitive {m}-tournament found at N={N}: {bad_tt}"
            )

    # Tightness checks: verify an I_{n-1} and a TT_{m-1} actually exist
    tight_ind = find_ind_set_rec(nonadj_mask[0], n - 2, nonadj_mask, [0])
    tight_tt = find_tt_rec(out_mask[0], m - 2, out_mask, [0])
    if tight_ind is None:
        raise VerificationViolation(f"Unexpected: alpha < {n - 1} at N={N}")
    if tight_tt is None:
        raise VerificationViolation(f"Unexpected: max TT < {m - 1} at N={N}")
    tt_prev_rooted = count_tt_rec(out_mask[0], m - 2, out_mask)

    return {
        "N": N,
        "n": n,
        "m": m,
        "bound": N + 1,
        "out_degree": len(S),
        "arcs": N * len(S),
        "alpha": n - 1,
        "max_tt": m - 1,
        "tt_prev_rooted_at_0": tt_prev_rooted,
        "tt_prev_total": N * tt_prev_rooted,
        "sample_ind_prev": tight_ind,
        "sample_tt_prev": tight_tt,
    }


def run_all(data: Dict[str, object]) -> Dict[str, object]:
    results_base = []
    for entry in data["baselines"]:
        res = verify_circulant(
            entry["N"], entry["S"], entry["n"], entry["m"], full_unreduced=True
        )
        results_base.append({"name": entry["name"], **res})

    results_rec = []
    for entry in data["records"]:
        res = verify_circulant(
            entry["N"], entry["S"], entry["n"], entry["m"], full_unreduced=False
        )
        results_rec.append({"name": entry["name"], **res})

    return {"baselines": results_base, "records": results_rec}


def run_self_test(data: Dict[str, object], violation_only: bool = False) -> int:
    """Plant direction-aware failures against real verification functions + positive control."""
    rec0 = data["records"][0]  # k(10,3) >= 68, N=67
    rec1 = data["records"][1]  # k(7,4) >= 100, N=99
    rec2 = data["records"][2]  # k(5,5) >= 111, N=110
    rec3 = data["records"][3]  # k(4,6) >= 112, N=111

    planted_cases = [
        ("2_cycle_injection", rec0["N"], rec0["S"] + [rec0["N"] - rec0["S"][0]], rec0["n"], rec0["m"]),
        ("tighten_ind_k10_3", rec0["N"], rec0["S"], rec0["n"] - 1, rec0["m"]),
        ("tighten_tt_k7_4", rec1["N"], rec1["S"], rec1["n"], rec1["m"] - 1),
        ("tighten_ind_k5_5", rec2["N"], rec2["S"], rec2["n"] - 1, rec2["m"]),
        ("tighten_tt_k4_6", rec3["N"], rec3["S"], rec3["n"], rec3["m"] - 1),
    ]

    if violation_only:
        label, N, S, n, m = planted_cases[1]
        try:
            verify_circulant(N, S, n, m)
        except VerificationViolation as exc:
            print(f"VIOLATION: planted={label} detail={exc}")
            return 10
        print(f"SELF_TEST_ERROR: planted violation {label} unexpectedly passed")
        return 1

    for label, N, S, n, m in planted_cases:
        failed_as_expected = False
        try:
            verify_circulant(N, S, n, m)
        except VerificationViolation as exc:
            print(f"VIOLATION: planted={label} detail={exc}")
            failed_as_expected = True
        if not failed_as_expected:
            print(f"SELF_TEST_ERROR: planted violation {label} unexpectedly passed")
            return 1

    # Positive control: restore valid witness
    verify_circulant(rec0["N"], rec0["S"], rec0["n"], rec0["m"])
    verify_circulant(rec1["N"], rec1["S"], rec1["n"], rec1["m"])
    print("CONTROL_OK: all 5 planted faults rejected and positive controls accepted")
    return 0


def build_constants(data: Dict[str, object], report: Dict[str, object]) -> Dict[str, object]:
    canonical = json.dumps(data, sort_keys=True, separators=(",", ":")).encode("utf-8")
    digest = hashlib.sha256(canonical).hexdigest()
    script_sha = hashlib.sha256(pathlib.Path(__file__).resolve().read_bytes()).hexdigest()
    consts: Dict[str, object] = {
        "script_sha256": script_sha,
        "baseline_k34_bound": report["baselines"][0]["bound"],
        "baseline_k34_order": report["baselines"][0]["N"],
        "witness_count": len(report["records"]),
        "witnesses_sha256": digest,
    }
    key_map = {
        (10, 3): "k10_3",
        (7, 4): "k7_4",
        (5, 5): "k5_5",
        (4, 6): "k4_6",
    }
    for row in report["records"]:
        tag = key_map[(row["n"], row["m"])]
        consts[f"{tag}_bound"] = row["bound"]
        consts[f"{tag}_order"] = row["N"]
        consts[f"{tag}_outdeg"] = row["out_degree"]
        consts[f"{tag}_arcs"] = row["arcs"]
        consts[f"{tag}_tt_prev_total"] = row["tt_prev_total"]
    return consts


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify Erdős #112 oriented Ramsey circulant bounds.")
    parser.add_argument(
        "--witnesses",
        type=pathlib.Path,
        default=pathlib.Path(__file__).resolve().parent / "witnesses.json",
        help="Path to witnesses.json",
    )
    parser.add_argument("--self-test", action="store_true", help="Run planted-fault and control self-test")
    parser.add_argument(
        "--self-test-violation",
        action="store_true",
        help="Trigger one planted violation and exit 10 with VIOLATION:",
    )
    parser.add_argument("--write-constants", type=pathlib.Path, help="Write constants.json")
    args = parser.parse_args()

    data = json.loads(args.witnesses.read_text(encoding="utf-8"))

    if args.self_test_violation:
        return run_self_test(data, violation_only=True)
    if args.self_test:
        return run_self_test(data, violation_only=False)

    try:
        report = run_all(data)
    except VerificationViolation as exc:
        print(f"VIOLATION: {exc}")
        return 10

    for row in report["baselines"]:
        print(
            f"BASELINE PASS: {row['name']} (N={row['N']}, |S|={row['out_degree']}, "
            f"arcs={row['arcs']}, alpha={row['alpha']}, max_tt={row['max_tt']}, "
            f"tt_{row['m']-1}_total={row['tt_prev_total']})"
        )
    for row in report["records"]:
        print(
            f"RECORD PASS: {row['name']} (N={row['N']}, |S|={row['out_degree']}, "
            f"arcs={row['arcs']}, alpha={row['alpha']}, max_tt={row['max_tt']}, "
            f"tt_{row['m']-1}_rooted={row['tt_prev_rooted_at_0']}, "
            f"tt_{row['m']-1}_total={row['tt_prev_total']})"
        )

    if args.write_constants:
        consts = build_constants(data, report)
        args.write_constants.write_text(json.dumps(consts, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"WROTE CONSTANTS: {args.write_constants}")

    print("ALL VERIFICATIONS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())

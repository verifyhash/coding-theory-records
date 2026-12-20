#!/usr/bin/env python3
"""
Standalone zero-dependency exact rational verifier for Delsarte LP
upper-bound certificates on codetables.de/BKLC (GF(5), GF(7), GF(8), GF(9)).

Uses Python stdlib only (fractions.Fraction, math.comb, json).
NO floating point arithmetic anywhere in verification.
"""
from __future__ import annotations

import json
import pathlib
from fractions import Fraction
from math import comb
from typing import List, Tuple

HERE = pathlib.Path(__file__).resolve().parent


def krawtchouk(j: int, x: int, n: int, q: int) -> int:
    s = 0
    for r in range(j + 1):
        s += ((-1) ** r) * ((q - 1) ** (j - r)) * comb(x, r) * comb(n - x, j - r)
    return s


def verify_root(n: int, q: int, k: int, d: int, nonzero_beta: List[Tuple[int, str]]) -> Tuple[bool, str]:
    terms = [(int(j), Fraction(s)) for j, s in nonzero_beta]
    beta_dict = dict(terms)
    b0 = beta_dict.get(0, Fraction(0))
    if b0 <= 0:
        return False, f"beta_0={b0} <= 0"
    for j, b in terms:
        if j < 0 or j > n:
            return False, f"invalid index j={j}"
        if j >= 1 and b < 0:
            return False, f"negative beta_{j}={b}"
    for x in range(d, n + 1):
        lx = sum(b * krawtchouk(j, x, n, q) for j, b in terms)
        if lx > 0:
            return False, f"Lambda({x})={lx} > 0"
    L0 = sum(b * krawtchouk(j, 0, n, q) for j, b in terms)
    ub = L0 / b0
    if ub >= q ** k:
        return False, f"bound {ub} >= q^k = {q ** k}"
    return True, f"{ub} (floor {int(ub)} < {q ** k})"


def main() -> None:
    roots_doc = json.loads((HERE / "roots.json").read_text())
    prop_doc = json.loads((HERE / "propagated.json").read_text())

    roots = roots_doc["roots"]
    by_id = {}
    for r in roots:
        ok, msg = verify_root(r["n"], r["q"], r["k"], r["d_ruled_out"], r["nonzero_beta"])
        assert ok, f"Root {r['id']} [{r['n']},{r['k']}]_{r['q']} FAILED: {msg}"
        assert msg.startswith(r["exact_bound"] + " "), f"Root {r['id']} bound mismatch: {msg} vs {r['exact_bound']}"
        assert r["new_ub"] == r["d_ruled_out"] - 1
        assert r["new_ub"] < r["codetables_old_ub"]
        assert r["new_ub"] >= r["codetables_lb"]
        assert r["closed_permanent"] == (r["new_ub"] == r["codetables_lb"])
        by_id[r["id"]] = r

    # Mandatory negative mutation controls
    r0 = roots[0]
    ok_mut1, _ = verify_root(r0["n"], r0["q"], r0["k"], r0["d_ruled_out"] - 1, r0["nonzero_beta"])
    assert not ok_mut1, "Mutation control 1 (d-1) unexpectedly passed!"
    bad_beta = [[j, s] for j, s in r0["nonzero_beta"]]
    bad_beta[-1][1] = str(Fraction(bad_beta[-1][1]) * -1)
    ok_mut2, _ = verify_root(r0["n"], r0["q"], r0["k"], r0["d_ruled_out"], bad_beta)
    assert not ok_mut2, "Mutation control 2 (negative beta) unexpectedly passed!"

    # Verify all propagated shortening/puncturing derivations
    closed_list = []
    seen_cells = set()
    by_q = {}
    for e in prop_doc["entries"]:
        key = (e["q"], e["n"], e["k"])
        assert key not in seen_cells, f"Duplicate cell {key}"
        seen_cells.add(key)
        r = by_id[e["root_id"]]
        assert e["q"] == r["q"]
        a = e["shorten_a"]
        b = e["puncture_b"]
        assert a >= 0 and b >= 0
        assert e["k"] - r["k"] == a
        assert (e["n"] - e["k"]) - (r["n"] - r["k"]) == b
        ruled_d = r["d_ruled_out"] + b
        assert ruled_d - b >= 1
        assert e["new_ub"] == ruled_d - 1
        assert e["new_ub"] < e["codetables_old_ub"]
        assert e["delta_ub"] == e["codetables_old_ub"] - e["new_ub"]
        assert e["new_ub"] >= e["codetables_lb"]
        assert e["closed_permanent"] == (e["new_ub"] == e["codetables_lb"])
        st = by_q.setdefault(e["q"], {"improved": 0, "closed": 0, "ub2": 0})
        st["improved"] += 1
        if e["closed_permanent"]:
            st["closed"] += 1
            closed_list.append((e["q"], e["n"], e["k"], e["codetables_lb"], e["codetables_old_ub"]))
        if e["delta_ub"] >= 2:
            st["ub2"] += 1

    print(f"PASS: {len(roots)}/{len(roots)} exact rational Delsarte LP roots verified (2/2 mutation controls caught).")
    print(f"PASS: {len(prop_doc['entries'])}/{len(prop_doc['entries'])} shortened/punctured live codetables.de UB reductions verified.")
    print(f"Permanent LB==UB closures ({len(closed_list)}): {sorted(closed_list)}")
    print(f"By field: {dict(sorted(by_q.items()))}")


if __name__ == "__main__":
    main()

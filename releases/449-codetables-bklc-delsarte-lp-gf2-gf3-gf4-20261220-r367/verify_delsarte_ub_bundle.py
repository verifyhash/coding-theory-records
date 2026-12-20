#!/usr/bin/env python3
"""
Standalone zero-dependency exact rational verifier for Delsarte LP
upper-bound certificates on GF(2), GF(3), GF(4) high-n (131..256).
Uses Python stdlib only (fractions.Fraction, math.comb, json). ZERO floats!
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
    b0 = dict(terms).get(0, Fraction(0))
    if b0 <= 0:
        return False, f"beta_0={b0} <= 0"
    for j, b in terms:
        if j < 0 or j > n or (j >= 1 and b < 0):
            return False, f"invalid beta_{j}={b}"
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
        assert msg.startswith(r["exact_bound"] + " "), f"Root {r['id']} mismatch"
        by_id[r["id"]] = r

    # Mandatory negative mutation controls
    r0 = roots[0]
    ok1, _ = verify_root(r0["n"], r0["q"], r0["k"], r0["d_ruled_out"] - 1, r0["nonzero_beta"])
    assert not ok1, "Mutation 1 (d-1) unexpectedly passed!"
    bad = [[j, s] for j, s in r0["nonzero_beta"]]
    bad[-1][1] = str(Fraction(bad[-1][1]) * -1)
    ok2, _ = verify_root(r0["n"], r0["q"], r0["k"], r0["d_ruled_out"], bad)
    assert not ok2, "Mutation 2 (negative beta) unexpectedly passed!"

    seen = set()
    closed = []
    by_q = {}
    for e in prop_doc["entries"]:
        key = (e["q"], e["n"], e["k"])
        assert key not in seen
        seen.add(key)
        r = by_id[e["root_id"]]
        assert e["q"] == r["q"]
        if e.get("parity_ext"):
            assert r["q"] == 2 and r["d_ruled_out"] % 2 == 0 and r["d_ruled_out"] >= 2
            nr, dr = r["n"] - 1, r["d_ruled_out"] - 1
        else:
            nr, dr = r["n"], r["d_ruled_out"]
        a, b = e["shorten_a"], e["puncture_b"]
        assert a >= 0 and b >= 0
        assert e["k"] - r["k"] == a
        assert (e["n"] - e["k"]) - (nr - r["k"]) == b
        ruled_d = dr + b
        assert ruled_d - b >= 1
        assert e["new_ub"] == ruled_d - 1
        assert e["new_ub"] < e["codetables_old_ub"]
        assert e["new_ub"] >= e["codetables_lb"]
        assert e["delta_ub"] == e["codetables_old_ub"] - e["new_ub"]
        assert e["closed_permanent"] == (e["new_ub"] == e["codetables_lb"])
        st = by_q.setdefault(e["q"], {"improved": 0, "closed": 0, "max_delta": 0})
        st["improved"] += 1
        if e["closed_permanent"]:
            st["closed"] += 1
            closed.append((e["q"], e["n"], e["k"], e["codetables_lb"], e["codetables_old_ub"]))
        st["max_delta"] = max(st["max_delta"], e["delta_ub"])

    print(f"PASS: {len(roots)}/{len(roots)} exact rational Delsarte LP roots verified (2/2 mutation controls caught).")
    print(f"PASS: {len(prop_doc['entries'])}/{len(prop_doc['entries'])} propagated UB reductions verified (shorten + puncture + binary parity ext).")
    print(f"Permanent LB==UB closures ({len(closed)}): {sorted(closed)}")
    print(f"By field: {dict(sorted(by_q.items()))}")


if __name__ == "__main__":
    main()

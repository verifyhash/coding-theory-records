#!/usr/bin/env python3
"""Zero-dependency pure fractions.Fraction verifier for GF(2,3) Wave 2 Delsarte LP delta bundle."""
from __future__ import annotations
import json, pathlib
from fractions import Fraction
from math import comb

HERE = pathlib.Path(__file__).resolve().parent

def kraw(j, x, n, q):
    return sum(((-1) ** r) * ((q - 1) ** (j - r)) * comb(x, r) * comb(n - x, j - r) for r in range(j + 1))

def verify_root(n, q, k, d, nz):
    terms = [(int(j), Fraction(s)) for j, s in nz]
    b0 = dict(terms).get(0, Fraction(0))
    if b0 <= 0 or any(j < 0 or j > n or (j >= 1 and b < 0) for j, b in terms):
        return False, "bad beta"
    for x in range(d, n + 1):
        if sum(b * kraw(j, x, n, q) for j, b in terms) > 0:
            return False, f"Lambda({x})>0"
    ub = sum(b * kraw(j, 0, n, q) for j, b in terms) / b0
    return (ub < q ** k), f"{ub}"

def main():
    roots = json.loads((HERE / "roots.json").read_text())["roots"]
    prop = json.loads((HERE / "propagated.json").read_text())["entries"]
    by_id = {}
    for r in roots:
        ok, msg = verify_root(r["n"], r["q"], r["k"], r["d_ruled_out"], r["nonzero_beta"])
        assert ok and msg == r["exact_bound"], f"Root {r['id']} failed: {msg}"
        by_id[r["id"]] = r
    r0 = roots[0]
    assert not verify_root(r0["n"], r0["q"], r0["k"], r0["d_ruled_out"] - 1, r0["nonzero_beta"])[0]
    bad = [[j, s] for j, s in r0["nonzero_beta"]]; bad[-1][1] = str(Fraction(bad[-1][1]) * -1)
    assert not verify_root(r0["n"], r0["q"], r0["k"], r0["d_ruled_out"], bad)[0]
    seen = set()
    for e in prop:
        k = (e["q"], e["n"], e["k"]); assert k not in seen; seen.add(k)
        r = by_id[e["root_id"]]
        assert e["q"] == r["q"]
        if e.get("parity_ext"):
            assert r["q"] == 2 and r["d_ruled_out"] % 2 == 0 and r["d_ruled_out"] >= 2
            nr, dr = r["n"] - 1, r["d_ruled_out"] - 1
        else:
            nr, dr = r["n"], r["d_ruled_out"]
        assert e["shorten_a"] >= 0 and e["puncture_b"] >= 0
        assert e["k"] - r["k"] == e["shorten_a"]
        assert (e["n"] - e["k"]) - (nr - r["k"]) == e["puncture_b"]
        assert e["new_ub"] == dr + e["puncture_b"] - 1
        assert e["codetables_lb"] <= e["new_ub"] < e["wave1_ub"] <= e["codetables_old_ub"]
    print(f"PASS: {len(roots)}/{len(roots)} Wave 2 roots + {len(prop)}/{len(prop)} strict-delta UB reductions verified (2/2 mutation controls caught).")

if __name__ == "__main__":
    main()

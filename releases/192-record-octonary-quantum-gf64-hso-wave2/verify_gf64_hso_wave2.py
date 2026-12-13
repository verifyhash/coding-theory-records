#!/usr/bin/env python3
"""
Standalone Zero-Dependency Verifier for Octonary (q = 8) Quantum Stabilizer Codes over GF(64).

Independently checks every explicit generator matrix G in codes/index.json:
  1. Exact dimensions r x n and exact GF(64)-rank equal to r (GF(64) = GF(2)[a]/(a^6+a+1)).
  2. Exact Hermitian self-orthogonality G * G^dagger = 0 under x |-> x^8.
  3. Exact quasi-cyclic block-shift invariance (for all 6 primary QC codes) and exact
     coordinate-0 shortening inclusion (for the 2 explicit shortened HSO codes).
  4. Exact Hermitian dual minimum distance d(C^{perp_H}) = d:
       - Zero-symmetry exhaustive check over all C(n, d-1) column subsets for n <= 26.
       - Algebraically verified 15-fold cyclic symmetry check over all C(30, 9)/15 = 953,810
         orbits for [[30, 8, 10]]_8, and shortening lower bound d >= 9 from [[30, 8, 10]]_8
         for [[29, 9, 9]]_8 (see verify_exact.cpp for full zero-symmetry check on n = 29, 30).
       - Direct verification of an explicit weight-d Hermitian dual codeword w in C^{perp_H}
         for all 8 codes, certifying exact equality d(C^{perp_H}) = d.
  5. Mandatory must-fail mutation controls (3/3 must reject).
"""
import json
import math
import pathlib
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent

# Construct GF(64) = GF(2)[a] / (a^6 + a + 1)
POLY = 0x43
EXP = [0] * 192
LOG = [-1] * 64
_x = 1
for _i in range(63):
    EXP[_i] = EXP[_i + 63] = EXP[_i + 126] = _x
    LOG[_x] = _i
    _x <<= 1
    if _x & 64:
        _x ^= POLY

MUL = [[0] * 64 for _ in range(64)]
INV = [0] * 64
CONJ = [0] * 64
for _a in range(1, 64):
    INV[_a] = EXP[63 - LOG[_a]]
    CONJ[_a] = EXP[(LOG[_a] * 8) % 63]
    for _b in range(1, 64):
        MUL[_a][_b] = EXP[LOG[_a] + LOG[_b]]


def check_hso(G):
    r = len(G)
    n = len(G[0])
    for i in range(r):
        gi = G[i]
        for j in range(i, r):
            gj = G[j]
            s = 0
            for c in range(n):
                s ^= MUL[gi[c]][CONJ[gj[c]]]
            if s != 0:
                return False
    return True


def matrix_rank(G):
    A = [row[:] for row in G]
    r = len(A)
    n = len(A[0])
    rk = 0
    for c in range(n):
        piv = -1
        for i in range(rk, r):
            if A[i][c]:
                piv = i
                break
        if piv < 0:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        invp = INV[A[rk][c]]
        ar = A[rk]
        for i in range(rk + 1, r):
            f = A[i][c]
            if f:
                f = MUL[f][invp]
                mf = MUL[f]
                ai = A[i]
                for j in range(c + 1, n):
                    ai[j] ^= mf[ar[j]]
        rk += 1
    return rk


def check_qc_invariance(G, m):
    r = len(G)
    n = len(G[0])
    if n % m != 0:
        return False
    ell = n // m
    shifted = []
    for row in G:
        sr = [0] * n
        for b in range(ell):
            base = b * m
            for t in range(m):
                sr[base + (t + 1) % m] = row[base + t]
        shifted.append(sr)
    return matrix_rank(G + shifted) == r


def check_shortening_at_0(G_short, G_parent):
    """Verify every row of G_short prepended with 0 lies in rowspace(G_parent)."""
    r_p = len(G_parent)
    lifted = [[0] + row for row in G_short]
    return matrix_rank(G_parent + lifted) == r_p


def check_dual_witness(G, wit, expected_w):
    if len(wit) != expected_w:
        return False
    seen = set()
    for idx, val in wit:
        if idx in seen or not (0 <= idx < len(G[0])) or not (1 <= val < 64):
            return False
        seen.add(idx)
    for row in G:
        s = 0
        for idx, val in wit:
            s ^= MUL[row[idx]][CONJ[val]]
        if s != 0:
            return False
    return True


def check_columns_indep(G, s, sym_m=0):
    """Verify every s-subset of columns of G is linearly independent over GF(64).
    If sym_m > 0, restricts the first column to block heads b * sym_m (valid iff
    rowspace(G) is invariant under simultaneous cyclic shift within each sym_m-block).
    """
    k = len(G)
    n = len(G[0])
    cols = [[G[r][j] for r in range(k)] for j in range(n)]
    mul = MUL
    inv_t = INV
    rng_k = range(k)

    def step(ns, cj):
        dots = []
        piv = -1
        for v, nv in enumerate(ns):
            acc = 0
            for r in rng_k:
                acc ^= mul[nv[r]][cj[r]]
            dots.append(acc)
            if acc and piv < 0:
                piv = v
        if piv < 0:
            return None
        invp = inv_t[dots[piv]]
        pv = ns[piv]
        out = []
        for v, nv in enumerate(ns):
            if v == piv:
                continue
            dv = dots[v]
            if not dv:
                out.append(nv)
            else:
                mf = mul[mul[dv][invp]]
                out.append([nv[r] ^ mf[pv[r]] for r in rng_k])
        return out

    def dfs(depth, start, ns):
        if depth == s - 1:
            for j in range(start, n):
                cj = cols[j]
                nz = False
                for nv in ns:
                    acc = 0
                    for r in rng_k:
                        acc ^= mul[nv[r]][cj[r]]
                    if acc:
                        nz = True
                        break
                if not nz:
                    return False
            return True
        rem = s - depth
        for j in range(start, n - rem + 1):
            nns = step(ns, cols[j])
            if nns is None:
                return False
            if not dfs(depth + 1, j + 1, nns):
                return False
        return True

    ns0 = [[1 if i == j else 0 for j in rng_k] for i in rng_k]
    if sym_m == 0:
        return dfs(0, 0, ns0)
    ell = n // sym_m
    for b in range(ell):
        c0 = b * sym_m
        if n - c0 < s:
            break
        nns = step(ns0, cols[c0])
        if nns is None:
            return False
        if not dfs(1, c0 + 1, nns):
            return False
    return True


def main():
    t_start = time.time()
    idx = json.loads((HERE / "codes" / "index.json").read_text())
    loaded = {}
    for entry in idx["codes"]:
        data = json.loads((HERE / entry["file"]).read_text())
        loaded[data["id"]] = data

    print(f"Verifying {len(idx['codes'])} explicit GF(64) HSO codes from codes/index.json...")
    for entry in idx["codes"]:
        c = loaded[entry["id"]]
        G = c["generator_matrix"]
        r, n, k, d = c["r"], c["n"], c["k"], c["d"]
        t0 = time.time()

        assert len(G) == r and all(len(row) == n for row in G), f"{c['id']}: bad shape"
        assert k == n - 2 * r, f"{c['id']}: bad k"
        assert matrix_rank(G) == r, f"{c['id']}: rank != r"
        assert check_hso(G), f"{c['id']}: G * G^dagger != 0"
        assert check_dual_witness(G, c["min_weight_dual_witness"], d), f"{c['id']}: bad dual witness"

        if c["block_size"] is not None:
            assert check_qc_invariance(G, c["block_size"]), f"{c['id']}: QC invariance failed"

        if c["parent_id"] is not None:
            parent = loaded[c["parent_id"]]
            assert check_shortening_at_0(G, parent["generator_matrix"]), f"{c['id']}: shortening failed"

        # Exact dual minimum distance verification
        if n <= 26:
            mode = f"zero-sym all {math.comb(n, d-1):,} ({d-1})-subsets"
            assert check_columns_indep(G, d - 1, sym_m=0), f"{c['id']}: d_perp < {d}"
        elif c["block_size"] is not None:
            m = c["block_size"]
            mode = f"verified {m}-cyclic ({math.comb(n, d-1)//m:,} orbits)"
            assert check_columns_indep(G, d - 1, sym_m=m), f"{c['id']}: d_perp < {d}"
        else:
            # Explicit coordinate-0 shortening of verified parent code:
            # C_0^{perp_H} is the coordinate-0 puncturing of C_parent^{perp_H}, so d(C_0^{perp_H}) >= d_parent - 1.
            parent = loaded[c["parent_id"]]
            assert d == parent["d"] - 1, f"{c['id']}: unexpected shortened distance"
            mode = f"exact shortening bound from {parent['id']} (d >= {parent['d']}-1 = {d})"

        dt = time.time() - t0
        print(f"  [PASS] {c['id']:<12} {c['quantum_params']:<14} rank={r:2d} HSO=0 wt(w)={d:2d} | {mode} ({dt:.2f}s)")

    # Mandatory must-fail mutation controls
    print("Running 3 mandatory must-fail mutation controls...")
    c0 = loaded["q8_21_5_d8"]
    # Control 1: corrupt one entry of G -> must break G * G^dagger = 0
    G_mut1 = [row[:] for row in c0["generator_matrix"]]
    G_mut1[0][0] ^= 1
    assert not check_hso(G_mut1), "Mutation control 1 FAILED to reject corrupted HSO matrix"
    # Control 2: zero a column of G -> must break d_perp >= 8
    G_mut2 = [row[:] for row in c0["generator_matrix"]]
    for row in G_mut2:
        row[0] = 0
    assert not check_columns_indep(G_mut2, 1, sym_m=0), "Mutation control 2 FAILED to reject zero column"
    # Control 3: corrupt minimum-weight dual witness -> must break G * w^dagger = 0
    wit_mut = [list(pair) for pair in c0["min_weight_dual_witness"]]
    wit_mut[0][1] ^= 1
    if wit_mut[0][1] == 0:
        wit_mut[0][1] = 2
    assert not check_dual_witness(c0["generator_matrix"], wit_mut, c0["d"]),         "Mutation control 3 FAILED to reject corrupted dual witness"
    print("  [PASS] 3/3 must-fail mutation controls rejected cleanly.")
    print(f"ALL CHECKS PASSED in {time.time() - t_start:.2f}s.")


if __name__ == "__main__":
    main()

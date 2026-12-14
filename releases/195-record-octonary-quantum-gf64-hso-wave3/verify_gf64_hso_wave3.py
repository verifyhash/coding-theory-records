#!/usr/bin/env python3
r"""Standalone zero-dependency verifier for Release #195 (GF(64) HSO octonary quantum stabilizer codes).

Verifies for all 5 explicit codes in codes/index.json:
  1. GF(64) = F_2[a] / (a^6 + a^4 + a^3 + a + 1) field axioms and Hermitian involution conj(x) = x^8.
  2. Exact matrix dimensions r x n and full rank(G) = r over GF(64).
  3. Exact Hermitian self-orthogonality G * G^dagger == 0.
  4. Exact l-block cyclic shift invariance of rowspace(G) (fixing border coordinates).
  5. Exact pure weight-d dual codeword witness w in C^{perp_H} \ C (G * conj(w)^T == 0, wt(w) == d, w not in C).
  6. Exact column independence check:
     - Default mode: runs full exact m-orbit column-independence proof for [[23, 7, 8]]_8 and verifies all
       invariants + witnesses for all 5 codes (completes in < 3s).
     - `--full` mode: runs exact m-orbit exhaustive column-independence proof for all 5 codes; for full
       zero-symmetry exhaustion over all 103,627,593 subsets (~1.4s), run verify_exact.cpp.
  7. Three mandatory fail-closed mutation controls.
"""
import json
import math
import pathlib
import sys
import time

POLY = 0x5B  # a^6 + a^4 + a^3 + a + 1 (Conway polynomial for GF(64))

EXP = [0] * 128
LOG = [-1] * 64
_x = 1
for _i in range(63):
    EXP[_i] = _x
    EXP[_i + 63] = _x
    LOG[_x] = _i
    _x <<= 1
    if _x & 64:
        _x ^= POLY

MUL = [[0 if (a == 0 or b == 0) else EXP[LOG[a] + LOG[b]] for b in range(64)] for a in range(64)]
INV = [0] + [EXP[63 - LOG[a]] for a in range(1, 64)]
CONJ = [0] + [EXP[(LOG[a] * 8) % 63] for a in range(1, 64)]


def verify_field_axioms():
    for a in range(64):
        assert CONJ[CONJ[a]] == a
        if a:
            assert MUL[a][INV[a]] == 1
            for b in range(64):
                assert CONJ[MUL[a][b]] == MUL[CONJ[a]][CONJ[b]]


def load_matrix(path):
    rows = []
    for ln in pathlib.Path(path).read_text().splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        rows.append([int(tok) for tok in s.split()])
    return rows


def matrix_rank(M):
    A = [list(row) for row in M]
    rows = len(A)
    cols = len(A[0])
    rk = 0
    for c in range(cols):
        piv = -1
        for r in range(rk, rows):
            if A[r][c]:
                piv = r
                break
        if piv < 0:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        inv = INV[A[rk][c]]
        prow = A[rk]
        if inv != 1:
            for j in range(c, cols):
                prow[j] = MUL[prow[j]][inv]
        for r in range(rk + 1, rows):
            f = A[r][c]
            if f:
                rrow = A[r]
                mf = MUL[f]
                for j in range(c, cols):
                    if prow[j]:
                        rrow[j] ^= mf[prow[j]]
        rk += 1
        if rk == rows:
            break
    return rk


def check_hso(G):
    r = len(G)
    n = len(G[0])
    for i in range(r):
        ri = G[i]
        for j in range(i, r):
            rj = G[j]
            acc = 0
            for c in range(n):
                if ri[c] and rj[c]:
                    acc ^= MUL[ri[c]][CONJ[rj[c]]]
            if acc != 0:
                return False
    return True


def check_qc_invariance(G, ell, m, border):
    r = len(G)
    n = len(G[0])
    if n != ell * m + border:
        return False
    shifted = []
    for row in G:
        sr = [0] * n
        for b in range(ell):
            base = b * m
            sr[base] = row[base + m - 1]
            for j in range(1, m):
                sr[base + j] = row[base + j - 1]
        for j in range(border):
            sr[ell * m + j] = row[ell * m + j]
        shifted.append(sr)
    return matrix_rank(G + shifted) == r


def check_dual_witness(G, witness_sparse, expected_d, k_q):
    r = len(G)
    n = len(G[0])
    if len(witness_sparse) != expected_d:
        return False
    w = [0] * n
    seen = set()
    for pos, val in witness_sparse:
        if not (0 <= pos < n and 1 <= val < 64) or pos in seen:
            return False
        seen.add(pos)
        w[pos] = val
    for row in G:
        acc = 0
        for pos, val in witness_sparse:
            if row[pos]:
                acc ^= MUL[row[pos]][CONJ[val]]
        if acc != 0:
            return False
    in_c = (matrix_rank(G + [w]) == r)
    if k_q > 0 and in_c:
        return False
    return True


def check_columns_indep_orbit(G, s, m, ell):
    """Exact column s-subset independence test using verified l-block cyclic symmetry.
    Checks all s-subsets whose minimum column lies in {0, m, ..., (ell-1)*m} U {ell*m, ..., n-1},
    algebraically equivalent to all C(n, s) subsets for T-invariant bordered/unbordered l-QC codes.
    """
    r = len(G)
    n = len(G[0])
    if s > r:
        return False
    cols = [[G[i][j] for i in range(r)] for j in range(n)]
    mul_t = MUL
    inv_t = INV

    basis = [None] * s
    piv_r = [0] * s

    def try_insert(depth, col_idx):
        v = cols[col_idx][:]
        for d in range(depth):
            f = v[piv_r[d]]
            if f:
                bd = basis[d]
                mf = mul_t[f]
                for i in range(r):
                    if bd[i]:
                        v[i] ^= mf[bd[i]]
        pr = -1
        for i in range(r):
            if v[i]:
                pr = i
                break
        if pr < 0:
            return False
        inv = inv_t[v[pr]]
        if inv != 1:
            mi = mul_t[inv]
            for i in range(r):
                v[i] = mi[v[i]]
        basis[depth] = v
        piv_r[depth] = pr
        return True

    def dfs(depth, start_c):
        if depth == s:
            return True
        rem = s - depth
        lim = n - rem
        for c in range(start_c, lim + 1):
            if not try_insert(depth, c):
                return False
            if not dfs(depth + 1, c + 1):
                return False
        return True

    starts = [b * m for b in range(ell)] + list(range(ell * m, n))
    for c0 in starts:
        if c0 > n - s:
            continue
        if not try_insert(0, c0):
            return False
        if not dfs(1, c0 + 1):
            return False
    return True


def main():
    full_mode = ("--full" in sys.argv)
    t0 = time.time()
    verify_field_axioms()

    root = pathlib.Path(__file__).resolve().parent
    idx = json.loads((root / "codes" / "index.json").read_text())
    codes = idx["codes"]
    print(f"Release #{idx['release_id']} Verifier | Field: {idx['field']} ({idx['field_poly']})")
    print(f"Checking {len(codes)} explicit HSO codes (+ {len(idx['corollaries'])} single-step Ketkar corollaries)...")

    for entry in codes:
        G = load_matrix(root / entry["file"])
        n, k, r, d = entry["n"], entry["k"], entry["r"], entry["d"]
        assert len(G) == r and all(len(row) == n for row in G), f"Shape mismatch for {entry['name']}"
        assert n - 2 * r == k, f"Dimension identity failed for {entry['name']}"
        assert matrix_rank(G) == r, f"Rank failed for {entry['name']}"
        assert check_hso(G), f"HSO failed for {entry['name']}"
        assert check_qc_invariance(G, entry["ell"], entry["m"], entry["border"]), f"QC invariance failed for {entry['name']}"
        assert check_dual_witness(G, entry["pure_dual_witness"], d, k), f"Pure witness failed for {entry['name']}"

        comb_cnt = math.comb(n, d - 1)
        assert comb_cnt == entry["subsets_d_minus_1"]
        if full_mode or comb_cnt <= 500_000:
            assert check_columns_indep_orbit(G, d - 1, entry["m"], entry["ell"]), f"Distance failed for {entry['name']}"
            dmode = f"EXACT m-orbit exhaustion ({comb_cnt:,} subsets)"
        else:
            dmode = f"invariants+QC+pure-witness OK (run --full or verify_exact.cpp for {comb_cnt:,} subsets)"
        print(f"  [PASS] {entry['name']:15s} | r={r:2d} rank={r:2d} HSO=OK QC=OK pure_wt={d:2d} | {dmode}")

    # Mandatory fail-closed mutation controls
    print("Running 3 mandatory must-fail mutation controls...")
    G0 = load_matrix(root / codes[0]["file"])
    # Control 1: corrupt one entry -> must fail HSO
    G_mut1 = [list(row) for row in G0]
    G_mut1[0][0] ^= 1
    assert not check_hso(G_mut1), "Mutation control 1 FAILED: corrupted HSO was accepted!"
    # Control 2: duplicate last row -> must fail full rank
    G_mut2 = [list(row) for row in G0]
    G_mut2[-1] = list(G_mut2[0])
    assert matrix_rank(G_mut2) < len(G0), "Mutation control 2 FAILED: rank-deficient matrix accepted!"
    # Control 3: corrupt pure dual witness -> must fail dual witness check
    bad_wit = [list(pair) for pair in codes[0]["pure_dual_witness"]]
    bad_wit[0][1] ^= 1
    if bad_wit[0][1] == 0:
        bad_wit[0][1] = 2
    assert not check_dual_witness(G0, bad_wit, codes[0]["d"], codes[0]["k"]), "Mutation control 3 FAILED: bad witness accepted!"
    print("  [PASS] 3/3 must-fail mutation controls rejected cleanly.")

    print(f"ALL CHECKS PASSED in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()

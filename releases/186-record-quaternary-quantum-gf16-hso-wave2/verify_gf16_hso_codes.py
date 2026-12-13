#!/usr/bin/env python3
r"""
Independent zero-dependency Python verifier for VerifyHash Release #186:
9 explicit GF(16)-linear Hermitian self-orthogonal codes [n, r]_16 yielding
9 pure quaternary quantum stabilizer codes [[n, n - 2r, d]]_4.

Checks:
  1. GF(16) = F_2[alpha]/(alpha^4 + alpha + 1) arithmetic and Frobenius conj(x) = x^4.
  2. Exact Hermitian self-orthogonality G * G^dagger = 0 and full rank rank_{GF(16)}(G) = r.
  3. Exact unitary monomial shift invariance T(C) = C for each code's (m, ell, b, lam, border_omegas).
  4. Explicit weight-d witness v* in C^{perp_H} \ C (G * conj(v*) = 0, wt(v*) = d, rank([G; v*]) = r + 1).
  5. Pure-Python zero-symmetry exact MITM dual-distance certification for d <= 6 codes
     ([[23, 13, 5]]_4, [[16, 4, 6]]_4, [[21, 9, 6]]_4).
  6. Three fail-closed mutation controls (HSO break, rank drop, witness corruption).
"""
import json, pathlib, sys, time

ROOT = pathlib.Path(__file__).resolve().parent

MUL = [[0]*16 for _ in range(16)]
for a in range(16):
    for b in range(16):
        r = 0; aa = a; bb = b
        for _ in range(4):
            if bb & 1: r ^= aa
            hi = aa & 8
            aa = (aa << 1) & 15
            if hi: aa ^= 3
            bb >>= 1
        MUL[a][b] = r

INV = [0]*16
for a in range(1, 16):
    for b in range(1, 16):
        if MUL[a][b] == 1: INV[a] = b

CONJ = [MUL[MUL[a][a]][MUL[a][a]] for a in range(16)]

def rank_gf16(mat):
    M = [list(row) for row in mat]
    rows, cols = len(M), len(M[0])
    rk = 0
    for c in range(cols):
        if rk == rows: break
        piv = next((i for i in range(rk, rows) if M[i][c]), -1)
        if piv < 0: continue
        M[rk], M[piv] = M[piv], M[rk]
        inv_v = INV[M[rk][c]]
        M[rk] = [MUL[x][inv_v] for x in M[rk]]
        for i in range(rk + 1, rows):
            f = M[i][c]
            if f:
                M[i] = [M[i][j] ^ MUL[f][M[rk][j]] for j in range(cols)]
        rk += 1
    return rk

def check_hso(G):
    r, n = len(G), len(G[0])
    for i in range(r):
        for j in range(i, r):
            s = 0
            for c in range(n):
                s ^= MUL[G[i][c]][CONJ[G[j][c]]]
            if s != 0:
                return False
    return True

def apply_shift(row, m, ell, b, lam, border_omegas):
    out = [0]*len(row)
    for t in range(ell):
        base = t * m
        out[base] = MUL[lam][row[base + m - 1]]
        for j in range(1, m):
            out[base + j] = row[base + j - 1]
    for bi in range(b):
        out[ell * m + bi] = MUL[border_omegas[bi]][row[ell * m + bi]]
    return out

def check_shift_inv(G, m, ell, b, lam, border_omegas):
    r = len(G)
    for row in G:
        shifted = apply_shift(row, m, ell, b, lam, border_omegas)
        if rank_gf16(G + [shifted]) != r:
            return False
    return True

def check_witness(G, supp, vals, expected_d):
    r, n = len(G), len(G[0])
    if len(supp) != expected_d or len(vals) != expected_d or len(set(supp)) != expected_d:
        return False
    v = [0]*n
    for idx, val in zip(supp, vals):
        if not (0 <= idx < n) or not (1 <= val < 16):
            return False
        v[idx] = val
    for i in range(r):
        s = 0
        for j in range(n):
            s ^= MUL[G[i][j]][CONJ[v[j]]]
        if s != 0:
            return False
    return rank_gf16(G + [v]) == r + 1

def exact_mitm_no_wt_lt(G, target_d):
    """Pure-Python zero-symmetry exact check that C^{perp_H} has no nonzero codeword of weight < target_d (for target_d <= 6)."""
    r, n = len(G), len(G[0])
    # Pack each column of H = conj(G) as 4r-bit int
    cols = []
    for j in range(n):
        col = 0
        for i in range(r):
            col |= CONJ[G[i][j]] << (4 * i)
        if col == 0:
            return False
        cols.append(col)
    sc = [[0]*16 for _ in range(n)]
    for j in range(n):
        sc[j][1] = cols[j]
        for c in range(2, 16):
            val = 0
            for i in range(r):
                val |= MUL[c][(cols[j] >> (4 * i)) & 15] << (4 * i)
            sc[j][c] = val

    def canon(v):
        # Scale so lowest nonzero nibble is 1
        tmp = v
        sh = 0
        while (tmp & 15) == 0:
            tmp >>= 4
            sh += 4
        lead = tmp & 15
        if lead == 1:
            return v
        inv_l = INV[lead]
        res = 0
        for i in range(r):
            nib = (v >> (4 * i)) & 15
            if nib:
                res |= MUL[inv_l][nib] << (4 * i)
        return res

    # Build weight 1 and weight 2 syndrome set
    s12 = set()
    for i in range(n):
        k = canon(sc[i][1])
        if k in s12:
            return False
        s12.add(k)
    if target_d <= 3:
        return True
    for i in range(n):
        ci = sc[i][1]
        for j in range(i + 1, n):
            for c in range(1, 16):
                s = ci ^ sc[j][c]
                if s == 0:
                    return False
                k = canon(s)
                if k in s12:
                    return False
                s12.add(k)
    if target_d <= 5:
        return True
    # target_d == 6: check all weight-3 syndromes against s12
    for i in range(n):
        ci = sc[i][1]
        for j in range(i + 1, n):
            for c1 in range(1, 16):
                s12_v = ci ^ sc[j][c1]
                for l in range(j + 1, n):
                    for c2 in range(1, 16):
                        s = s12_v ^ sc[l][c2]
                        if s == 0 or canon(s) in s12:
                            return False
    return True

def main():
    t0 = time.time()
    idx = json.loads((ROOT / "codes/index.json").read_text())
    codes = idx["codes"]
    assert len(codes) == idx["direct_code_count"] == 9
    for entry in codes:
        c = json.loads((ROOT / entry["file"]).read_text())
        G = c["G"]
        n, kq, r, d = c["n"], c["k_quantum"], c["r_hso"], c["d_exact"]
        assert len(G) == r and all(len(row) == n for row in G)
        assert kq == n - 2 * r
        assert check_hso(G), f"HSO failed for {c['code_id']}"
        assert rank_gf16(G) == r, f"Rank failed for {c['code_id']}"
        assert check_shift_inv(G, c["m"], c["ell"], c["b"], c["lam"], c["border_omegas"]), f"Shift-inv failed for {c['code_id']}"
        assert check_witness(G, c["witness_support"], c["witness_values"], d), f"Witness failed for {c['code_id']}"
        extra = ""
        if d <= 6:
            assert exact_mitm_no_wt_lt(G, d), f"Exact MITM failed for {c['code_id']}"
            extra = f" | pure-Py zero-sym wt<{d}=NONE (exact d={d})"
        ub_s = " [UB CLOSURE]" if c["closes_codetables_ub"] else ""
        print(f"  [PASS] {c['code_id']:12s} | [[{n:2d},{kq:2d},{d}]]_4 (r={r:2d}) | HSO=OK rank={r}/{r} shift-inv=OK wt-{d} witness=OK{extra}{ub_s}")

    # 3 Fail-closed mutation controls on q4_23_13_d5
    c0 = json.loads((ROOT / "codes/q4_23_13_d5.json").read_text())
    G_bad_hso = [list(row) for row in c0["G"]]
    G_bad_hso[0][0] ^= 1
    assert not check_hso(G_bad_hso), "Mutation control 1 (HSO break) must fail!"

    G_bad_rk = [list(row) for row in c0["G"]]
    G_bad_rk[-1] = list(G_bad_rk[0])
    assert rank_gf16(G_bad_rk) < c0["r_hso"], "Mutation control 2 (rank drop) must fail!"

    bad_vals = list(c0["witness_values"])
    bad_vals[0] = (bad_vals[0] % 15) + 1
    assert not check_witness(c0["G"], c0["witness_support"], bad_vals, c0["d_exact"]), "Mutation control 3 (witness corruption) must fail!"

    print(f"  [PASS] 3/3 fail-closed mutation controls (HSO break, rank drop, witness corruption) rejected as required.")
    print(f"ALL 9/9 GF(16) HSO CODES + 3/3 MUTATION CONTROLS VERIFIED ({time.time()-t0:.3f}s)")

if __name__ == "__main__":
    main()

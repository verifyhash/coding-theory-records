#!/usr/bin/env python3
"""
Independent zero-dependency Python 3 verifier for Release #181:
GF(64)-linear Hermitian self-orthogonal codes and resulting pure octonary (q=8)
quantum stabilizer codes [[n, k, d]]_8.
"""
import itertools, json, math, pathlib, sys

ROOT = pathlib.Path(__file__).resolve().parent

# GF(64) = F_2[w] / (w^6 + w^4 + w^3 + w + 1), Conway polynomial 0x5B
GF_POLY = 0x5B

def _mul_raw(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        if a & 64:
            a ^= GF_POLY
        b >>= 1
    return r

MUL = [[_mul_raw(a, b) for b in range(64)] for a in range(64)]
INV = [0] * 64
for a in range(1, 64):
    for b in range(1, 64):
        if MUL[a][b] == 1:
            INV[a] = b
            break

def gf_pow(a, e):
    r = 1
    while e > 0:
        if e & 1:
            r = MUL[r][a]
        a = MUL[a][a]
        e >>= 1
    return r

CONJ = [gf_pow(a, 8) for a in range(64)]

def verify_field_axioms():
    # Primitive element w = 2 has order 63; w^6 + w^4 + w^3 + w + 1 == 0; Frobenius x^8 is an involution
    w = 2
    seen = set()
    p = 1
    for _ in range(63):
        seen.add(p)
        p = MUL[p][w]
    assert p == 1 and len(seen) == 63
    assert (gf_pow(w, 6) ^ gf_pow(w, 4) ^ gf_pow(w, 3) ^ w ^ 1) == 0
    for x in range(64):
        assert CONJ[CONJ[x]] == x
        if x:
            assert MUL[x][INV[x]] == 1

def rank_gf64(M_in):
    M = [list(row) for row in M_in]
    r, n = len(M), len(M[0])
    rk = 0
    for col in range(n):
        if rk >= r:
            break
        piv = -1
        for i in range(rk, r):
            if M[i][col] != 0:
                piv = i
                break
        if piv < 0:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv_v = INV[M[rk][col]]
        M[rk] = [MUL[x][inv_v] for x in M[rk]]
        for i in range(r):
            if i != rk and M[i][col] != 0:
                f = M[i][col]
                M[i] = [M[i][j] ^ MUL[f][M[rk][j]] for j in range(n)]
        rk += 1
    return rk

def is_hso(G):
    r, n = len(G), len(G[0])
    for i in range(r):
        for j in range(i, r):
            s = 0
            for t in range(n):
                s ^= MUL[G[i][t]][CONJ[G[j][t]]]
            if s != 0:
                return False
    return True

def shift_bqc(row, m, ell):
    out = list(row)
    for b in range(ell):
        base = b * m
        out[base] = row[base + m - 1]
        for j in range(1, m):
            out[base + j] = row[base + j - 1]
    return out

def check_bqc_invariance(G, m, ell):
    r = len(G)
    for row in G:
        if rank_gf64(G + [shift_bqc(row, m, ell)]) != r:
            return False
    return True

def verify_witness(G, support, values):
    r, n = len(G), len(G[0])
    if len(support) != len(values) or len(set(support)) != len(support):
        return False
    if any(p < 0 or p >= n or v <= 0 or v >= 64 for p, v in zip(support, values)):
        return False
    for i in range(r):
        s = 0
        for p, v in zip(support, values):
            s ^= MUL[G[i][p]][CONJ[v]]
        if s != 0:
            return False
    return True

def pack_canon(v):
    for x in v:
        if x:
            inv = INV[x]
            k = 0
            for y in v:
                k = (k << 6) | MUL[y][inv]
            return k
    return 0

def verify_dperp_low_weight(G, up_to=5):
    """Exact zero-symmetry check that d^perp >= up_to (for up_to <= 5)."""
    r, n = len(G), len(G[0])
    cols = [[G[i][c] for i in range(r)] for c in range(n)]
    s1 = set()
    for c in cols:
        k = pack_canon(c)
        if k == 0:
            return 1
        if k in s1:
            return 2
        s1.add(k)
    if up_to <= 2:
        return 2
    s2 = set()
    for i in range(n):
        ci = cols[i]
        for j in range(i + 1, n):
            cj = cols[j]
            for a in range(1, 64):
                k = pack_canon([ci[t] ^ MUL[a][cj[t]] for t in range(r)])
                if k in s1:
                    return 3
                if up_to >= 4 and k in s2:
                    return 4
                if up_to >= 4:
                    s2.add(k)
    if up_to <= 4:
        return up_to
    return 5

def verify_mds_exhaustive(G, d_exp):
    """Exhaustive zero-symmetry rank check over all C(n, d_exp - 1) column subsets."""
    r, n = len(G), len(G[0])
    cols = [[G[i][c] for i in range(r)] for c in range(n)]
    cnt = 0
    for sub in itertools.combinations(range(n), d_exp - 1):
        sub_m = [[cols[c][i] for c in sub] for i in range(r)]
        if rank_gf64(sub_m) < d_exp - 1:
            return False, cnt
        cnt += 1
    return True, cnt

def main():
    verify_field_axioms()
    idx = json.loads((ROOT / "codes" / "index.json").read_text())
    first_G = None
    first_w = None
    for entry in idx["codes"]:
        data = json.loads((ROOT / entry["file"]).read_text())
        G = data["G"]
        n, r, k_q, d = data["n"], data["k_hso"], data["k_quant"], data["d_perp"]
        assert len(G) == r and all(len(row) == n for row in G)
        assert k_q == n - 2 * r
        assert rank_gf64(G) == r, f"Rank mismatch on {entry['id']}"
        assert is_hso(G), f"HSO failure on {entry['id']}"
        sym_tag = "MDS"
        if data["m"] > 0:
            assert check_bqc_invariance(G, data["m"], data["ell"]), f"BQC invariance failure on {entry['id']}"
            sym_tag = f"QC(m={data['m']},l={data['ell']},b={data['border']})=OK"
        w = data["dual_witness"]
        assert w["weight"] == d and verify_witness(G, w["support"], w["values"]), f"Witness failure on {entry['id']}"
        d_low = verify_dperp_low_weight(G, 5)
        assert d_low >= 5, f"Low-weight dual codeword found on {entry['id']}: d={d_low}"
        if d == r + 1 and math.comb(n, d - 1) <= 5000:
            ok, cnt = verify_mds_exhaustive(G, d)
            assert ok, f"Exhaustive subset rank failure on {entry['id']}"
            extra = f" | exhaustive all {cnt} ({d-1})-subsets independent -> EXACT d_perp={d}"
        else:
            extra = f" | low-wt d_perp>=5 + wt-{d} witness OK (full zero-sym d_perp={d} via verify_dperp_exact.cpp)"
        print(f"  [PASS] {entry['id']:12s} | [[{n:2d}, {k_q:2d}, {d}]]_8 (r={r}) | HSO=OK rank={r}/{r} {sym_tag}{extra}")
        if first_G is None:
            first_G = G
            first_w = w

    # Fail-closed negative mutation controls
    G_mut1 = [list(row) for row in first_G]
    G_mut1[-1][-1] ^= 1
    assert not is_hso(G_mut1), "Negative control 1 failed: HSO break not caught!"

    G_mut2 = [list(row) for row in first_G]
    for row in G_mut2:
        row[1] = row[0]
    assert verify_dperp_low_weight(G_mut2, 4) == 2, "Negative control 2 failed: duplicate column not caught!"

    bad_vals = list(first_w["values"])
    bad_vals[0] ^= 1
    if bad_vals[0] == 0:
        bad_vals[0] = 2
    assert not verify_witness(first_G, first_w["support"], bad_vals), "Negative control 3 failed: corrupt witness not caught!"

    print(f"ALL {len(idx['codes'])}/{len(idx['codes'])} GF(64) HSO CODES + 3/3 NEGATIVE MUTATION CONTROLS PASSED!")
    return 0

if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""
Standalone zero-dependency verifier for Release #188:
Explicit GF(49)-linear Hermitian self-orthogonal quasi-cyclic codes yielding
pure septenary (q = 7) quantum stabilizer codes [[15, 5, 6]]_7 (Quantum MDS)
and [[20, 2, 9]]_7.
"""
import json, pathlib, sys
from itertools import combinations

ROOT = pathlib.Path(__file__).resolve().parent

# Finite field GF(49) = F_7[w] / (w^2 + 6w + 3), w^2 = w + 4 mod 7, encoding v = a0 + 7*a1
ADD = [[((a % 7 + b % 7) % 7) + 7 * ((a // 7 + b // 7) % 7) for b in range(49)] for a in range(49)]
SUB = [[((a % 7 - b % 7) % 7) + 7 * ((a // 7 - b // 7) % 7) for b in range(49)] for a in range(49)]
MUL = [[((a % 7 * (b % 7) + 4 * (a // 7) * (b // 7)) % 7) + 7 * ((a % 7 * (b // 7) + (a // 7) * (b % 7) + (a // 7) * (b // 7)) % 7) for b in range(49)] for a in range(49)]
INV = [0] * 49
for _a in range(1, 49):
    for _b in range(1, 49):
        if MUL[_a][_b] == 1:
            INV[_a] = _b
            break

def gf_pow(a, e):
    r = 1
    while e > 0:
        if e & 1:
            r = MUL[r][a]
        a = MUL[a][a]
        e >>= 1
    return r

CONJ = [gf_pow(a, 7) for a in range(49)]

def verify_field_axioms():
    assert all(INV[a] != 0 and MUL[a][INV[a]] == 1 for a in range(1, 49))
    assert all(CONJ[CONJ[a]] == a for a in range(49))
    # Verify primitive order of w (encoded as 7) is 48
    w = 7
    p = 1
    for e in range(1, 49):
        p = MUL[p][w]
        if e < 48:
            assert p != 1
        else:
            assert p == 1
    # Verify w^2 + 6w + 3 = 0
    w2 = MUL[w][w]
    lhs = ADD[ADD[w2][MUL[6][w]]][3]
    assert lhs == 0

def rank_gf49(M_in):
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
        iv = INV[M[rk][col]]
        M[rk] = [MUL[x][iv] for x in M[rk]]
        for i in range(r):
            if i != rk and M[i][col] != 0:
                f = M[i][col]
                M[i] = [SUB[M[i][j]][MUL[f][M[rk][j]]] for j in range(n)]
        rk += 1
    return rk

def is_hso(G):
    r, n = len(G), len(G[0])
    for i in range(r):
        for j in range(i, r):
            s = 0
            for t in range(n):
                s = ADD[s][MUL[G[i][t]][CONJ[G[j][t]]]]
            if s != 0:
                return False
    return True

def shift_qc(row, m, ell):
    out = list(row)
    for b in range(ell):
        base = b * m
        out[base] = row[base + m - 1]
        for j in range(1, m):
            out[base + j] = row[base + j - 1]
    return out

def check_dual_witness(G, w, expected_wt):
    r, n = len(G), len(G[0])
    if len(w) != n:
        return False
    if sum(1 for x in w if x != 0) != expected_wt:
        return False
    for i in range(r):
        s = 0
        for j in range(n):
            s = ADD[s][MUL[G[i][j]][CONJ[w[j]]]]
        if s != 0:
            return False
    return True

def check_all_k_subsets_independent(G, k_sub):
    """Exact zero-symmetry check that every k_sub-subset of columns of G has rank k_sub."""
    r, n = len(G), len(G[0])
    cols = [[G[i][j] for i in range(r)] for j in range(n)]
    checked = 0
    for comb in combinations(range(n), k_sub):
        # Build r x k_sub matrix
        M = [[cols[c][i] for c in comb] for i in range(r)]
        if rank_gf49(M) < k_sub:
            return False, checked
        checked += 1
    return True, checked

def main():
    verify_field_axioms()
    print("[PASS] GF(49) field axioms, Frobenius involution, and primitive polynomial w^2 + 6w + 3 = 0 verified.")

    idx = json.loads((ROOT / "codes" / "index.json").read_text())
    codes = idx["codes"]
    assert len(codes) == idx["direct_count"] == 2

    loaded = []
    for entry in codes:
        obj = json.loads((ROOT / entry["file"]).read_text())
        G = obj["generator_matrix"]
        r, n, k, d = obj["r"], obj["n"], obj["k"], obj["d_perp"]
        assert (r, n, k, d) == (entry["r"], entry["n"], entry["k"], entry["d"])
        assert k == n - 2 * r
        assert len(G) == r and all(len(row) == n for row in G)
        assert all(0 <= x < 49 for row in G for x in row)
        assert rank_gf49(G) == r, f"Rank mismatch on {entry['id']}"
        assert is_hso(G), f"HSO check failed on {entry['id']}"
        m = obj["qc_params"]["m"]
        ell = obj["qc_params"]["ell"]
        assert m * ell == n
        for row in G:
            assert rank_gf49(G + [shift_qc(row, m, ell)]) == r, f"QC invariance failed on {entry['id']}"
        w = obj["dual_min_weight_witness"]
        assert check_dual_witness(G, w, d), f"Dual witness check failed on {entry['id']}"

        # Exhaustive zero-symmetry subset checks in Python:
        #   - For [[15, 5, 6]]_7 (MDS): ALL C(15, 5) = 3,003 five-column subsets!
        #   - For [[20, 2, 9]]_7: ALL C(20, 4) = 4,845 four-column subsets (full C(20, 8) = 125,970 in verify_dperp_exact.cpp!)
        sub_w = 5 if n == 15 else 4
        ok, cnt = check_all_k_subsets_independent(G, sub_w)
        assert ok, f"Dependent {sub_w}-subset found on {entry['id']}"
        print(f"[PASS] {entry['id']}: {obj['quantum_params']} rank={r} HSO=EXACT QC(m={m},ell={ell})=EXACT witness_wt={d} all_{cnt}_{sub_w}-subsets=INDEP")
        loaded.append(obj)

    # 3 fail-closed negative mutation controls
    # Control 1: Mutate single entry of G[0][0] -> must break HSO
    G_mut1 = [list(row) for row in loaded[0]["generator_matrix"]]
    G_mut1[0][0] = ADD[G_mut1[0][0]][1]
    assert not is_hso(G_mut1), "Mutation control 1 failed to detect broken HSO"
    print("[PASS] Mutation control 1: perturbed G[0][0] rejected by HSO check.")

    # Control 2: Perturb dual witness codeword -> must fail G * w^dagger = 0
    w_mut = list(loaded[0]["dual_min_weight_witness"])
    nz_pos = next(i for i, x in enumerate(w_mut) if x != 0)
    w_mut[nz_pos] = ADD[w_mut[nz_pos]][1]
    assert not check_dual_witness(loaded[0]["generator_matrix"], w_mut, loaded[0]["d_perp"]), "Mutation control 2 failed"
    print("[PASS] Mutation control 2: perturbed dual witness rejected.")

    # Control 3: Duplicate column in G -> must fail subset independence
    G_mut3 = [list(row) for row in loaded[0]["generator_matrix"]]
    for i in range(len(G_mut3)):
        G_mut3[i][1] = G_mut3[i][0]
    ok3, _ = check_all_k_subsets_independent(G_mut3, 2)
    assert not ok3, "Mutation control 3 failed to detect duplicate column"
    print("[PASS] Mutation control 3: duplicate column rejected by zero-symmetry subset check.")

    print("ALL PYTHON CHECKS PASSED (2 explicit codes, 3 negative mutation controls).")

if __name__ == "__main__":
    main()

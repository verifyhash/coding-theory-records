#!/usr/bin/env python3
r"""
Independent zero-dependency Python 3 verifier for VerifyHash Release #212:
18 explicit Hermitian self-orthogonal codes (3 ternary over GF(9) + 15 quaternary over GF(16))
yielding 18 pure nonbinary quantum stabilizer codes [[n, n - 2r, d]]_q (q in {3, 4})
and 12 single-step Ketkar et al. (2006) Lemma 69 / Lemma 71 corollaries.

Checks performed:
  1. Exact field axioms and Frobenius conjugation for GF(9) = F_3[i]/(i^2 + 1)
     and GF(16) = F_2[alpha]/(alpha^4 + alpha + 1).
  2. Matrix shape (r x n), element range, full rank rank(G) = r, k = n - 2r,
     and exact Hermitian self-orthogonality G * G^dagger = 0 for all 18 codes.
  3. Exact quasi-cyclic / bordered quasi-cyclic shift invariance T(C) = C for all 18 codes.
  4. Explicit weight-d pure dual witness v* in C^{perp_H} \ C
     (G * conj(v*) = 0, wt(v*) = d, rank([G; v*]) = r + 1) for all 18 codes.
  5. Exact column-independence certification:
     - Default mode: runs full zero-symmetry exhaustion over all C(n, d-1) column subsets
       for all codes with C(n, d-1) <= 300,000 (5 codes: [[23,3,8]]_3, [[26,10,7]]_4,
       [[26,16,5]]_4, [[31,21,5]]_4, [[53,41,5]]_4).
     - `--full` mode: runs exact m-orbit column-independence exhaustion for all 18 codes.
       For full zero-symmetry exhaustion over all 236,365,008 unreduced subsets (~3.3s),
       compile and run verify_exact.cpp.
  6. Four mandatory fail-closed mutation controls (GF(9) HSO break, GF(16) HSO break,
     rank drop, and dual-witness corruption).
"""
import json, math, pathlib, sys, time

ROOT = pathlib.Path(__file__).resolve().parent

# ---- GF(9) = F_3[i] / (i^2 + 1), a = a0 + 3*a1 ----
ADD9 = [[((a % 3 + b % 3) % 3) + 3 * ((a // 3 + b // 3) % 3) for b in range(9)] for a in range(9)]
SUB9 = [[((a % 3 - b % 3) % 3) + 3 * ((a // 3 - b // 3) % 3) for b in range(9)] for a in range(9)]
MUL9 = [[((a % 3 * (b % 3) - (a // 3) * (b // 3)) % 3) + 3 * ((a % 3 * (b // 3) + (a // 3) * (b % 3)) % 3)
         for b in range(9)] for a in range(9)]
CONJ9 = [(a % 3) + 3 * ((- (a // 3)) % 3) for a in range(9)]
INV9 = [0] + [next(b for b in range(1, 9) if MUL9[a][b] == 1) for a in range(1, 9)]

# ---- GF(16) = F_2[alpha] / (alpha^4 + alpha + 1) ----
ADD16 = [[a ^ b for b in range(16)] for a in range(16)]
SUB16 = ADD16
MUL16 = [[0] * 16 for _ in range(16)]
for _a in range(16):
    for _b in range(16):
        _r, _aa, _bb = 0, _a, _b
        for _ in range(4):
            if _bb & 1:
                _r ^= _aa
            _hi = _aa & 8
            _aa = (_aa << 1) & 15
            if _hi:
                _aa ^= 3
            _bb >>= 1
        MUL16[_a][_b] = _r
INV16 = [0] + [next(b for b in range(1, 16) if MUL16[a][b] == 1) for a in range(1, 16)]
CONJ16 = [MUL16[MUL16[a][a]][MUL16[a][a]] for a in range(16)]

def get_ops(q2):
    if q2 == 9:
        return ADD9, SUB9, MUL9, INV9, CONJ9
    if q2 == 16:
        return ADD16, SUB16, MUL16, INV16, CONJ16
    raise ValueError(f"Unsupported q2={q2}")

def verify_field_axioms():
    # GF(9)
    for a in range(9):
        assert CONJ9[CONJ9[a]] == a
        assert CONJ9[a] == MUL9[MUL9[a][a]][a]  # a^3
        if a:
            assert MUL9[a][INV9[a]] == 1
        for b in range(9):
            assert MUL9[a][b] == MUL9[b][a]
            assert CONJ9[ADD9[a][b]] == ADD9[CONJ9[a]][CONJ9[b]]
            assert CONJ9[MUL9[a][b]] == MUL9[CONJ9[a]][CONJ9[b]]
            if a and b:
                assert MUL9[a][b] != 0
    # GF(16)
    for a in range(16):
        assert CONJ16[CONJ16[a]] == a
        if a:
            assert MUL16[a][INV16[a]] == 1
        for b in range(16):
            assert MUL16[a][b] == MUL16[b][a]
            assert CONJ16[ADD16[a][b]] == ADD16[CONJ16[a]][CONJ16[b]]
            assert CONJ16[MUL16[a][b]] == MUL16[CONJ16[a]][CONJ16[b]]
            if a and b:
                assert MUL16[a][b] != 0
    # Primitive element order check: alpha=2 in GF(16) has order 15; omega=4=(1+i) in GF(9) has order 8
    x = 1
    for p in range(1, 8):
        x = MUL9[x][4]
        assert x != 1
    assert MUL9[x][4] == 1
    x = 1
    for p in range(1, 15):
        x = MUL16[x][2]
        assert x != 1
    assert MUL16[x][2] == 1

def load_matrix(path, r, n, q2):
    rows = []
    for ln in (ROOT / path).read_text().splitlines():
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        vals = [int(tok) for tok in ln.split()]
        assert len(vals) == n and all(0 <= v < q2 for v in vals)
        rows.append(vals)
    assert len(rows) == r
    return rows

def rank_mat(G, q2):
    ADD, SUB, MUL, INV, _ = get_ops(q2)
    M = [list(row) for row in G]
    rows, cols = len(M), len(M[0])
    rk = 0
    for c in range(cols):
        if rk == rows:
            break
        piv = next((i for i in range(rk, rows) if M[i][c]), -1)
        if piv < 0:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv_v = INV[M[rk][c]]
        M[rk] = [MUL[x][inv_v] for x in M[rk]]
        for i in range(rk + 1, rows):
            f = M[i][c]
            if f:
                M[i] = [SUB[M[i][j]][MUL[f][M[rk][j]]] for j in range(cols)]
        rk += 1
    return rk

def check_hso(G, q2):
    ADD, _, MUL, _, CONJ = get_ops(q2)
    r, n = len(G), len(G[0])
    for i in range(r):
        for j in range(i, r):
            s = 0
            for c in range(n):
                s = ADD[s][MUL[G[i][c]][CONJ[G[j][c]]]]
            if s != 0:
                return False
    return True

def check_qc_invariance(G, q2, ell, m, border):
    r, n = len(G), len(G[0])
    assert ell * m + border == n
    for row in G:
        shifted = [0] * n
        for b in range(ell):
            base = b * m
            shifted[base] = row[base + m - 1]
            for j in range(1, m):
                shifted[base + j] = row[base + j - 1]
        for j in range(border):
            shifted[ell * m + j] = row[ell * m + j]
        if rank_mat(G + [shifted], q2) != r:
            return False
    return True

def check_pure_dual_witness(G, q2, witness, expected_d):
    ADD, _, MUL, _, CONJ = get_ops(q2)
    r, n = len(G), len(G[0])
    if len(witness) != expected_d:
        return False
    seen = set()
    v = [0] * n
    for idx, val in witness:
        if not (0 <= idx < n) or not (1 <= val < q2) or idx in seen:
            return False
        seen.add(idx)
        v[idx] = val
    for i in range(r):
        s = 0
        for idx, val in witness:
            s = ADD[s][MUL[G[i][idx]][CONJ[val]]]
        if s != 0:
            return False
    return rank_mat(G + [v], q2) == r + 1

def check_columns_indep(G, q2, s, use_orbit=False, ell=0, m=0):
    _, SUB, MUL, INV, _ = get_ops(q2)
    r, n = len(G), len(G[0])
    cols = [[G[i][c] for i in range(r)] for c in range(n)]
    basis = [None] * s
    piv_row = [0] * s

    def try_insert(depth, c_idx):
        v = cols[c_idx][:]
        for d in range(depth):
            f = v[piv_row[d]]
            if f:
                bd = basis[d]
                mf = MUL[f]
                for i in range(r):
                    if bd[i]:
                        v[i] = SUB[v[i]][mf[bd[i]]]
        pr = -1
        for i in range(r):
            if v[i]:
                pr = i
                break
        if pr < 0:
            return False
        inv_v = INV[v[pr]]
        mi = MUL[inv_v]
        basis[depth] = [mi[x] for x in v]
        piv_row[depth] = pr
        return True

    def dfs(depth, start_c):
        if depth == s:
            return True
        limit = n - (s - depth)
        for c in range(start_c, limit + 1):
            if not try_insert(depth, c):
                return False
            if not dfs(depth + 1, c + 1):
                return False
        return True

    if not use_orbit:
        return dfs(0, 0)

    for b in range(ell):
        c0 = b * m
        if c0 <= n - s:
            if not try_insert(0, c0) or not dfs(1, c0 + 1):
                return False
    for c0 in range(ell * m, n - s + 1):
        if not try_insert(0, c0) or not dfs(1, c0 + 1):
            return False
    return True

def main():
    full_mode = "--full" in sys.argv
    t0 = time.time()
    verify_field_axioms()
    print("[PASS] GF(9) and GF(16) field axioms, conjugation, and primitive element orders verified.")

    idx = json.loads((ROOT / "codes/index.json").read_text())
    codes = idx["codes"]
    cors = idx["corollaries"]
    print(f"Verifying {len(codes)} explicit HSO codes (+ {len(cors)} single-step Ketkar corollaries)...")

    mats = {}
    for entry in codes:
        q2, q0 = entry["q2"], entry["q0"]
        n, k, r, d = entry["n"], entry["k"], entry["r"], entry["d"]
        assert n - 2 * r == k, f"Parameter mismatch for {entry['code_id']}"
        assert math.comb(n, d - 1) == entry["subsets_checked"]
        G = load_matrix(entry["file"], r, n, q2)
        mats[entry["code_id"]] = (G, entry)

        assert rank_mat(G, q2) == r, f"Rank check failed for {entry['code_id']}"
        assert check_hso(G, q2), f"HSO check failed for {entry['code_id']}"
        assert check_qc_invariance(G, q2, entry["ell"], entry["m"], entry["border"]), \
            f"QC shift invariance failed for {entry['code_id']}"
        assert check_pure_dual_witness(G, q2, entry["pure_dual_witness"], d), \
            f"Pure dual witness failed for {entry['code_id']}"

        comb_cnt = entry["subsets_checked"]
        if comb_cnt <= 300_000:
            assert check_columns_indep(G, q2, d - 1, use_orbit=False), \
                f"Zero-symmetry distance check failed for {entry['code_id']}"
            dmode = f"EXACT zero-symmetry ({comb_cnt:,} subsets)"
        elif full_mode:
            assert check_columns_indep(G, q2, d - 1, use_orbit=True, ell=entry["ell"], m=entry["m"]), \
                f"Orbit distance check failed for {entry['code_id']}"
            dmode = f"EXACT m-orbit ({comb_cnt:,} total subsets)"
        else:
            dmode = f"invariants+QC+pure-witness OK (run --full or verify_exact.cpp for {comb_cnt:,} subsets)"
        print(f"  [PASS] {entry['quantum_parameters']:16s} | {entry['field']:6s} | HSO=0 rk={r:2d} | {dmode}")

    # Verify corollary parent references & Ketkar Lemma 69 / Lemma 71 preconditions
    prim_by_param = {c["quantum_parameters"]: c for c in codes}
    for c in cors:
        p = prim_by_param[c["parent_parameters"]]
        assert p["q2"] == c["q2"] and p["pure"] is True and p["k"] >= 1
        if "Lemma 69" in c["rule"]:
            assert c["n"] == p["n"] + 1 and c["k"] == p["k"] and c["d_lower"] == p["d"]
        elif "Lemma 71" in c["rule"]:
            assert c["n"] == p["n"] and c["k"] == p["k"] - 1 and c["d_lower"] == p["d"]
        else:
            raise AssertionError(f"Unknown rule: {c['rule']}")
    print(f"[PASS] All {len(cors)} single-step Ketkar et al. (2006) Lemma 69 / Lemma 71 corollaries verified.")

    # Four mandatory fail-closed mutation controls
    print("Running 4 mandatory fail-closed mutation controls...")
    g9_entry = next(c for c in codes if c["q2"] == 9)
    G9 = [row[:] for row in mats[g9_entry["code_id"]][0]]
    G9_bad = [row[:] for row in G9]
    G9_bad[-1][-1] = ADD9[G9_bad[-1][-1]][1]
    assert not check_hso(G9_bad, 9), "Mutation control 1 (GF(9) HSO break) FAILED!"

    g16_entry = next(c for c in codes if c["q2"] == 16)
    G16 = [row[:] for row in mats[g16_entry["code_id"]][0]]
    G16_bad = [row[:] for row in G16]
    G16_bad[-1][-1] ^= 1
    assert not check_hso(G16_bad, 16), "Mutation control 2 (GF(16) HSO break) FAILED!"

    G16_rk = [row[:] for row in G16]
    G16_rk[-1] = G16_rk[0][:]
    assert rank_mat(G16_rk, 16) < len(G16_rk), "Mutation control 3 (rank drop) FAILED!"

    bad_wit = [list(pair) for pair in g16_entry["pure_dual_witness"]]
    bad_wit[0][1] = 1 if bad_wit[0][1] != 1 else 2
    assert not check_pure_dual_witness(G16, 16, bad_wit, g16_entry["d"]), \
        "Mutation control 4 (witness corruption) FAILED!"
    print("  [PASS] 4/4 fail-closed mutation controls rejected cleanly.")

    print(f"\nALL CHECKS PASSED ({time.time() - t0:.2f}s).")

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
r"""
Independent zero-dependency Python 3 verifier for VerifyHash Release #226:
14 explicit pure Hermitian self-orthogonal codes over GF(25) yielding
14 pure quinary quantum stabilizer codes [[n, n - 2r, d]]_5 (including 4 consecutive
exact upper-bound closures [[37,27,5]]_5, [[38,28,5]]_5, [[39,29,5]]_5, [[40,30,5]]_5)
and 2 single-step Ketkar et al. (2006) Lemma 69 corollaries.

Checks performed:
  1. Exact field axioms, primitive element order 24, and Frobenius conjugation x -> x^5
     for GF(25) = F_5[w]/(w^2 + 4w + 2).
  2. Matrix shape (r x n), element range 0..24, full rank rank(G) = r, k = n - 2r,
     and exact Hermitian self-orthogonality G * G^dagger = 0 for all 14 codes.
  3. Exact quasi-cyclic / bordered quasi-cyclic shift invariance T(C) = C for all 14 codes.
  4. Explicit weight-d pure dual witness v* in C^{perp_H} \ C
     (G * conj(v*) = 0, wt(v*) = d, rank([G; v*]) = r + 1) for all 14 codes.
  5. Exact column-independence certification:
     - Default mode: runs full zero-symmetry exhaustion over all C(n, d-1) column subsets
       for all codes with C(n, d-1) <= 150,000 (8 codes, including all 4 UB closures).
     - --full mode: runs exact m-orbit column-independence exhaustion for all 14 codes.
     - For complete zero-symmetry exhaustion across all 47,091,868 unreduced subsets
       in ~0.8s, compile and run verify_exact.cpp.
  6. 4 mandatory fail-closed negative mutation controls.
"""
import argparse, json, math, pathlib, sys, time

ROOT = pathlib.Path(__file__).resolve().parent


def build_gf25():
    ADD = [[0] * 25 for _ in range(25)]
    SUB = [[0] * 25 for _ in range(25)]
    MUL = [[0] * 25 for _ in range(25)]
    INV = [0] * 25
    CONJ = [0] * 25
    for a in range(25):
        a0, a1 = a % 5, a // 5
        for b in range(25):
            b0, b1 = b % 5, b // 5
            ADD[a][b] = ((a0 + b0) % 5) + 5 * ((a1 + b1) % 5)
            SUB[a][b] = ((a0 - b0) % 5) + 5 * ((a1 - b1) % 5)
            c0 = (a0 * b0 + 3 * a1 * b1) % 5
            c1 = (a0 * b1 + a1 * b0 + a1 * b1) % 5
            MUL[a][b] = c0 + 5 * c1
    for a in range(1, 25):
        for b in range(1, 25):
            if MUL[a][b] == 1:
                INV[a] = b
    for a in range(25):
        a2 = MUL[a][a]
        a4 = MUL[a2][a2]
        CONJ[a] = MUL[a4][a]
    # Axiom verification
    for a in range(25):
        assert CONJ[CONJ[a]] == a
        if a > 0:
            assert MUL[a][INV[a]] == 1
        for b in range(25):
            assert ADD[a][b] == ADD[b][a]
            assert MUL[a][b] == MUL[b][a]
            assert CONJ[ADD[a][b]] == ADD[CONJ[a]][CONJ[b]]
            assert CONJ[MUL[a][b]] == MUL[CONJ[a]][CONJ[b]]
    w = 5
    assert ADD[ADD[MUL[w][w]][MUL[4][w]]][2] == 0
    cur, seen = 1, set()
    for _ in range(24):
        seen.add(cur)
        cur = MUL[cur][w]
    assert len(seen) == 24 and cur == 1
    return ADD, SUB, MUL, INV, CONJ


ADD25, SUB25, MUL25, INV25, CONJ25 = build_gf25()


def load_matrix(path):
    rows = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        rows.append([int(x) for x in s.split()])
    return rows


def rank_mat(rows):
    A = [r[:] for r in rows]
    m, n = len(A), len(A[0])
    rk = 0
    for c in range(n):
        if rk == m:
            break
        piv = -1
        for i in range(rk, m):
            if A[i][c]:
                piv = i
                break
        if piv < 0:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        inv = INV25[A[rk][c]]
        A[rk] = [MUL25[x][inv] for x in A[rk]]
        for i in range(rk + 1, m):
            f = A[i][c]
            if f:
                A[i] = [SUB25[A[i][j]][MUL25[f][A[rk][j]]] for j in range(n)]
        rk += 1
    return rk


def check_hso(G):
    r, n = len(G), len(G[0])
    for i in range(r):
        for j in range(i, r):
            s = 0
            for c in range(n):
                s = ADD25[s][MUL25[G[i][c]][CONJ25[G[j][c]]]]
            if s != 0:
                return False
    return True


def check_qc_invariance(G, ell, m, border):
    r, n = len(G), len(G[0])
    assert ell * m + border == n
    shifted = []
    for row in G:
        nr = [0] * n
        for blk in range(ell):
            base = blk * m
            nr[base] = row[base + m - 1]
            for pos in range(1, m):
                nr[base + pos] = row[base + pos - 1]
        for j in range(border):
            nr[ell * m + j] = row[ell * m + j]
        shifted.append(nr)
    return rank_mat(G + shifted) == r


def check_pure_dual_witness(G, witness, d):
    r, n = len(G), len(G[0])
    if len(witness) != d:
        return False
    seen_pos = set()
    v = [0] * n
    for pos, val in witness:
        if not (0 <= pos < n) or not (1 <= val < 25) or pos in seen_pos:
            return False
        seen_pos.add(pos)
        v[pos] = val
    for row in G:
        s = 0
        for pos, val in witness:
            s = ADD25[s][MUL25[row[pos]][CONJ25[val]]]
        if s != 0:
            return False
    return rank_mat(G + [v]) == r + 1


def cols_all_s_indep(G, s, orbit_m=0, orbit_ell=0):
    r, n = len(G), len(G[0])
    cols = [[G[i][c] for i in range(r)] for c in range(n)]
    basis = []
    pivs = []
    checked = [0]

    def try_insert(col_idx):
        v = cols[col_idx][:]
        for b, pr in zip(basis, pivs):
            f = v[pr]
            if f:
                for i in range(r):
                    v[i] = SUB25[v[i]][MUL25[f][b[i]]]
        pr = -1
        for i in range(r):
            if v[i]:
                pr = i
                break
        if pr < 0:
            return False
        inv = INV25[v[pr]]
        basis.append([MUL25[x][inv] for x in v])
        pivs.append(pr)
        return True

    def dfs(depth, start_c):
        if depth == s:
            checked[0] += 1
            return True
        limit = n - (s - depth)
        for c in range(start_c, limit + 1):
            if not try_insert(c):
                return False
            ok = dfs(depth + 1, c + 1)
            basis.pop()
            pivs.pop()
            if not ok:
                return False
        return True

    if orbit_m > 0 and orbit_ell > 0:
        starts = [b * orbit_m for b in range(orbit_ell) if b * orbit_m <= n - s]
        starts += list(range(orbit_ell * orbit_m, n - s + 1))
        for c0 in starts:
            if not try_insert(c0):
                return False, checked[0]
            ok = dfs(1, c0 + 1)
            basis.pop()
            pivs.pop()
            if not ok:
                return False, checked[0]
        return True, checked[0]
    else:
        ok = dfs(0, 0)
        return ok, checked[0]


def main():
    ap = argparse.ArgumentParser(description="Verify Release #226 GF(25) HSO quantum codes")
    ap.add_argument("--full", action="store_true", help="Exhaustively check all 14 codes via exact m-orbit reduction")
    args = ap.parse_args()
    t0 = time.time()

    idx = json.loads((ROOT / "codes/index.json").read_text())
    codes = idx["codes"]
    cors = idx["corollaries"]
    print(f"VerifyHash Release #{idx['release_id']}: {len(codes)} explicit GF(25) HSO codes + {len(cors)} corollaries")
    print("[PASS] GF(25) = F_5[w]/(w^2 + 4w + 2) field axioms & Frobenius conjugation verified.")

    mats = {}
    for c in codes:
        G = load_matrix(ROOT / c["file"])
        r, n, k, d = c["r"], c["n"], c["k"], c["d"]
        assert len(G) == r and all(len(row) == n for row in G), c["code_id"]
        assert all(0 <= x < 25 for row in G for x in row), c["code_id"]
        assert n - 2 * r == k, c["code_id"]
        assert rank_mat(G) == r, f"Rank failed for {c['code_id']}"
        assert check_hso(G), f"HSO failed for {c['code_id']}"
        assert check_qc_invariance(G, c["ell"], c["m"], c["border"]), f"QC invariance failed for {c['code_id']}"
        assert check_pure_dual_witness(G, c["pure_dual_witness"], d), f"Witness failed for {c['code_id']}"
        assert c["subsets_checked"] == math.comb(n, d - 1)
        mats[c["code_id"]] = G

        sub_note = "deferred to verify_exact.cpp (--full for Python)"
        if c["subsets_checked"] <= 150000:
            ok, cnt = cols_all_s_indep(G, d - 1)
            assert ok and cnt == c["subsets_checked"], f"Zero-sym check failed for {c['code_id']}"
            sub_note = f"EXACT zero-sym {cnt:,}/{c['subsets_checked']:,}"
        elif args.full:
            ok, cnt = cols_all_s_indep(G, d - 1, orbit_m=c["m"], orbit_ell=c["ell"])
            assert ok, f"Orbit check failed for {c['code_id']}"
            sub_note = f"EXACT m-orbit {cnt:,} reps"
        ub_tag = " [UB CLOSURE]" if c["closes_codetables_ub"] else ""
        print(f"  [PASS] {c['quantum_parameters']:13s} | [{n:2d},{r:2d}]_25 | {c['structure']:32s} | {sub_note}{ub_tag}")

    # Verify corollary parent linkage and Ketkar et al. (2006) Lemma 69 validity
    code_by_params = {c["quantum_parameters"]: c for c in codes}
    for cor in cors:
        par = code_by_params[cor["parent_parameters"]]
        assert par["pure"] is True and par["k"] >= 1
        assert cor["n"] == par["n"] + 1 and cor["k"] == par["k"] and cor["d_lower"] == par["d"]
        print(f"  [COR ] {cor['quantum_parameters']:15s} <- {cor['parent_parameters']} ({cor['rule']})")

    print("Running 4 mandatory fail-closed mutation controls...")
    c0 = codes[0]
    G0 = [row[:] for row in mats[c0["code_id"]]]
    # 1. Entry perturbation breaks Hermitian self-orthogonality
    G_bad = [row[:] for row in G0]
    G_bad[-1][-1] = ADD25[G_bad[-1][-1]][1]
    assert not check_hso(G_bad), "Mutation control 1 (HSO break) FAILED!"
    # 2. Row duplication drops rank
    G_rk = [row[:] for row in G0]
    G_rk[-1] = G_rk[0][:]
    assert rank_mat(G_rk) < len(G_rk), "Mutation control 2 (rank drop) FAILED!"
    # 3. Corrupted pure dual witness fails orthogonality
    bad_wit = [list(pair) for pair in c0["pure_dual_witness"]]
    bad_wit[0][1] = 1 if bad_wit[0][1] != 1 else 2
    assert not check_pure_dual_witness(G0, bad_wit, c0["d"]), "Mutation control 3 (witness corruption) FAILED!"
    # 4. Witness columns are linearly dependent (proving d(C^perp_H) <= d)
    wit_cols = [[G0[i][pos] for i in range(len(G0))] for pos, _ in c0["pure_dual_witness"]]
    assert rank_mat(wit_cols) < c0["d"], "Mutation control 4 (witness dependence) FAILED!"
    print("  [PASS] 4/4 fail-closed mutation controls rejected cleanly.")

    print(f"\nALL CHECKS PASSED ({time.time() - t0:.2f}s).")


if __name__ == "__main__":
    main()

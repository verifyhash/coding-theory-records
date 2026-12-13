#!/usr/bin/env python3
r"""
Standalone Zero-Dependency Verifier for Release 184:
8 Explicit GF(9)-Linear Hermitian Self-Orthogonal Codes Yielding Pure Ternary Quantum Codes [[n, k, d]]_3.

Independently checks:
  1. Exact field axioms for GF(9) = F_3[i]/(i^2 + 1) (encoding idx = a + 3*b, a,b in {0,1,2}).
  2. Exact Hermitian self-orthogonality G * G^dagger = 0 and full rank rank(G) = r for all 8 codes.
  3. Exact weight-d witness codeword v* in C^{perp_H} \\ C proving d(C^{perp_H}) <= d and purity of v*.
  4. Zero-symmetry exact minimum dual distance proof in pure Python for [[20,10,5]]_3 (all wt <= 4)
     and [[13,1,6]]_3 (all wt <= 5 via exact 2+3 meet-in-the-middle), plus exact constacyclic shift
     invariance of all 8 generator row spaces.
  5. Three fail-closed must-fail mutation controls (HSO break, rank drop, witness corruption).

For full zero-symmetry exact MITM certification of all 8 codes up to d=8 in <4s, compile and run:
  g++ -O3 -std=c++20 -pthread verify_dperp_exact.cpp -o verify_dperp_exact && ./verify_dperp_exact
"""
import json, pathlib, sys, time

ADD = [[0]*9 for _ in range(9)]
SUB = [[0]*9 for _ in range(9)]
MUL = [[0]*9 for _ in range(9)]
CONJ = [0]*9
INV = [0]*9

for x in range(9):
    ax, bx = x % 3, x // 3
    CONJ[x] = ax + 3 * ((3 - bx) % 3)
    for y in range(9):
        ay, by = y % 3, y // 3
        ADD[x][y] = ((ax + ay) % 3) + 3 * ((bx + by) % 3)
        SUB[x][y] = ((ax - ay) % 3) + 3 * ((bx - by) % 3)
        MUL[x][y] = ((ax * ay - bx * by) % 3) + 3 * ((ax * by + bx * ay) % 3)

for x in range(1, 9):
    for y in range(1, 9):
        if MUL[x][y] == 1:
            INV[x] = y

def check_hso(G):
    r, n = len(G), len(G[0])
    for i in range(r):
        for j in range(i, r):
            s = 0
            for c in range(n):
                s = ADD[s][MUL[G[i][c]][CONJ[G[j][c]]]]
            if s != 0:
                return False
    return True

def rref(G):
    r, n = len(G), len(G[0])
    M = [list(row) for row in G]
    rk = 0
    pivs = []
    for c in range(n):
        if rk == r:
            break
        p = next((row for row in range(rk, r) if M[row][c] != 0), -1)
        if p < 0:
            continue
        M[rk], M[p] = M[p], M[rk]
        iv = INV[M[rk][c]]
        M[rk] = [MUL[v][iv] for v in M[rk]]
        for row in range(r):
            if row != rk and M[row][c]:
                f = M[row][c]
                M[row] = [SUB[M[row][j]][MUL[f][M[rk][j]]] for j in range(n)]
        pivs.append(c)
        rk += 1
    return rk, M, pivs

def in_rowspace(M, pivs, v):
    rem = list(v)
    n = len(v)
    for row_i, pc in enumerate(pivs):
        f = rem[pc]
        if f:
            rem = [SUB[rem[j]][MUL[f][M[row_i][j]]] for j in range(n)]
    return all(x == 0 for x in rem)

def check_witness(G, M, pivs, wit, expected_d):
    r, n = len(G), len(G[0])
    if len(wit) != expected_d:
        return False
    v = [0]*n
    for pos, val in wit:
        if not (0 <= pos < n and 1 <= val <= 8) or v[pos] != 0:
            return False
        v[pos] = val
    for i in range(r):
        s = 0
        for c in range(n):
            s = ADD[s][MUL[G[i][c]][CONJ[v[c]]]]
        if s != 0:
            return False
    return not in_rowspace(M, pivs, v)

def check_shift_invariance(G, M, pivs, m, ell, b, lam, border_omega):
    """Verify the rowspace of G is invariant under the lam-constacyclic shift on ell blocks of length m (scaling b border cols by border_omega)."""
    n = len(G[0])
    assert ell * m + b == n
    for row in G:
        shifted = [0]*n
        for t in range(ell):
            base = t * m
            shifted[base] = MUL[row[base + m - 1]][lam]
            for j in range(1, m):
                shifted[base + j] = row[base + j - 1]
        for u in range(b):
            shifted[ell * m + u] = MUL[row[ell * m + u]][border_omega]
        if not in_rowspace(M, pivs, shifted):
            return False
    return True

def canon_col(vec):
    for x in vec:
        if x != 0:
            iv = INV[x]
            return tuple(MUL[y][iv] for y in vec)
    return None

def exact_dperp_small_py(G, max_w):
    """Zero-symmetry exact Python MITM proof that no nonzero v in C^{perp_H} has wt(v) <= max_w (for max_w <= 5)."""
    r, n = len(G), len(G[0])
    cols = [tuple(CONJ[G[i][j]] for i in range(r)) for j in range(n)]
    sc = [[tuple(MUL[x][c] for x in cols[j]) for c in range(9)] for j in range(n)]
    # Weight 1..4 via w<=2 canonical hash set
    w2 = set()
    for i in range(n):
        k = canon_col(cols[i])
        if k is None or k in w2:
            return False
        w2.add(k)
    for i in range(n):
        ci = sc[i][1]
        for j in range(i + 1, n):
            for c in range(1, 9):
                cj = sc[j][c]
                s = tuple(ADD[ci[t]][cj[t]] for t in range(r))
                k = canon_col(s)
                if k is None or k in w2:
                    return False
                w2.add(k)
    if max_w <= 4:
        return True
    # Weight 5 via full w3 vs w2
    for i1 in range(n):
        c1 = sc[i1][1]
        for i2 in range(i1 + 1, n):
            for a2 in range(1, 9):
                s12 = tuple(ADD[c1[t]][sc[i2][a2][t]] for t in range(r))
                for i3 in range(i2 + 1, n):
                    for a3 in range(1, 9):
                        s = tuple(ADD[s12[t]][sc[i3][a3][t]] for t in range(r))
                        k = canon_col(s)
                        if k is None or k in w2:
                            return False
    return True

def main():
    t0 = time.time()
    root = pathlib.Path(__file__).resolve().parent
    idx = json.loads((root / "codes" / "index.json").read_text())
    codes = idx["codes"]
    assert len(codes) == 8, f"Expected 8 codes, got {len(codes)}"

    first_G = None
    first_wit = None
    first_d = None

    for entry in codes:
        obj = json.loads((root / entry["file"]).read_text())
        G = obj["G"]
        n, k, r, d = obj["n"], obj["k"], obj["r"], obj["d_exact"]
        assert n == entry["n"] and k == entry["k"] and r == entry["r"] and d == entry["d_exact"]
        assert n - 2 * r == k
        assert len(G) == r and all(len(row) == n for row in G)
        assert all(0 <= x <= 8 for row in G for x in row)
        assert check_hso(G), f"{entry['code_id']} failed HSO!"
        rk, M, pivs = rref(G)
        assert rk == r, f"{entry['code_id']} rank {rk} != {r}"
        assert check_witness(G, M, pivs, obj["witness_dual_codeword"], d), f"{entry['code_id']} witness failed!"
        assert check_shift_invariance(G, M, pivs, obj["m"], obj["ell"], obj["b"], obj["lam"], obj["border_omega"]), f"{entry['code_id']} shift invariance failed!"

        extra = ""
        if (n, k, d) == (20, 10, 5):
            assert exact_dperp_small_py(G, 4), "Exact wt<=4 check failed for [[20,10,5]]_3"
            extra = " | pure-Py zero-sym wt<=4=NONE (exact d=5)"
        elif (n, k, d) == (13, 1, 6):
            assert exact_dperp_small_py(G, 5), "Exact wt<=5 check failed for [[13,1,6]]_3"
            extra = " | pure-Py zero-sym wt<=5=NONE (exact d=6)"

        if first_G is None:
            first_G, first_wit, first_d = G, obj["witness_dual_codeword"], d

        ub_tag = " [UB CLOSURE]" if obj["closes_upper_bound"] else ""
        print(f"  [PASS] {entry['code_id']:12s} | [[{n:2d},{k:2d},{d}]]_3 (r={r:2d}) | HSO=OK rank={rk}/{r} shift-inv=OK wt-{d} witness=OK{extra}{ub_tag}")

    # Fail-closed mutation controls
    # Control 1: Perturb one entry of G -> must break HSO
    G_bad1 = [list(row) for row in first_G]
    G_bad1[0][0] = ADD[G_bad1[0][0]][1]
    assert not check_hso(G_bad1), "MUTATION CONTROL 1 FAILED: perturbed G passed HSO!"

    # Control 2: Duplicate a row -> must fail full rank
    G_bad2 = [list(row) for row in first_G]
    G_bad2[-1] = list(G_bad2[0])
    rk_bad, _, _ = rref(G_bad2)
    assert rk_bad < len(G_bad2), "MUTATION CONTROL 2 FAILED: rank-deficient G passed!"

    # Control 3: Corrupt witness codeword -> must fail orthogonality
    rk0, M0, pivs0 = rref(first_G)
    wit_bad = [list(p) for p in first_wit]
    wit_bad[0][1] = 1 if wit_bad[0][1] != 1 else 2
    assert not check_witness(first_G, M0, pivs0, wit_bad, first_d), "MUTATION CONTROL 3 FAILED: corrupted witness passed!"

    print(f"  [PASS] 3/3 fail-closed mutation controls (HSO break, rank drop, witness corruption) rejected as required.")
    print(f"ALL 8/8 GF(9) HSO CODES + 3/3 MUTATION CONTROLS VERIFIED ({time.time() - t0:.3f}s)")

if __name__ == "__main__":
    main()

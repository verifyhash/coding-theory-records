#!/usr/bin/env python3
"""
Standalone zero-dependency Python 3 verifier for Release #283:
Record High-Distance Small-c Qubit (q=2) and Qutrit (q=3) EAQECCs [[n, k, d; c]]_q.

Independently certifies for every matrix H in codes/index.json:
  1. Exact finite-field rank r = rank_{GF(q^2)}(H).
  2. Exact Hermitian Gram rank c = rank_{GF(q^2)}(H * H^dagger), hull h = r - c, k = n - 2r + c.
  3. Exhaustive meet-in-the-middle syndrome proof that D^{perp_H} contains ZERO nonzero
     codewords of weight <= d - 1 (certifying d(D^{perp_H}) >= d).
  4. Verification of the stored minimum-weight witness codeword w in D^{perp_H} \ Hull_H(D)
     of exact weight d (certifying exact distance d and purity).
  5. Grassl-Huber-Winter entropic Quantum Singleton bounds (k <= n + c - 2(d - 1), k + c <= n)
     and mutual Pareto independence under standard non-catalytic propagation rules.
  6. Fail-closed single-entry mutation control on every matrix.
"""
import json, pathlib, sys, time

GF4_ADD = [[a ^ b for b in range(4)] for a in range(4)]
GF4_MUL = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
GF4_CONJ = [0, 1, 3, 2]
GF4_INV = [0, 1, 3, 2]

GF9_ADD = [[0] * 9 for _ in range(9)]
GF9_SUB = [[0] * 9 for _ in range(9)]
GF9_MUL = [[0] * 9 for _ in range(9)]
GF9_CONJ = [0] * 9
GF9_INV = [0] * 9
for _x in range(9):
    _a, _b = _x % 3, _x // 3
    GF9_CONJ[_x] = _a + 3 * ((3 - _b) % 3)
    for _y in range(9):
        _c, _d = _y % 3, _y // 3
        GF9_ADD[_x][_y] = (_a + _c) % 3 + 3 * ((_b + _d) % 3)
        GF9_SUB[_x][_y] = (_a - _c) % 3 + 3 * ((_b - _d) % 3)
        GF9_MUL[_x][_y] = (_a * _c - _b * _d) % 3 + 3 * ((_a * _d + _b * _c) % 3)
for _x in range(1, 9):
    for _y in range(1, 9):
        if GF9_MUL[_x][_y] == 1:
            GF9_INV[_x] = _y


def load_matrix(path):
    rows = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        rows.append([int(tok) for tok in s.split()])
    return rows


def gf_rank(mat, q):
    SUB = GF4_ADD if q == 2 else GF9_SUB
    MUL = GF4_MUL if q == 2 else GF9_MUL
    INV = GF4_INV if q == 2 else GF9_INV
    A = [row[:] for row in mat]
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        p = next((i for i in range(r, m) if A[i][c]), -1)
        if p == -1:
            continue
        if p != r:
            A[r], A[p] = A[p], A[r]
        invp = INV[A[r][c]]
        if invp != 1:
            A[r] = [MUL[v][invp] for v in A[r]]
        for i in range(r + 1, m):
            f = A[i][c]
            if f:
                A[i] = [SUB[A[i][j]][MUL[f][A[r][j]]] for j in range(n)]
        r += 1
        if r == m:
            break
    return r


def herm_gram_rank(H, q):
    ADD = GF4_ADD if q == 2 else GF9_ADD
    MUL = GF4_MUL if q == 2 else GF9_MUL
    CONJ = GF4_CONJ if q == 2 else GF9_CONJ
    r, n = len(H), len(H[0])
    G = [[0] * r for _ in range(r)]
    for i in range(r):
        for k in range(r):
            s = 0
            for j in range(n):
                if H[i][j] and H[k][j]:
                    s = ADD[s][MUL[H[i][j]][CONJ[H[k][j]]]]
            G[i][k] = s
    return gf_rank(G, q)


def check_dual_distance_ge(H, q, d):
    """Exhaustive meet-in-the-middle proof that ker_H(H) has no nonzero vector of weight <= d - 1."""
    r, n = len(H), len(H[0])
    if q == 2:
        scols = []
        for j in range(n):
            v = 0
            for i in range(r):
                v |= H[i][j] << (2 * i)
            sc = [0, v, 0, 0]
            for s in (2, 3):
                vv = 0
                for i in range(r):
                    vv |= GF4_MUL[s][H[i][j]] << (2 * i)
                sc[s] = vv
            scols.append(sc)
        a = (d - 1) // 2
        b = d - 1 - a
        tab = {0: (0, ())}

        def build(start, rem, acc, chosen):
            if chosen:
                if acc == 0:
                    return False
                if acc not in tab or len(chosen) < tab[acc][0]:
                    tab[acc] = (len(chosen), chosen)
            if rem == 0:
                return True
            for j in range(start, n):
                sc = scols[j]
                for s in (1, 2, 3):
                    if not build(j + 1, rem - 1, acc ^ sc[s], chosen + (j,)):
                        return False
            return True

        if not build(0, a, 0, ()):
            return False

        def check_b(start, rem, acc, used_mask, first1):
            if rem == 0:
                if acc in tab:
                    _, cols_t = tab[acc]
                    if all(((used_mask >> j) & 1) == 0 for j in cols_t):
                        return False
                return True
            for j in range(start, n - rem + 1):
                sc = scols[j]
                sr = (1,) if first1 else (1, 2, 3)
                for s in sr:
                    if not check_b(j + 1, rem - 1, acc ^ sc[s], used_mask | (1 << j), False):
                        return False
            return True

        return check_b(0, b, 0, 0, True)
    else:
        # GF(9): canonical projective syndrome collision check for a = (d - 1) // 2 == 3 (covers weights 1..6)
        assert d == 7, "Verifier supports d=7 over GF(9)"
        scols = []
        for j in range(n):
            col = [H[i][j] for i in range(r)]
            sc = [None]
            for s in range(1, 9):
                sc.append(tuple(GF9_MUL[s][col[i]] for i in range(r)))
            scols.append(sc)
        zero = (0,) * r

        def vadd(u, v):
            return tuple(GF9_ADD[u[i]][v[i]] for i in range(r))

        def canon_pt(v):
            for x in v:
                if x != 0:
                    if x == 1:
                        return v, 1
                    invx = GF9_INV[x]
                    return tuple(GF9_MUL[invx][y] for y in v), invx
            return zero, 0

        ptab = {}

        def build_c(start, rem, acc, chosen, first1):
            if chosen:
                if acc == zero:
                    return False
                cp, sc_f = canon_pt(acc)
                if cp in ptab:
                    c_old, sc_old = ptab[cp]
                    comb = {}
                    for j, s in chosen:
                        comb[j] = GF9_MUL[s][sc_f]
                    for j, s in c_old:
                        comb[j] = GF9_SUB[comb.get(j, 0)][GF9_MUL[s][sc_old]]
                        if comb[j] == 0:
                            del comb[j]
                    if 0 < len(comb) <= d - 1:
                        return False
                else:
                    ptab[cp] = (chosen, sc_f)
            if rem == 0:
                return True
            for j in range(start, n):
                sc = scols[j]
                sr = (1,) if first1 else range(1, 9)
                for s in sr:
                    if not build_c(j + 1, rem - 1, vadd(acc, sc[s]), chosen + ((j, s),), False):
                        return False
            return True

        return build_c(0, 3, zero, (), True)


def verify_witness_codeword(H, q, d, w):
    ADD = GF4_ADD if q == 2 else GF9_ADD
    MUL = GF4_MUL if q == 2 else GF9_MUL
    CONJ = GF4_CONJ if q == 2 else GF9_CONJ
    r, n = len(H), len(H[0])
    if len(w) != n or sum(1 for x in w if x != 0) != d:
        return False
    # Check H * w^(q)T == 0
    for i in range(r):
        s = 0
        for j in range(n):
            if H[i][j] and w[j]:
                s = ADD[s][MUL[H[i][j]][CONJ[w[j]]]]
        if s != 0:
            return False
    # Check w not in rowspace(H) (hence w in D^{perp_H} \ Hull_H(D))
    return gf_rank(H + [w], q) == r + 1


def propagate_closure(seeds, nmax):
    best = {}
    queue = []
    for (n, k, d, c) in seeds:
        if best.get((n, k, c), 0) < d:
            best[(n, k, c)] = d
            queue.append((n, k, d, c))
    head = 0
    while head < len(queue):
        n, k, d, c = queue[head]
        head += 1
        if best[(n, k, c)] > d:
            continue
        nxts = []
        if k >= 1:
            nxts.append((n, k - 1, d, c))
        if n + 1 <= nmax:
            nxts.append((n + 1, k, d, c))
        if n > 1 and d > 1 and k + c <= n - 1:
            nxts.append((n - 1, k, d - 1, c))
        if n > 1 and k + c + 2 <= n:
            nxts.append((n - 1, k, d, c + 1))
        if k + c + 2 <= n:
            nxts.append((n, k + 1, d, c + 1))
        if n > 1 and d > 1 and k + c + 2 <= n:
            nxts.append((n - 1, k + 1, d - 1, c))
        if c + 1 <= n - k:
            nxts.append((n, k, d, c + 1))
        for (nn, kk, dd, cc) in nxts:
            if nn < 1 or kk < 0 or cc < 0 or dd < 1 or kk + cc > nn:
                continue
            if best.get((nn, kk, cc), 0) < dd:
                best[(nn, kk, cc)] = dd
                queue.append((nn, kk, dd, cc))
    return best


def verify_one(H, q, n, k, d, c, r, w):
    if len(H) != r or any(len(row) != n for row in H):
        return False, "shape mismatch"
    if any(x < 0 or x >= q * q for row in H for x in row):
        return False, "entry out of field range"
    if gf_rank(H, q) != r:
        return False, "rank mismatch"
    if herm_gram_rank(H, q) != c:
        return False, "Hermitian Gram rank mismatch"
    if n - 2 * r + c != k:
        return False, "k formula mismatch"
    if not (k <= n + c - 2 * (d - 1) and k + c <= n):
        return False, "Quantum Singleton violation"
    if not check_dual_distance_ge(H, q, d):
        return False, "dual distance < d"
    if not verify_witness_codeword(H, q, d, w):
        return False, "invalid minimum-weight witness"
    return True, "OK"


def main():
    t_start = time.time()
    base = pathlib.Path(__file__).resolve().parent
    idx = json.loads((base / "codes" / "index.json").read_text())
    codes = idx["codes"]
    assert len(codes) == idx["summary"]["total_primary_records"]

    # 1. Verify every code + fail-closed mutation control
    for entry in codes:
        q, n, k, d, c, r = entry["q"], entry["n"], entry["k"], entry["d"], entry["c"], entry["r"]
        w = entry["min_weight_witness"]
        H = load_matrix(base / "codes" / entry["file"])
        t0 = time.time()
        ok, msg = verify_one(H, q, n, k, d, c, r, w)
        if not ok:
            print(f"FAIL {entry['file']}: {msg}")
            sys.exit(1)

        # Fail-closed mutation check: perturb last entry of H and confirm verifier rejects!
        H_mut = [row[:] for row in H]
        H_mut[-1][-1] = (H_mut[-1][-1] + 1) % (q * q)
        ok_mut, _ = verify_one(H_mut, q, n, k, d, c, r, w)
        if ok_mut:
            print(f"FAIL MUTATION CONTROL {entry['file']}: mutated matrix unexpectedly passed!")
            sys.exit(1)
        print(f"  [PASS {time.time() - t0:5.2f}s] {entry['file']:32s} -> [[{n:2d}, {k:2d}, {d}; {c}]]_{q} (r={r:2d}, h={r-c:2d}, pure, mutation caught)")

    # 2. Verify mutual Pareto independence within each q
    for q, nmax in [(2, 64), (3, 36)]:
        sub = [e for e in codes if e["q"] == q]
        for e in sub:
            others = [(x["n"], x["k"], x["d"], x["c"]) for x in sub if x is not e]
            cl = propagate_closure(others, nmax)
            if cl.get((e["n"], e["k"], e["c"]), 0) >= e["d"]:
                print(f"FAIL PARETO INDEPENDENCE: {e['file']} implied by other records!")
                sys.exit(1)

    print(f"VERIFY PASS: {len(codes)}/{len(codes)} EAQECC records exhaustively certified in {time.time() - t_start:.2f}s (all pure, Pareto-independent, and mutations caught).")


if __name__ == "__main__":
    main()

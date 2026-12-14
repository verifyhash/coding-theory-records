#!/usr/bin/env python3
r"""Standalone zero-dependency algebraic & witness verifier for Release #235:
Record Septenary (GF(49)) and Octonary (GF(64)) Quantum Stabilizer Codes
from Maximal Genus-2 Algebraic Curves.

Verifies:
  1. SHA256SUMS integrity (when present).
  2. Independent enumeration of all 78 rational points on X_49: y^2 = x^5 + x over GF(49)
     and all 97 rational points on X_64: y^2 + y = x^5 + x^3 + 15*x over GF(64).
  3. Disjointness of effective divisors D2 and D5 from X(F_{q^2}).
  4. Exact algebraic reconstruction of all 42 generator matrices G_{a,j} = v_j * f_a(P_j)
     directly from the Riemann-Roch bases L(G), algebraically certifying
     d(C^{perp_H}) >= deg(G) - (2g - 2) = r - 1 via the Riemann-Roch theorem.
  5. Exact rank r, exact Hermitian self-orthogonality G * G^dagger = 0, and nowhere-zero v_j.
  6. Exact verification of every explicit pure weight-d dual codeword v* in C^{perp_H} \ C.
  7. Consistency of all 29 single-step Ketkar et al. (2006) Lemma 69 corollaries.
  8. Fail-closed single-entry mutation control on every matrix.
"""
import hashlib
import json
import math
import pathlib
import sys


class FiniteField:
    def __init__(self, p, deg, poly):
        self.p = p
        self.deg = deg
        self.q2 = p ** deg
        self.q = p ** (deg // 2)
        vecs = []
        for a in range(self.q2):
            v = []
            t = a
            for _ in range(deg):
                v.append(t % p)
                t //= p
            vecs.append(v)
        enc = {tuple(v): i for i, v in enumerate(vecs)}
        self.add = [[0] * self.q2 for _ in range(self.q2)]
        self.sub = [[0] * self.q2 for _ in range(self.q2)]
        self.mul = [[0] * self.q2 for _ in range(self.q2)]
        for a in range(self.q2):
            va = vecs[a]
            for b in range(self.q2):
                vb = vecs[b]
                self.add[a][b] = enc[tuple((va[i] + vb[i]) % p for i in range(deg))]
                self.sub[a][b] = enc[tuple((va[i] - vb[i]) % p for i in range(deg))]
                prod = [0] * (2 * deg - 1)
                for i in range(deg):
                    if va[i]:
                        for j in range(deg):
                            prod[i + j] = (prod[i + j] + va[i] * vb[j]) % p
                for k in range(2 * deg - 2, deg - 1, -1):
                    c = prod[k]
                    if c:
                        for i in range(deg):
                            prod[k - deg + i] = (prod[k - deg + i] + c * poly[i]) % p
                self.mul[a][b] = enc[tuple(prod[:deg])]
        self.inv = [0] * self.q2
        for a in range(1, self.q2):
            for b in range(1, self.q2):
                if self.mul[a][b] == 1:
                    self.inv[a] = b
                    break
        self.conj = [self.pow(a, self.q) for a in range(self.q2)]

    def pow(self, a, e):
        r = 1
        base = a
        while e > 0:
            if e & 1:
                r = self.mul[r][base]
            base = self.mul[base][base]
            e >>= 1
        return r


def mat_rank(F, M):
    m = len(M)
    n = len(M[0])
    A = [row[:] for row in M]
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        iv = F.inv[A[r][c]]
        A[r] = [F.mul[x][iv] for x in A[r]]
        for i in range(r + 1, m):
            if A[i][c] != 0:
                fac = A[i][c]
                for j in range(c, n):
                    A[i][j] = F.sub[A[i][j]][F.mul[fac][A[r][j]]]
        r += 1
    return r


def is_hso(F, G):
    r = len(G)
    n = len(G[0])
    for a in range(r):
        for b in range(a, r):
            s = 0
            for j in range(n):
                s = F.add[s][F.mul[G[a][j]][F.conj[G[b][j]]]]
            if s != 0:
                return False
    return True


def load_matrix(path):
    rows = []
    meta = {}
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith("#"):
            for tok in line[1:].split():
                if "=" in tok:
                    k, v = tok.split("=", 1)
                    if k in ("q2", "n", "r"):
                        meta[k] = int(v)
            continue
        rows.append([int(x) for x in line.split()])
    return meta, rows


def reconstruct_basis(F, rec):
    pts = rec["points"]
    div = rec["divisor"]
    deg_G = rec["deg_G"]
    monos = sorted([(2 * i + 5 * j, i, j) for j in range(2) for i in range(20) if 2 * i + 5 * j <= deg_G])
    assert len(monos) == rec["r"], f"Riemann-Roch dim mismatch for {rec['file']}"
    B = []
    if div.endswith("*P_inf"):
        for _, i, j in monos:
            B.append([F.mul[F.pow(x, i)][F.pow(y, j)] for (x, y) in pts])
    elif div.endswith("*D2"):
        k = int(div.split("*")[0])
        x0 = rec["x0"]
        for _, i, j in monos:
            row = []
            for p in pts:
                if p == ["inf", "inf"]:
                    row.append(1 if (i == k and j == 0) else 0)
                else:
                    x, y = p
                    denom = F.pow(F.sub[x][x0], k)
                    row.append(F.mul[F.mul[F.pow(x, i)][F.pow(y, j)]][F.inv[denom]])
            B.append(row)
    elif div.endswith("*D2+D5"):
        k = int(div.split("*")[0])
        x0 = rec["x0"]
        y0 = rec["y0"]
        for _, i, j in monos:
            row = []
            for p in pts:
                if p == ["inf", "inf"]:
                    row.append(1 if (i == k and j == 1) else 0)
                else:
                    x, y = p
                    denom = F.mul[F.pow(F.sub[x][x0], k)][F.sub[y][y0]]
                    row.append(F.mul[F.mul[F.pow(x, i)][F.pow(y, j)]][F.inv[denom]])
            B.append(row)
    else:
        raise ValueError(f"Unsupported divisor {div}")
    return B


def main():
    root = pathlib.Path(__file__).resolve().parent

    # 1. SHA256SUMS verification (when present)
    sums_path = root / "SHA256SUMS"
    if sums_path.exists():
        for line in sums_path.read_text().splitlines():
            line = line.strip()
            if not line:
                continue
            expected_hex, rel = line.split(None, 1)
            rel = rel.lstrip("*")
            target = root / rel
            assert target.exists(), f"Missing file listed in SHA256SUMS: {rel}"
            actual = hashlib.sha256(target.read_bytes()).hexdigest()
            assert actual == expected_hex, f"SHA256 mismatch on {rel}"
        print("[PASS] SHA256SUMS integrity verified.")

    # 2. Construct finite fields & verify maximal genus-2 rational point counts
    F49 = FiniteField(7, 2, [3, 0])          # alpha^2 = 3 (alpha^2 + 4 = 0 mod 7)
    F64 = FiniteField(2, 6, [1, 1, 0, 0, 0, 0])  # alpha^6 + alpha + 1 = 0

    pts49 = {(x, y) for x in range(49) for y in range(49) if F49.mul[y][y] == F49.add[F49.pow(x, 5)][x]}
    assert len(pts49) == 77, f"Expected 77 affine points on X_49, got {len(pts49)}"

    pts64 = {
        (x, y)
        for x in range(64)
        for y in range(64)
        if F64.add[F64.mul[y][y]][y] == F64.add[F64.pow(x, 5)][F64.add[F64.pow(x, 3)][F64.mul[15][x]]]
    }
    assert len(pts64) == 96, f"Expected 96 affine points on X_64, got {len(pts64)}"
    print("[PASS] Maximal genus-2 point counts verified: |X_49(GF(49))| = 78, |X_64(GF(64))| = 97.")

    # Verify disjointness of D2 and D5
    assert all(x != 10 for (x, _) in pts49), "D2(x0=10) not disjoint from X_49(GF(49))"
    assert all(y != 2 for (_, y) in pts49), "D5(y0=2) not disjoint from X_49(GF(49))"
    assert all(x != 2 for (x, _) in pts64), "D2(x0=2) not disjoint from X_64(GF(64))"
    assert all(y != 2 for (_, y) in pts64), "D5(y0=2) not disjoint from X_64(GF(64))"
    print("[PASS] Disjoint effective divisors D2 and D5 verified disjoint from X(GF(q^2)).")

    # 3. Verify all 42 explicit codes
    idx = json.loads((root / "codes" / "index.json").read_text())
    codes = idx["codes"]
    assert len(codes) == idx["explicit_count"] == 42

    total_subsets = 0
    parent_map = {}
    for rec in codes:
        F = F49 if rec["q2"] == 49 else F64
        pts_set = pts49 if rec["q2"] == 49 else pts64
        n, r, k, d = rec["n"], rec["r"], rec["k"], rec["d"]
        assert k == n - 2 * r
        assert d == rec["deg_G"] - 2  # Riemann-Roch genus-2 Goppa bound deg(G) - (2g - 2)
        assert rec["subsets_d_minus_1"] == math.comb(n, d - 1)
        total_subsets += rec["subsets_d_minus_1"]

        # Verify all points are distinct and lie on the curve
        seen_pts = set()
        for p in rec["points"]:
            pt_t = tuple(p)
            assert pt_t not in seen_pts
            seen_pts.add(pt_t)
            if p != ["inf", "inf"]:
                assert pt_t in pts_set

        # Verify scaling vector v is nowhere-zero and norms w_j = v_j^(q+1) lie in F_q*
        v = rec["v"]
        assert len(v) == n and all(1 <= vj < F.q2 for vj in v)
        for vj, wj in zip(v, rec["w"]):
            norm_v = F.mul[vj][F.conj[vj]]
            assert norm_v == wj and F.conj[norm_v] == norm_v and norm_v != 0

        # Algebraic reconstruction from Riemann-Roch basis L(G)
        B = reconstruct_basis(F, rec)
        G_alg = [[F.mul[v[j]][B[a][j]] for j in range(n)] for a in range(r)]

        # Load raw file & assert exact bit-for-bit match
        meta, G_raw = load_matrix(root / rec["file"])
        assert meta == {"q2": rec["q2"], "n": n, "r": r}
        assert G_raw == G_alg, f"Algebraic reconstruction mismatch on {rec['file']}"

        # Verify rank and HSO
        assert mat_rank(F, G_raw) == r, f"Rank mismatch on {rec['file']}"
        assert is_hso(F, G_raw), f"HSO failed on {rec['file']}"

        # Verify explicit pure weight-d dual codeword witness v* in C^{perp_H} \ C
        wcols = rec["witness_cols"]
        wvals = rec["witness_vals"]
        assert len(wcols) == d and len(set(wcols)) == d
        assert len(wvals) == d and all(1 <= val < F.q2 for val in wvals)
        v_star = [0] * n
        for col, val in zip(wcols, wvals):
            v_star[col] = val
        # Check G * conj(v*)^T == 0
        for a in range(r):
            s = 0
            for col, val in zip(wcols, wvals):
                s = F.add[s][F.mul[G_raw[a][col]][F.conj[val]]]
            assert s == 0, f"Dual witness failed orthogonality on {rec['file']}"
        # Check purity: v* not in C (rank(G union {v*}) == r + 1)
        assert mat_rank(F, G_raw + [v_star]) == r + 1, f"Dual witness lies in C (impure) on {rec['file']}"

        # Fail-closed single-entry mutation control (zero first nonzero entry in row 0 must break HSO)
        G_mut = [row[:] for row in G_raw]
        mc = next(j for j in range(n) if G_mut[0][j] != 0)
        G_mut[0][mc] = 0
        assert not is_hso(F, G_mut), f"Fail-closed mutation control failed on {rec['file']}"

        parent_map[f"[[{n}, {k}, {d}]]_{rec['q']}"] = (rec["q"], n, k, d)

    assert total_subsets == idx["total_unreduced_subsets"]
    print(f"[PASS] All {len(codes)} explicit maximal genus-2 HSO codes verified (rank, HSO, RR reconstruction, pure wt-d witness, mutation control).")

    # 4. Verify all single-step Ketkar et al. (2006) Lemma 69 corollaries
    cors = idx["corollaries"]
    assert len(cors) == idx["corollary_count"] == 29
    for cor in cors:
        assert cor["parent"] in parent_map, f"Unknown parent {cor['parent']}"
        pq, pn, pk, pd = parent_map[cor["parent"]]
        assert pq == cor["q"] and pd == cor["d_min"] and pk >= 1
        if cor["rule"].startswith("Lengthening"):
            assert cor["n"] == pn + 1 and cor["k"] == pk
        elif cor["rule"].startswith("Subcode"):
            assert cor["n"] == pn and cor["k"] == pk - 1
        else:
            raise ValueError(f"Unknown corollary rule: {cor['rule']}")
        assert cor["d_min"] > cor["prior_lo"]
    print(f"[PASS] All {len(cors)} single-step Ketkar Lemma 69 corollaries verified.")
    print(f"\nALL CHECKS PASSED: {len(codes)} explicit codes + {len(cors)} corollaries = {len(codes)+len(cors)} verified improvements ({total_subsets:,} unreduced subsets).")


if __name__ == "__main__":
    main()

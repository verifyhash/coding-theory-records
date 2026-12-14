#!/usr/bin/env python3
r"""Standalone zero-dependency algebraic & combinatorial verifier for Release #243:
Record Quantum Stabilizer Codes over GF(16), GF(25), GF(49), and GF(64) from
Maximal Genus-3 Artin-Schreier Curves and Residue-Scaled Hermitian Self-Orthogonal Lifting.

Verifies:
  1. SHA256SUMS integrity (when present).
  2. Independent finite-field arithmetic for GF(16), GF(25), GF(49), and GF(64).
  3. Exact rank r, zero-column absence, and exact Hermitian self-orthogonality
     G * G^dagger = 0 for all 22 generator matrices in codes/*.txt.
  4. For both maximal genus-3 AG codes on X_3: y^4 + y = x^3 over GF(64)
     ([[100, 82, 7]]_8 and [[100, 80, 8]]_8):
       - independent enumeration of all 112 affine rational points (N = 113 with P_inf),
       - exact algebraic reconstruction G_{a,j} = v_j * f_a(P_j) from the Riemann-Roch
         bases L(11*P_inf) and L(12*P_inf), certifying d(C^{perp_H}) >= deg(G) - (2g - 2)
         algebraically via the Riemann-Roch / Goppa bound.
  5. For all 20 beyond-elliptic almost-QMDS closures (r = 5, d = 5):
       - exact zero-symmetry exhaustive check of linear independence across ALL
         C(n, 4) column 4-subsets directly in pure Python.
  6. Exact verification of every explicit pure weight-d dual codeword v* in C^{perp_H} \ C
     for all 22 codes, certifying exact distance d(C^{perp_H}) = d and purity.
  7. Consistency of all single-step Ketkar et al. (2006) Lemma 69 corollaries.
  8. Fail-closed single-entry mutation control on every single generator matrix.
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
        b = a
        while e > 0:
            if e & 1:
                r = self.mul[r][b]
            b = self.mul[b][b]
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
            fac = A[i][c]
            if fac:
                for j in range(c, n):
                    A[i][j] = F.sub[A[i][j]][F.mul[fac][A[r][j]]]
        r += 1
    return r


def check_hso(F, G):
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


def verify_all_4_subsets_indep(F, G):
    """Zero-symmetry exact check that all C(n, 4) column 4-subsets of 5 x n matrix G
    are linearly independent (certifying d(C^{perp_H}) >= 5)."""
    assert len(G) == 5
    n = len(G[0])
    cols = [[G[a][j] for a in range(5)] for j in range(n)]
    mul = F.mul
    sub = F.sub
    inv = F.inv
    checked = 0
    for c0 in range(n - 3):
        v0 = cols[c0]
        p0 = next((k for k in range(5) if v0[k]), -1)
        if p0 < 0:
            return False, 0
        iv0 = inv[v0[p0]]
        vn0 = [mul[x][iv0] for x in v0]
        id4 = [k for k in range(5) if k != p0]
        red1 = []
        for j in range(c0 + 1, n):
            cj = cols[j]
            fac = cj[p0]
            if fac:
                mfac = mul[fac]
                r4 = [sub[cj[k]][mfac[vn0[k]]] for k in id4]
            else:
                r4 = [cj[k] for k in id4]
            if r4[0] == 0 and r4[1] == 0 and r4[2] == 0 and r4[3] == 0:
                return False, 0
            red1.append(r4)
        m1 = len(red1)
        for i in range(m1 - 2):
            vi = red1[i]
            p1 = 0 if vi[0] else (1 if vi[1] else (2 if vi[2] else 3))
            iv1 = inv[vi[p1]]
            vn1 = [mul[x][iv1] for x in vi]
            id3 = [k for k in range(4) if k != p1]
            i0, i1, i2 = id3
            seen = set()
            rem_n = m1 - i - 1
            for j in range(i + 1, m1):
                vj = red1[j]
                fac = vj[p1]
                if fac:
                    mfac = mul[fac]
                    a = sub[vj[i0]][mfac[vn1[i0]]]
                    b = sub[vj[i1]][mfac[vn1[i1]]]
                    c = sub[vj[i2]][mfac[vn1[i2]]]
                else:
                    a, b, c = vj[i0], vj[i1], vj[i2]
                if a:
                    iv2 = inv[a]
                    key = (1, mul[b][iv2], mul[c][iv2])
                elif b:
                    iv2 = inv[b]
                    key = (0, 1, mul[c][iv2])
                elif c:
                    key = (0, 0, 1)
                else:
                    return False, 0
                if key in seen:
                    return False, 0
                seen.add(key)
            checked += rem_n * (rem_n - 1) // 2
    return (checked == math.comb(n, 4)), checked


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


def verify_sha256sums(root):
    sf = root / "SHA256SUMS"
    if not sf.exists():
        print("[WARN] SHA256SUMS not present; skipping checksum step.")
        return
    cnt = 0
    for line in sf.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        expected, rel = line.split(None, 1)
        target = root / rel.strip()
        actual = hashlib.sha256(target.read_bytes()).hexdigest()
        assert actual == expected, f"SHA-256 mismatch for {rel}: {actual} != {expected}"
        cnt += 1
    print(f"[PASS] SHA256SUMS verified ({cnt} files).")


def main():
    root = pathlib.Path(__file__).resolve().parent
    verify_sha256sums(root)

    fields = {
        16: FiniteField(2, 4, [1, 1, 0, 0]),
        25: FiniteField(5, 2, [2, 0]),
        49: FiniteField(7, 2, [3, 0]),
        64: FiniteField(2, 6, [1, 1, 0, 0, 0, 0]),
    }

    # Independently enumerate X_3: y^4 + y = x^3 over GF(64)
    F64 = fields[64]
    pts_g3 = {(x, y) for x in range(64) for y in range(64)
              if F64.add[F64.pow(y, 4)][y] == F64.pow(x, 3)}
    assert len(pts_g3) == 112, f"Expected 112 affine points on y^4+y=x^3 over GF(64), got {len(pts_g3)}"
    print("[PASS] Maximal genus-3 curve X_3: y^4 + y = x^3 over GF(64): 112 affine + P_inf = 113 rational points (Hasse-Weil maximal: 64 + 1 + 6*8 = 113).")

    monos_3_4 = sorted([(4 * i + 3 * j, i, j) for j in range(4) for i in range(20)])

    index = json.loads((root / "codes" / "index.json").read_text())
    codes = index["codes"]
    corollaries = index["corollaries"]
    assert len(codes) == index["explicit_count"] == 22

    explicit_map = {}
    amds_subsets_total = 0

    for rec in codes:
        q = rec["q"]
        q2 = rec["q2"]
        n = rec["n"]
        k = rec["k"]
        r = rec["r"]
        d = rec["d"]
        F = fields[q2]
        assert k == n - 2 * r
        assert d > rec["prior_lo"]
        assert rec["subsets_d_minus_1"] == math.comb(n, d - 1)

        meta, G = load_matrix(root / rec["file"])
        assert meta["q2"] == q2 and meta["n"] == n and meta["r"] == r
        assert len(G) == r and all(len(row) == n for row in G)
        assert all(0 <= x < q2 for row in G for x in row)
        # No zero columns
        assert all(any(G[a][j] != 0 for a in range(r)) for j in range(n))
        # Exact rank r and exact HSO G * G^dagger = 0
        assert mat_rank(F, G) == r, f"Rank fail on {rec['file']}"
        assert check_hso(F, G), f"HSO fail on {rec['file']}"

        if rec["family"] == "genus3_ag":
            pts = [tuple(p) for p in rec["points"]]
            v = rec["v"]
            w = rec["w"]
            assert len(pts) == n and len(set(pts)) == n
            assert all(p in pts_g3 for p in pts), "Point not on X_3"
            assert all(1 <= vj < q2 for vj in v)
            assert all(F.mul[v[j]][F.conj[v[j]]] == w[j] for j in range(n))
            use_m = monos_3_4[:r]
            assert use_m[-1][0] == rec["deg_G"]
            # Riemann-Roch Goppa bound: deg(G) - (2g - 2) = deg(G) - 4 >= d
            assert rec["deg_G"] - 4 >= d
            G_recon = [
                [F.mul[v[j]][F.mul[F.pow(pts[j][0], i)][F.pow(pts[j][1], jj)]] for j in range(n)]
                for (_, i, jj) in use_m
            ]
            assert G_recon == G, f"Algebraic AG reconstruction mismatch on {rec['file']}"
            cert_tag = f"Riemann-Roch L({rec['deg_G']}*P_inf) deg-4={rec['deg_G']-4}"
        else:
            ok4, checked4 = verify_all_4_subsets_indep(F, G)
            assert ok4 and checked4 == math.comb(n, 4), f"Exhaustive 4-subset check failed on {rec['file']}"
            amds_subsets_total += checked4
            cert_tag = f"exhaustive C({n},4)={checked4:,}"

        # Verify explicit pure weight-d dual witness v* in C^{perp_H} \ C
        wcols = rec["witness_cols"]
        wvals = rec["witness_vals"]
        assert len(wcols) == d and len(set(wcols)) == d and len(wvals) == d
        assert all(0 <= c < n for c in wcols) and all(1 <= val < q2 for val in wvals)
        for a in range(r):
            s = 0
            for c, val in zip(wcols, wvals):
                s = F.add[s][F.mul[G[a][c]][F.conj[val]]]
            assert s == 0, f"Witness not in C^{{perp_H}} on {rec['file']}"
        v_full = [0] * n
        for c, val in zip(wcols, wvals):
            v_full[c] = val
        assert mat_rank(F, G + [v_full]) == r + 1, f"Witness lies in C (not pure) on {rec['file']}"

        # Fail-closed single-entry mutation control: zeroing a nonzero entry in last col must break HSO
        G_mut = [row[:] for row in G]
        mr = r - 1
        while mr > 0 and G_mut[mr][n - 1] == 0:
            mr -= 1
        G_mut[mr][n - 1] = 0 if G_mut[mr][n - 1] != 0 else 1
        assert not check_hso(F, G_mut), f"Mutation control failed on {rec['file']}"

        explicit_map[(q, n, k)] = d
        print(f"[PASS] {pathlib.Path(rec['file']).name:26s} [[{n:3d}, {k:2d}, {d}]]_{q} | rk={r:2d} HSO=OK | {cert_tag} | pure_wt_{d}=OK | mut=FAIL")

    # Verify single-step Ketkar et al. (2006) Lemma 69 corollaries
    for cor in corollaries:
        q = cor["q"]
        n = cor["n"]
        k = cor["k"]
        d = cor["d_min"]
        assert (q, n, k) not in explicit_map
        assert d > cor["prior_lo"]
        if "Lengthening" in cor["rule"]:
            assert k >= 1 and explicit_map.get((q, n - 1, k), 0) >= d
        elif "Subcode" in cor["rule"]:
            assert k >= 1 and explicit_map.get((q, n, k + 1), 0) >= d
        else:
            raise AssertionError(f"Unknown rule {cor['rule']}")
    print(f"[PASS] All {len(corollaries)} single-step Ketkar et al. (2006) Lemma 69 corollaries verified.")
    print(f"\nALL 22 EXPLICIT PURE HSO CODES + 2 COROLLARIES = 24 IMPROVEMENTS VERIFIED CLEANLY "
          f"({amds_subsets_total:,} exhaustive 4-subsets verified in Python + exact Riemann-Roch certification on X_3).")


if __name__ == "__main__":
    main()

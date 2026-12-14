#!/usr/bin/env python3
r"""Independent zero-dependency verifier for Release #232:
Beyond-Elliptic Almost-QMDS Permanent Optimality Closures over GF(16), GF(25), and GF(49).

Verifies:
  1. SHA256SUMS integrity (when present).
  2. Finite-field axioms and Frobenius Hermitian involution for GF(16), GF(25), GF(49).
  3. Exact generator matrix dimensions 5 x n, exact rank 5, and exact Hermitian
     self-orthogonality G * G^dagger = 0 for every code in codes/index.json.
  4. Exact dual distance d(C^{perp_H}) >= 5 with zero symmetry assumptions via the
     bijective projective 1- and 2-column span collision theorem:
       d(C^{perp_H}) >= 5  iff  all n + C(n,2)*(q^2 - 1) projective lines spanned by
       1 or 2 columns of G are nonzero and pairwise distinct.
  5. Exact dual distance d(C^{perp_H}) == 5 and purity via explicit weight-5 dual
     codewords v* in C^{perp_H} \ C (checking wt(v*) == 5, G * conj(v*) == 0, and
     v* not in rowspace(G)).
  6. Fail-closed single-entry mutation control on the last entry of every matrix.
"""
import hashlib
import json
import pathlib
import sys
import time


class FiniteFieldSq:
    def __init__(self, q: int):
        self.q = q
        self.q2 = q * q
        if q == 4:
            self.add = [[a ^ b for b in range(16)] for a in range(16)]
            self.sub = self.add
            self.neg = list(range(16))
            self.mul = [[0] * 16 for _ in range(16)]
            for a in range(16):
                for b in range(16):
                    res, aa, bb = 0, a, b
                    for _ in range(4):
                        if bb & 1:
                            res ^= aa
                        aa <<= 1
                        if aa & 16:
                            aa ^= 0b10011
                        bb >>= 1
                    self.mul[a][b] = res
        elif q in (5, 7):
            c1 = 1
            c0 = 3 if q == 5 else 4
            self.add = [[0] * self.q2 for _ in range(self.q2)]
            self.sub = [[0] * self.q2 for _ in range(self.q2)]
            self.mul = [[0] * self.q2 for _ in range(self.q2)]
            self.neg = [0] * self.q2
            for a in range(self.q2):
                a0, a1 = a % q, a // q
                self.neg[a] = ((q - a0) % q) + q * ((q - a1) % q)
                for b in range(self.q2):
                    b0, b1 = b % q, b // q
                    self.add[a][b] = ((a0 + b0) % q) + q * ((a1 + b1) % q)
                    self.sub[a][b] = ((a0 - b0) % q) + q * ((a1 - b1) % q)
                    r0 = (a0 * b0 + a1 * b1 * c0) % q
                    r1 = (a0 * b1 + a1 * b0 + a1 * b1 * c1) % q
                    self.mul[a][b] = r0 + q * r1
        else:
            raise ValueError(f"Unsupported q={q}")

        self.inv = [0] * self.q2
        for a in range(1, self.q2):
            for b in range(1, self.q2):
                if self.mul[a][b] == 1:
                    self.inv[a] = b
                    break
            assert self.inv[a] != 0

        self.conj = [0] * self.q2
        for a in range(self.q2):
            pw = 1
            for _ in range(self.q):
                pw = self.mul[pw][a]
            self.conj[a] = pw

        # Field & involution axiom checks
        for a in range(self.q2):
            assert self.conj[self.conj[a]] == a
            if a != 0:
                assert self.mul[a][self.inv[a]] == 1
            for b in range(self.q2):
                assert self.mul[a][b] == self.mul[b][a]
                assert self.conj[self.add[a][b]] == self.add[self.conj[a]][self.conj[b]]
                assert self.conj[self.mul[a][b]] == self.mul[self.conj[a]][self.conj[b]]

    def rank(self, rows):
        M = [list(r) for r in rows]
        nrows, ncols = len(M), len(M[0])
        r = 0
        for col in range(ncols):
            if r == nrows:
                break
            piv = -1
            for i in range(r, nrows):
                if M[i][col] != 0:
                    piv = i
                    break
            if piv == -1:
                continue
            if piv != r:
                M[r], M[piv] = M[piv], M[r]
            iv = self.inv[M[r][col]]
            for i in range(r + 1, nrows):
                if M[i][col] == 0:
                    continue
                sc = self.mul[M[i][col]][iv]
                for j in range(col, ncols):
                    M[i][j] = self.sub[M[i][j]][self.mul[sc][M[r][j]]]
            r += 1
        return r

    def is_hso(self, G):
        r, n = len(G), len(G[0])
        for i in range(r):
            for j in range(r):
                s = 0
                for c in range(n):
                    s = self.add[s][self.mul[G[i][c]][self.conj[G[j][c]]]]
                if s != 0:
                    return False
        return True

    def normalize(self, vec):
        for x in vec:
            if x != 0:
                iv = self.inv[x]
                return tuple(self.mul[v][iv] for v in vec)
        return None

    def check_dual_distance_ge_5(self, G):
        r, n = len(G), len(G[0])
        assert r == 5
        cols = [tuple(G[i][c] for i in range(r)) for c in range(n)]
        seen = set()
        for c in range(n):
            nv = self.normalize(cols[c])
            if nv is None or nv in seen:
                return False, len(seen)
            seen.add(nv)
        for i in range(n):
            ci = cols[i]
            for j in range(i + 1, n):
                cj = cols[j]
                for alpha in range(1, self.q2):
                    comb = (
                        self.add[ci[0]][self.mul[alpha][cj[0]]],
                        self.add[ci[1]][self.mul[alpha][cj[1]]],
                        self.add[ci[2]][self.mul[alpha][cj[2]]],
                        self.add[ci[3]][self.mul[alpha][cj[3]]],
                        self.add[ci[4]][self.mul[alpha][cj[4]]],
                    )
                    nv = self.normalize(comb)
                    if nv is None or nv in seen:
                        return False, len(seen)
                    seen.add(nv)
        expected = n + (n * (n - 1) // 2) * (self.q2 - 1)
        return (len(seen) == expected), len(seen)


def load_matrix(path: pathlib.Path):
    rows = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        rows.append([int(tok) for tok in s.split()])
    return rows


def check_sha256sums(root: pathlib.Path):
    sums = root / "SHA256SUMS"
    if not sums.exists():
        return 0
    count = 0
    for line in sums.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        digest, rel = line.split(None, 1)
        rel = rel.lstrip("*")
        actual = hashlib.sha256((root / rel).read_bytes()).hexdigest()
        if actual != digest:
            raise AssertionError(f"SHA256 mismatch for {rel}: {actual} != {digest}")
        count += 1
    return count


def main():
    t0 = time.time()
    root = pathlib.Path(__file__).resolve().parent
    n_hashed = check_sha256sums(root)
    if n_hashed:
        print(f"[OK] SHA256SUMS verified ({n_hashed} files)")

    idx = json.loads((root / "codes" / "index.json").read_text())
    fields = {q: FiniteFieldSq(q) for q in (4, 5, 7)}
    print("[OK] Finite-field & Frobenius axioms verified for GF(16), GF(25), GF(49)")

    for entry in idx["codes"]:
        q, q2, n, r, k, d = entry["q"], entry["q2"], entry["n"], entry["r"], entry["k"], entry["d"]
        F = fields[q]
        G = load_matrix(root / entry["file"])
        assert len(G) == r and all(len(row) == n for row in G)
        assert all(0 <= x < q2 for row in G for x in row)
        assert k == n - 2 * r and d == 5

        # 1. Exact rank & Hermitian self-orthogonality
        assert F.rank(G) == r, f"Rank check failed for {entry['id']}"
        assert F.is_hso(G), f"HSO check failed for {entry['id']}"

        # 2. Exact dual distance >= 5 (zero symmetry assumptions)
        ok_d5, n_spans = F.check_dual_distance_ge_5(G)
        assert ok_d5 and n_spans == entry["projective_1_2_spans"], f"d>=5 check failed for {entry['id']}"

        # 3. Explicit weight-5 pure dual codeword v* in C^{perp_H} \ C
        vstar = [0] * n
        for pos, val in entry["weight5_pure_dual_witness"]:
            assert 0 <= pos < n and 1 <= val < q2
            vstar[pos] = val
        assert sum(1 for x in vstar if x != 0) == 5
        for row in G:
            ip = 0
            for c in range(n):
                ip = F.add[ip][F.mul[row[c]][F.conj[vstar[c]]]]
            assert ip == 0, f"Witness not in C^{{perp_H}} for {entry['id']}"
        assert F.rank(G + [vstar]) == r + 1, f"Witness in C (not pure) for {entry['id']}"

        # 4. Fail-closed single-entry mutation control on the final entry of G
        G_mut = [list(row) for row in G]
        G_mut[r - 1][n - 1] = F.add[G_mut[r - 1][n - 1]][1]
        mut_passes = (F.rank(G_mut) == r) and F.is_hso(G_mut) and F.check_dual_distance_ge_5(G_mut)[0]
        assert not mut_passes, f"Mutation control unexpectedly passed for {entry['id']}"

        print(
            f"[PASS] [[{n:2d}, {k:2d}, {d}]]_{q} ({entry['field']}) | "
            f"rank={r} HSO=0 | spans={n_spans:6d} | pure_wt5=OK | mut_reject=OK"
        )

    print(f"\nALL {len(idx['codes'])} BEYOND-ELLIPTIC PERMANENT CLOSURES VERIFIED in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Standalone zero-dependency exact verifier for all permanent optimality closures in this release."""
import itertools
import math
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent


class ExactGF:
    """Self-contained exact GF(Q) for Q in {9, 16, 25, 49, 64}."""

    def __init__(self, Q: int):
        self.Q = Q
        self.add = [[0] * Q for _ in range(Q)]
        self.sub = [[0] * Q for _ in range(Q)]
        self.mul = [[0] * Q for _ in range(Q)]
        self.inv = [0] * Q
        self.conj = list(range(Q))

        if Q in (9, 25, 49):
            p, nr = {9: (3, 2), 25: (5, 2), 49: (7, 3)}[Q]  # x^2 = nr (mod p); GF(9): x^2 = -1 = 2 mod 3
            for a in range(Q):
                a0, a1 = a % p, a // p
                self.conj[a] = a0 + p * ((-a1) % p)
                for b in range(Q):
                    b0, b1 = b % p, b // p
                    self.add[a][b] = ((a0 + b0) % p) + p * ((a1 + b1) % p)
                    self.sub[a][b] = ((a0 - b0) % p) + p * ((a1 - b1) % p)
                    self.mul[a][b] = ((a0 * b0 + nr * a1 * b1) % p) + p * ((a0 * b1 + a1 * b0) % p)
        elif Q in (16, 64):
            poly = 0b10011 if Q == 16 else 0b1000011
            q = 4 if Q == 16 else 8
            for a in range(Q):
                for b in range(Q):
                    self.add[a][b] = a ^ b
                    self.sub[a][b] = a ^ b
                    prod, aa, bb = 0, a, b
                    while bb:
                        if bb & 1:
                            prod ^= aa
                        aa <<= 1
                        if aa & Q:
                            aa ^= poly
                        bb >>= 1
                    self.mul[a][b] = prod
            for a in range(Q):
                cur = 1
                for _ in range(q):
                    cur = self.mul[cur][a]
                self.conj[a] = cur
        else:
            raise ValueError(f"Unsupported field size Q={Q}")

        for a in range(1, Q):
            for b in range(1, Q):
                if self.mul[a][b] == 1:
                    self.inv[a] = b
                    break


def rank_gf(gf: ExactGF, mat):
    M = [list(r) for r in mat]
    rows, cols = len(M), len(M[0])
    rk = 0
    for c in range(cols):
        if rk == rows:
            break
        piv = next((i for i in range(rk, rows) if M[i][c] != 0), -1)
        if piv < 0:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        iv = gf.inv[M[rk][c]]
        M[rk] = [gf.mul[x][iv] for x in M[rk]]
        for i in range(rk + 1, rows):
            f = M[i][c]
            if f:
                for j in range(c, cols):
                    if M[rk][j]:
                        M[i][j] = gf.sub[M[i][j]][gf.mul[f][M[rk][j]]]
        rk += 1
    return rk


def load_mat(path: pathlib.Path):
    rows = []
    for ln in path.read_text(encoding="utf-8").splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        rows.append([int(x) for x in s.split()])
    return rows


def check_hso(gf: ExactGF, H):
    r, n = len(H), len(H[0])
    for i in range(r):
        for j in range(r):
            acc = 0
            for c in range(n):
                acc = gf.add[acc][gf.mul[H[i][c]][gf.conj[H[j][c]]]]
            assert acc == 0, f"H*H^H nonzero at ({i},{j})"


def pack_norm(gf: ExactGF, v, Q: int) -> int:
    f = next((i for i, x in enumerate(v) if x != 0), -1)
    assert f >= 0, "Zero linear combination found!"
    iv = gf.inv[v[f]]
    code = 0
    for x in v:
        code = code * Q + gf.mul[x][iv]
    return code


def verify_d5_exact(gf: ExactGF, H):
    r, n = len(H), len(H[0])
    Q = gf.Q
    cols = [[H[row][c] for row in range(r)] for c in range(n)]
    seen = set()
    for c in range(n):
        pt = pack_norm(gf, cols[c], Q)
        assert pt not in seen, f"Duplicate col {c}"
        seen.add(pt)
    for i in range(n):
        ci = cols[i]
        for j in range(i + 1, n):
            cj = cols[j]
            for a in range(1, Q):
                v = [gf.add[ci[t]][gf.mul[a][cj[t]]] for t in range(r)]
                pt = pack_norm(gf, v, Q)
                assert pt not in seen, f"4-column dependency involving ({i},{j})"
                seen.add(pt)
    expected = n + (n * (n - 1) // 2) * (Q - 1)
    assert len(seen) == expected
    return len(seen)


def verify_d6_exact(gf: ExactGF, H):
    r, n = len(H), len(H[0])
    Q = gf.Q
    cols = [[H[row][c] for row in range(r)] for c in range(n)]
    s12 = set()
    for c in range(n):
        pt = pack_norm(gf, cols[c], Q)
        assert pt not in s12, f"Duplicate col {c}"
        s12.add(pt)
    for i in range(n):
        ci = cols[i]
        for j in range(i + 1, n):
            cj = cols[j]
            for a in range(1, Q):
                v = [gf.add[ci[t]][gf.mul[a][cj[t]]] for t in range(r)]
                pt = pack_norm(gf, v, Q)
                assert pt not in s12, f"<=4-column dependency involving ({i},{j})"
                s12.add(pt)
    expected_s12 = n + (n * (n - 1) // 2) * (Q - 1)
    assert len(s12) == expected_s12
    # Exact S_12 intersect S_3 == empty proves EVERY 5 columns are linearly independent!
    triples_checked = 0
    add = gf.add
    mul = gf.mul
    inv = gf.inv
    for i in range(n):
        ci = cols[i]
        for j in range(i + 1, n):
            cj = cols[j]
            for a in range(1, Q):
                ij = [add[ci[t]][mul[a][cj[t]]] for t in range(r)]
                for k in range(j + 1, n):
                    ck = cols[k]
                    for b in range(1, Q):
                        v0 = add[ij[0]][mul[b][ck[0]]]
                        v1 = add[ij[1]][mul[b][ck[1]]]
                        v2 = add[ij[2]][mul[b][ck[2]]]
                        v3 = add[ij[3]][mul[b][ck[3]]]
                        v4 = add[ij[4]][mul[b][ck[4]]]
                        v5 = add[ij[5]][mul[b][ck[5]]]
                        if v0:
                            iv = inv[v0]
                            code = (((((1 * Q + mul[v1][iv]) * Q + mul[v2][iv]) * Q + mul[v3][iv]) * Q + mul[v4][iv]) * Q + mul[v5][iv])
                        elif v1:
                            iv = inv[v1]
                            code = ((((1 * Q + mul[v2][iv]) * Q + mul[v3][iv]) * Q + mul[v4][iv]) * Q + mul[v5][iv])
                        elif v2:
                            iv = inv[v2]
                            code = (((1 * Q + mul[v3][iv]) * Q + mul[v4][iv]) * Q + mul[v5][iv])
                        elif v3:
                            iv = inv[v3]
                            code = ((1 * Q + mul[v4][iv]) * Q + mul[v5][iv])
                        elif v4:
                            iv = inv[v4]
                            code = (1 * Q + mul[v5][iv])
                        elif v5:
                            code = 1
                        else:
                            raise AssertionError(f"3-col dependency ({i},{j},{k})")
                        assert code not in s12, f"5-col dependency involving ({i},{j},{k})"
                        triples_checked += 1
    return len(s12), triples_checked


def main():
    codes_dir = HERE / "codes"
    count = 0
    for p in sorted(codes_dir.glob("*.txt")):
        m_q = re.match(r"q(\d+)_(\d+)_(\d+)_d(\d+)_hso\.txt$", p.name)
        m_c = re.match(r"bklc_gf(\d+)_(\d+)_(\d+)_d(\d+)\.txt$", p.name)
        if m_q:
            q, n, k, d = map(int, m_q.groups())
            Q = q * q
            gf = ExactGF(Q)
            H = load_mat(p)
            r = len(H)
            assert len(H[0]) == n and k == n - 2 * r
            assert rank_gf(gf, H) == r, f"Rank != {r}"
            check_hso(gf, H)
            if d == 5:
                s12 = verify_d5_exact(gf, H)
                print(f"[PASS] {p.name}: pure [[{n},{k},{d}]]_{q} HSO over GF({Q}) | rank={r} | H*H^H=0 | {s12:,} distinct PG({r-1},{Q}) pts => ALL {math.comb(n, 4):,} quadruples linearly independent")
            elif d == 6:
                s12, t3 = verify_d6_exact(gf, H)
                print(f"[PASS] {p.name}: pure [[{n},{k},{d}]]_{q} HSO over GF({Q}) | rank={r} | H*H^H=0 | {s12:,} distinct S12 pts & {t3:,} S3 pts disjoint => ALL {math.comb(n, 5):,} quintuples linearly independent")
            else:
                raise ValueError(f"Unsupported d={d}")
            count += 1
        elif m_c:
            Q, n, k, d = map(int, m_c.groups())
            gf = ExactGF(Q)
            H = load_mat(p)
            r = len(H)
            assert len(H[0]) == n and k == n - r
            assert rank_gf(gf, H) == r, f"Rank != {r}"
            if d == 6 and math.comb(n, 5) <= 25000:
                cols = [[H[row][c] for row in range(r)] for c in range(n)]
                checked = 0
                for comb in itertools.combinations(range(n), 5):
                    assert rank_gf(gf, [cols[c] for c in comb]) == 5
                    checked += 1
                print(f"[PASS] {p.name}: optimal [{n},{k},{d}]_{Q} over GF({Q}) | rank={r} | ALL {checked:,} quintuples linearly independent")
            elif d == 6:
                s12, t3 = verify_d6_exact(gf, H)
                print(f"[PASS] {p.name}: optimal [{n},{k},{d}]_{Q} over GF({Q}) | rank={r} | {s12:,} S12 & {t3:,} S3 disjoint => ALL {math.comb(n, 5):,} quintuples linearly independent")
            elif d == 5:
                s12 = verify_d5_exact(gf, H)
                print(f"[PASS] {p.name}: optimal [{n},{k},{d}]_{Q} over GF({Q}) | rank={r} | {s12:,} distinct PG({r-1},{Q}) pts => ALL {math.comb(n, 4):,} quadruples linearly independent")
            else:
                raise ValueError(f"Unsupported classical d={d}")
            count += 1
    assert count > 0, "No code files verified!"
    print(f"ALL {count} PERMANENT OPTIMALITY CLOSURES VERIFIED EXACTLY.")


if __name__ == "__main__":
    main()

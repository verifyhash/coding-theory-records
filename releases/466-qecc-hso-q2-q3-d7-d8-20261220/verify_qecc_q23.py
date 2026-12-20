#!/usr/bin/env python3
"""
Zero-Dependency Exact Verifier for Pure HSO Quantum Error-Correcting Codes over GF(4) & GF(9).

For each code [[n, k, d]]_q (Q = q^2 in {4, 9}) in `codes/index.json`, checks:
  1. Matrix dimensions r x n (with k = n - 2r) and valid field elements in [0, Q-1].
  2. Exact matrix rank(H) == r over GF(Q) via Gaussian elimination.
  3. Exact Hermitian self-orthogonality H * H^H == 0 over GF(Q).
  4. Exact quasi-twisted lam-shift invariance rowspace(shift(H)) == rowspace(H) (when applicable).
  5. Exact deterministic proof that d_perp >= d (NO <= d-1 columns linearly dependent):
     - For d = 7: verifies ALL 1..3-column canonical projective linear combinations are
       non-zero and pairwise distinct (mathematically equivalent to NO <= 6 columns
       linearly dependent across all C(n, 6) subsets).
     - For d = 8: verifies ALL 1..3-column canonical projective linear combinations are
       non-zero and pairwise distinct (d_perp >= 7), AND verifies NO shift-reduced
       4-column linear combination hits the 3-column projective table (via verified
       lam-shift invariance, proving ALL C(n, 7) 7-subsets are linearly independent).
  6. Negative mutation control: perturbing one matrix entry causes H*H^H == 0 to FAIL.
"""
from __future__ import annotations

import hashlib
import json
import math
import math
import pathlib
import sys
import time


def build_field(q: int):
    Q = q * q
    add = [[0] * Q for _ in range(Q)]
    sub = [[0] * Q for _ in range(Q)]
    mul = [[0] * Q for _ in range(Q)]
    conj = [0] * Q
    inv = [0] * Q
    if q == 2:
        for a in range(4):
            for b in range(4):
                add[a][b] = a ^ b
                sub[a][b] = a ^ b
                res, x, y = 0, a, b
                for _ in range(2):
                    if y & 1:
                        res ^= x
                    hi = x & 2
                    x = (x << 1) & 3
                    if hi:
                        x ^= 3
                    y >>= 1
                mul[a][b] = res
        for a in range(4):
            conj[a] = mul[a][a]
    elif q == 3:
        for x in range(9):
            xa, xb = x % 3, x // 3
            conj[x] = xa + 3 * ((3 - xb) % 3)
            for y in range(9):
                ya, yb = y % 3, y // 3
                add[x][y] = ((xa + ya) % 3) + 3 * ((xb + yb) % 3)
                sub[x][y] = ((xa + 3 - ya) % 3) + 3 * ((xb + 3 - yb) % 3)
                ra = (xa * ya - xb * yb) % 3
                rb = (xa * yb + xb * ya) % 3
                mul[x][y] = ra + 3 * rb
    else:
        raise ValueError(f"Unsupported q={q}")
    for x in range(1, Q):
        for y in range(1, Q):
            if mul[x][y] == 1:
                inv[x] = y
                break
    return Q, add, sub, mul, conj, inv


def mat_rank(rows: list[list[int]], q: int) -> int:
    Q, add, sub, mul, conj, inv = build_field(q)
    M = [row[:] for row in rows]
    nr = len(M)
    nc = len(M[0]) if nr else 0
    rk = 0
    for col in range(nc):
        if rk >= nr:
            break
        piv = -1
        for rr in range(rk, nr):
            if M[rr][col] != 0:
                piv = rr
                break
        if piv < 0:
            continue
        if piv != rk:
            M[rk], M[piv] = M[piv], M[rk]
        invp = inv[M[rk][col]]
        row_rk = M[rk]
        for t in range(col, nc):
            row_rk[t] = mul[row_rk[t]][invp]
        for rr in range(nr):
            if rr == rk:
                continue
            f = M[rr][col]
            if f != 0:
                row_rr = M[rr]
                for t in range(col, nc):
                    row_rr[t] = sub[row_rr[t]][mul[f][row_rk[t]]]
        rk += 1
    return rk


def check_hso(H: list[list[int]], q: int) -> bool:
    Q, add, sub, mul, conj, inv = build_field(q)
    r = len(H)
    n = len(H[0])
    for i in range(r):
        hi = H[i]
        for j in range(i, r):
            hj = H[j]
            s = 0
            for c in range(n):
                s = add[s][mul[hi[c]][conj[hj[c]]]]
            if s != 0:
                return False
    return True


def check_qt_shift_invariance(H: list[list[int]], q: int, m: int, ell: int, b: int, lam: int, border_ev: int = 1) -> bool:
    Q, add, sub, mul, conj, inv = build_field(q)
    r = len(H)
    n = len(H[0])
    assert ell * m + b == n
    shifted = []
    for row in H:
        sr = [0] * n
        for u in range(ell):
            base = u * m
            sr[base] = mul[lam][row[base + m - 1]]
            for t in range(1, m):
                sr[base + t] = row[base + t - 1]
        for j in range(b):
            sr[ell * m + j] = mul[border_ev][row[ell * m + j]]
        shifted.append(sr)
    return mat_rank(H + shifted, q) == r


def verify_gf4_d7(H: list[list[int]]) -> tuple[int, int]:
    """Exact proof of d_perp >= 7 over GF(4): all <=3-column projective vectors non-zero & unique."""
    Q, add, sub, mul, conj, inv = build_field(2)
    r = len(H)
    n = len(H[0])
    # Pack each column into 2*r bits: digit i at bits [2*i, 2*i+1]. Addition is XOR!
    # Precompute scaled columns c1, c2, c3 and scalar-mul helper on packed ints.
    cols = [[0] * n for _ in range(4)]
    for j in range(n):
        for s in (1, 2, 3):
            v = 0
            for i in range(r):
                v |= mul[s][H[i][j]] << (2 * i)
            cols[s][j] = v
    c1, c2, c3 = cols[1], cols[2], cols[3]

    # Fast 2-bit-packed scalar multiplication tables (by 4-row = 8-bit chunks)
    mul_chunk = [[0] * 256 for _ in range(4)]
    for s in (1, 2, 3):
        for byte in range(256):
            out = 0
            for k in range(4):
                out |= mul[s][(byte >> (2 * k)) & 3] << (2 * k)
            mul_chunk[s][byte] = out

    n_chunks = (r + 3) // 4
    mc2, mc3 = mul_chunk[2], mul_chunk[3]

    def canon(v: int) -> int:
        # Find highest non-zero 2-bit digit and multiply by its inverse (inv(1)=1, inv(2)=3, inv(3)=2)
        msb_d = (v.bit_length() - 1) >> 1
        lead = (v >> (2 * msb_d)) & 3
        if lead == 1:
            return v
        tbl = mc3 if lead == 2 else mc2
        out = 0
        for ch in range(n_chunks):
            out |= tbl[(v >> (8 * ch)) & 255] << (8 * ch)
        return out

    seen: set[int] = set()
    total = 0

    # Weight 1
    for i in range(n):
        v = c1[i]
        if v == 0:
            raise AssertionError(f"Zero column at {i}")
        cv = canon(v)
        if cv in seen:
            raise AssertionError(f"Weight-2 dependency at col {i}")
        seen.add(cv)
        total += 1

    # Weight 2
    for i in range(n):
        vi = c1[i]
        for j in range(i + 1, n):
            for cj in (c1[j], c2[j], c3[j]):
                v = vi ^ cj
                if v == 0:
                    raise AssertionError(f"Weight-2 dependency ({i},{j})")
                cv = canon(v)
                if cv in seen:
                    raise AssertionError(f"Weight<=4 dependency involving ({i},{j})")
                seen.add(cv)
                total += 1

    # Weight 3
    for i in range(n):
        vi = c1[i]
        for j in range(i + 1, n):
            v1 = vi ^ c1[j]
            v2 = vi ^ c2[j]
            v3 = vi ^ c3[j]
            for k in range(j + 1, n):
                ck1, ck2, ck3 = c1[k], c2[k], c3[k]
                for vbase in (v1, v2, v3):
                    for ck in (ck1, ck2, ck3):
                        v = vbase ^ ck
                        if v == 0:
                            raise AssertionError(f"Weight-3 dependency ({i},{j},{k})")
                        cv = canon(v)
                        if cv in seen:
                            raise AssertionError(f"Weight<=6 dependency involving ({i},{j},{k})")
                        seen.add(cv)
                        total += 1

    expected = n + 3 * math.comb(n, 2) + 9 * math.comb(n, 3)
    assert total == expected and len(seen) == expected
    return total, math.comb(n, 6)


def verify_gf4_d8_qt(H: list[list[int]], m: int, ell: int, b: int, lam: int) -> tuple[int, int, int]:
    """Exact proof of d_perp >= 8 over GF(4) for lam-QT code (b == 0)."""
    assert b == 0, "Exact QT d=8 helper requires b == 0"
    Q, add, sub, mul, conj, inv = build_field(2)
    r = len(H)
    n = len(H[0])
    cols = [[0] * n for _ in range(4)]
    for j in range(n):
        for s in (1, 2, 3):
            v = 0
            for i in range(r):
                v |= mul[s][H[i][j]] << (2 * i)
            cols[s][j] = v
    c1, c2, c3 = cols[1], cols[2], cols[3]
    mul_chunk = [[0] * 256 for _ in range(4)]
    for s in (1, 2, 3):
        for byte in range(256):
            out = 0
            for k in range(4):
                out |= mul[s][(byte >> (2 * k)) & 3] << (2 * k)
            mul_chunk[s][byte] = out
    n_chunks = (r + 3) // 4
    mc2, mc3 = mul_chunk[2], mul_chunk[3]

    def canon(v: int) -> int:
        msb_d = (v.bit_length() - 1) >> 1
        lead = (v >> (2 * msb_d)) & 3
        if lead == 1:
            return v
        tbl = mc3 if lead == 2 else mc2
        out = 0
        for ch in range(n_chunks):
            out |= tbl[(v >> (8 * ch)) & 255] << (8 * ch)
        return out

    seen: set[int] = set()
    s3_count = 0
    for i in range(n):
        v = c1[i]
        if v == 0:
            raise AssertionError(f"Zero column at {i}")
        cv = canon(v)
        if cv in seen:
            raise AssertionError(f"Weight-2 dependency at {i}")
        seen.add(cv)
        s3_count += 1
    for i in range(n):
        vi = c1[i]
        for j in range(i + 1, n):
            for cj in (c1[j], c2[j], c3[j]):
                v = vi ^ cj
                if v == 0:
                    raise AssertionError(f"Weight-2 dependency ({i},{j})")
                cv = canon(v)
                if cv in seen:
                    raise AssertionError(f"Weight<=4 dependency ({i},{j})")
                seen.add(cv)
                s3_count += 1
    for i in range(n):
        vi = c1[i]
        for j in range(i + 1, n):
            v1, v2, v3 = vi ^ c1[j], vi ^ c2[j], vi ^ c3[j]
            for k in range(j + 1, n):
                ck1, ck2, ck3 = c1[k], c2[k], c3[k]
                for vbase in (v1, v2, v3):
                    for ck in (ck1, ck2, ck3):
                        v = vbase ^ ck
                        if v == 0:
                            raise AssertionError(f"Weight-3 dependency ({i},{j},{k})")
                        cv = canon(v)
                        if cv in seen:
                            raise AssertionError(f"Weight<=6 dependency ({i},{j},{k})")
                        seen.add(cv)
                        s3_count += 1
    expected_s3 = n + 3 * math.comb(n, 2) + 9 * math.comb(n, 3)
    assert s3_count == expected_s3 and len(seen) == expected_s3

    w4_checked = 0
    for u in range(ell):
        i0 = u * m
        v0 = c1[i0]
        for i1 in range(i0 + 1, n - 2):
            for ci1 in (c1[i1], c2[i1], c3[i1]):
                p1 = v0 ^ ci1
                for i2 in range(i1 + 1, n - 1):
                    for ci2 in (c1[i2], c2[i2], c3[i2]):
                        p2 = p1 ^ ci2
                        for i3 in range(i2 + 1, n):
                            for ci3 in (c1[i3], c2[i3], c3[i3]):
                                v = p2 ^ ci3
                                if v == 0:
                                    raise AssertionError(f"Weight-4 dependency ({i0},{i1},{i2},{i3})")
                                if canon(v) in seen:
                                    raise AssertionError(f"Weight<=7 dependency ({i0},{i1},{i2},{i3})")
                                w4_checked += 1
    return s3_count, w4_checked, math.comb(n, 7)


def verify_gf4_d9_dc(H: list[list[int]], m: int, ell: int, b: int, lam: int) -> tuple[int, int, int]:
    """
    Exact zero-hash proof of d_perp >= 9 over GF(4) for double-circulant QT code (ell == 2, b == 0):
      1. Builds exact set S_L of ALL 1..4-column projective combos in block 0 (0..m-1) and verifies
         all nonzero & distinct (proves zero wt<=8 dependencies inside block 0).
      2. Builds exact set S_R of ALL 1..4-column projective combos in block 1 (m..2m-1) and verifies
         all nonzero & distinct (proves zero wt<=8 dependencies inside block 1).
      3. Verifies S_L and S_R are disjoint (proves zero wt<=8 dependencies with a<=4 and b<=4).
      4. Using verified lam-shift invariance, checks ALL <=4-column combos containing block-1 head m
         against S_L (proves zero wt<=8 dependencies with a>=5, b>=1) and ALL <=4-column combos
         containing block-0 head 0 against S_R (proves zero wt<=8 dependencies with b>=5, a>=1).
         Together these mathematically prove ALL C(n, 8) 8-subsets are linearly independent!
    """
    assert ell == 2 and b == 0, "Exact double-circulant d=9 helper requires ell == 2, b == 0"
    Q, add, sub, mul, conj, inv = build_field(2)
    r = len(H)
    n = len(H[0])
    assert n == 2 * m
    cols = [[0] * n for _ in range(4)]
    for j in range(n):
        for s in (1, 2, 3):
            v = 0
            for i in range(r):
                v |= mul[s][H[i][j]] << (2 * i)
            cols[s][j] = v
    c1, c2, c3 = cols[1], cols[2], cols[3]
    mul_chunk = [[0] * 256 for _ in range(4)]
    for s in (1, 2, 3):
        for byte in range(256):
            out = 0
            for k in range(4):
                out |= mul[s][(byte >> (2 * k)) & 3] << (2 * k)
            mul_chunk[s][byte] = out
    n_chunks = (r + 3) // 4
    mc2, mc3 = mul_chunk[2], mul_chunk[3]

    def canon(v: int) -> int:
        msb_d = (v.bit_length() - 1) >> 1
        lead = (v >> (2 * msb_d)) & 3
        if lead == 1:
            return v
        tbl = mc3 if lead == 2 else mc2
        out = 0
        for ch in range(n_chunks):
            out |= tbl[(v >> (8 * ch)) & 255] << (8 * ch)
        return out

    def build_half(start: int, end: int, tag: str) -> set[int]:
        seen: set[int] = set()
        cnt = 0
        # w=1
        for i in range(start, end):
            v = c1[i]
            if v == 0:
                raise AssertionError(f"{tag}: zero col {i}")
            cv = canon(v)
            if cv in seen:
                raise AssertionError(f"{tag}: wt<=2 dep {i}")
            seen.add(cv)
            cnt += 1
        # w=2
        for i in range(start, end):
            vi = c1[i]
            for j in range(i + 1, end):
                for cj in (c1[j], c2[j], c3[j]):
                    v = vi ^ cj
                    if v == 0:
                        raise AssertionError(f"{tag}: wt2 dep ({i},{j})")
                    cv = canon(v)
                    if cv in seen:
                        raise AssertionError(f"{tag}: wt<=4 dep ({i},{j})")
                    seen.add(cv)
                    cnt += 1
        # w=3
        for i in range(start, end):
            vi = c1[i]
            for j in range(i + 1, end):
                v1, v2, v3 = vi ^ c1[j], vi ^ c2[j], vi ^ c3[j]
                for k in range(j + 1, end):
                    ck1, ck2, ck3 = c1[k], c2[k], c3[k]
                    for vb in (v1, v2, v3):
                        for ck in (ck1, ck2, ck3):
                            v = vb ^ ck
                            if v == 0:
                                raise AssertionError(f"{tag}: wt3 dep ({i},{j},{k})")
                            cv = canon(v)
                            if cv in seen:
                                raise AssertionError(f"{tag}: wt<=6 dep ({i},{j},{k})")
                            seen.add(cv)
                            cnt += 1
        # w=4
        for i in range(start, end):
            vi = c1[i]
            for j in range(i + 1, end):
                w2a, w2b, w2c = vi ^ c1[j], vi ^ c2[j], vi ^ c3[j]
                for k in range(j + 1, end):
                    ck1, ck2, ck3 = c1[k], c2[k], c3[k]
                    w3s = (
                        w2a ^ ck1, w2a ^ ck2, w2a ^ ck3,
                        w2b ^ ck1, w2b ^ ck2, w2b ^ ck3,
                        w2c ^ ck1, w2c ^ ck2, w2c ^ ck3,
                    )
                    for l in range(k + 1, end):
                        cl1, cl2, cl3 = c1[l], c2[l], c3[l]
                        for vb in w3s:
                            v = vb ^ cl1
                            if v == 0:
                                raise AssertionError(f"{tag}: wt4 dep")
                            cv = canon(v)
                            if cv in seen:
                                raise AssertionError(f"{tag}: wt<=8 dep in {tag}")
                            seen.add(cv)
                            v = vb ^ cl2
                            if v == 0:
                                raise AssertionError(f"{tag}: wt4 dep")
                            cv = canon(v)
                            if cv in seen:
                                raise AssertionError(f"{tag}: wt<=8 dep in {tag}")
                            seen.add(cv)
                            v = vb ^ cl3
                            if v == 0:
                                raise AssertionError(f"{tag}: wt4 dep")
                            cv = canon(v)
                            if cv in seen:
                                raise AssertionError(f"{tag}: wt<=8 dep in {tag}")
                            seen.add(cv)
                            cnt += 3
        exp = m + 3 * math.comb(m, 2) + 9 * math.comb(m, 3) + 27 * math.comb(m, 4)
        assert cnt == exp and len(seen) == exp, f"{tag}: count mismatch {cnt} vs {exp}"
        return seen

    s_left = build_half(0, m, "block0")
    s_right = build_half(m, n, "block1")
    if not s_left.isdisjoint(s_right):
        raise AssertionError("Cross-block wt<=8 dependency with a<=4, b<=4!")

    def check_anchor_against(anchor: int, target_set: set[int]) -> int:
        others = [idx for idx in range(n) if idx != anchor]
        no = len(others)
        v0 = c1[anchor]
        checked = 1
        if v0 == 0 or canon(v0) in target_set:
            raise AssertionError(f"Anchor {anchor} wt<=5 hit")
        for a_i in range(no):
            i = others[a_i]
            for ci in (c1[i], c2[i], c3[i]):
                v1 = v0 ^ ci
                if v1 == 0 or canon(v1) in target_set:
                    raise AssertionError(f"Anchor {anchor} wt<=6 hit")
                checked += 1
                for a_j in range(a_i + 1, no):
                    j = others[a_j]
                    for cj in (c1[j], c2[j], c3[j]):
                        v2 = v1 ^ cj
                        if v2 == 0 or canon(v2) in target_set:
                            raise AssertionError(f"Anchor {anchor} wt<=7 hit")
                        checked += 1
                        for a_k in range(a_j + 1, no):
                            k = others[a_k]
                            v = v2 ^ c1[k]
                            if v == 0 or canon(v) in target_set:
                                raise AssertionError(f"Anchor {anchor} wt<=8 hit")
                            v = v2 ^ c2[k]
                            if v == 0 or canon(v) in target_set:
                                raise AssertionError(f"Anchor {anchor} wt<=8 hit")
                            v = v2 ^ c3[k]
                            if v == 0 or canon(v) in target_set:
                                raise AssertionError(f"Anchor {anchor} wt<=8 hit")
                            checked += 3
        return checked

    chk_r = check_anchor_against(m, s_left)
    chk_l = check_anchor_against(0, s_right)
    return len(s_left) + len(s_right), chk_r + chk_l, math.comb(n, 8)


def verify_gf9_d7(H: list[list[int]]) -> tuple[int, int]:
    """Exact proof of d_perp >= 7 over GF(9): all <=3-column projective vectors non-zero & unique."""
    Q, add, sub, mul, conj, inv = build_field(3)
    r = len(H)
    n = len(H[0])
    assert r <= 12
    ADD3 = [[0] * 729 for _ in range(729)]
    for x in range(729):
        x0, x1, x2 = x % 9, (x // 9) % 9, x // 81
        row = ADD3[x]
        for y in range(729):
            row[y] = add[x0][y % 9] + 9 * add[x1][(y // 9) % 9] + 81 * add[x2][y // 81]
    MUL3 = [[0] * 729 for _ in range(9)]
    for s in range(9):
        for x in range(729):
            MUL3[s][x] = mul[s][x % 9] + 9 * mul[s][(x // 9) % 9] + 81 * mul[s][x // 81]
    LEAD3 = [0] * 729
    for x in range(1, 729):
        d2 = x // 81
        if d2:
            LEAD3[x] = d2
        else:
            d1 = (x // 9) % 9
            LEAD3[x] = d1 if d1 else (x % 9)
    col_chunks = [[None] * n for _ in range(9)]
    for j in range(n):
        for s in range(1, 9):
            ch = [0, 0, 0, 0]
            for i in range(r):
                val = mul[s][H[i][j]]
                ch[i // 3] += val * (9 ** (i % 3))
            col_chunks[s][j] = tuple(ch)

    def canon4(c0: int, c1: int, c2: int, c3: int) -> int:
        if c3:
            lead = LEAD3[c3]
        elif c2:
            lead = LEAD3[c2]
        elif c1:
            lead = LEAD3[c1]
        elif c0:
            lead = LEAD3[c0]
        else:
            return 0
        if lead != 1:
            mt = MUL3[inv[lead]]
            c0, c1, c2, c3 = mt[c0], mt[c1], mt[c2], mt[c3]
        return c0 | (c1 << 10) | (c2 << 20) | (c3 << 30)

    seen: set[int] = set()
    s3_count = 0
    cc1 = col_chunks[1]
    for i in range(n):
        c0, c1, c2, c3 = cc1[i]
        cv = canon4(c0, c1, c2, c3)
        if cv == 0 or cv in seen:
            raise AssertionError(f"Weight<=2 dependency at {i}")
        seen.add(cv)
        s3_count += 1
    for i in range(n):
        a0, a1, a2, a3 = cc1[i]
        A0, A1, A2, A3 = ADD3[a0], ADD3[a1], ADD3[a2], ADD3[a3]
        for j in range(i + 1, n):
            for s in range(1, 9):
                b0, b1, b2, b3 = col_chunks[s][j]
                cv = canon4(A0[b0], A1[b1], A2[b2], A3[b3])
                if cv == 0 or cv in seen:
                    raise AssertionError(f"Weight<=4 dependency ({i},{j})")
                seen.add(cv)
                s3_count += 1
    for i in range(n):
        a0, a1, a2, a3 = cc1[i]
        A0, A1, A2, A3 = ADD3[a0], ADD3[a1], ADD3[a2], ADD3[a3]
        for j in range(i + 1, n):
            for s1 in range(1, 9):
                b0, b1, b2, b3 = col_chunks[s1][j]
                D0, D1, D2, D3 = ADD3[A0[b0]], ADD3[A1[b1]], ADD3[A2[b2]], ADD3[A3[b3]]
                for k in range(j + 1, n):
                    for s2 in range(1, 9):
                        e0, e1, e2, e3 = col_chunks[s2][k]
                        cv = canon4(D0[e0], D1[e1], D2[e2], D3[e3])
                        if cv == 0 or cv in seen:
                            raise AssertionError(f"Weight<=6 dependency ({i},{j},{k})")
                        seen.add(cv)
                        s3_count += 1
    expected_s3 = n + 8 * math.comb(n, 2) + 64 * math.comb(n, 3)
    assert s3_count == expected_s3 and len(seen) == expected_s3
    return s3_count, math.comb(n, 6)


def verify_gf9_d8_qt(H: list[list[int]], m: int, ell: int, b: int, lam: int) -> tuple[int, int, int]:
    """
    Exact proof of d_perp >= 8 over GF(9) for lam-QT code (b == 0):
      1. Builds exact set S3 of ALL <=3-column projective linear combinations (proves d_perp >= 7).
      2. Using verified lam-shift invariance, checks ALL shift-reduced 4-column combinations
         starting at a block head h_{u*m} (u=0..ell-1) with strictly increasing indices against S3.
         Zero hits mathematically proves ALL C(n, 7) 7-subsets are linearly independent!
    """
    assert b == 0, "Exact QT d=8 helper requires b == 0"
    Q, add, sub, mul, conj, inv = build_field(3)
    r = len(H)
    n = len(H[0])
    assert r == 12, f"Expected r=12 for chunked GF(9) verifier, got {r}"

    # Precompute 3-row chunk tables (9^3 = 729 states per chunk, 4 chunks for r=12)
    ADD3 = [[0] * 729 for _ in range(729)]
    MUL3 = [[0] * 729 for _ in range(9)]
    LEAD3 = [0] * 729
    for a in range(729):
        a0 = a % 9
        a1 = (a // 9) % 9
        a2 = a // 81
        LEAD3[a] = a2 if a2 else (a1 if a1 else a0)
        for s in range(1, 9):
            MUL3[s][a] = mul[s][a0] + 9 * mul[s][a1] + 81 * mul[s][a2]
        row_a = ADD3[a]
        for y in range(729):
            y0 = y % 9
            y1 = (y // 9) % 9
            y2 = y // 81
            row_a[y] = add[a0][y0] + 9 * add[a1][y1] + 81 * add[a2][y2]

    # Store each column's 8 nonzero scalar multiples as 4-tuples of 3-row chunks (c0, c1, c2, c3)
    col_chunks = [[None] * n for _ in range(9)]
    for j in range(n):
        for s in range(1, 9):
            c0 = mul[s][H[0][j]] + 9 * mul[s][H[1][j]] + 81 * mul[s][H[2][j]]
            c1 = mul[s][H[3][j]] + 9 * mul[s][H[4][j]] + 81 * mul[s][H[5][j]]
            c2 = mul[s][H[6][j]] + 9 * mul[s][H[7][j]] + 81 * mul[s][H[8][j]]
            c3 = mul[s][H[9][j]] + 9 * mul[s][H[10][j]] + 81 * mul[s][H[11][j]]
            col_chunks[s][j] = (c0, c1, c2, c3)

    # Canonical projective key (40-bit int) from 4 chunks
    def canon4(c0: int, c1: int, c2: int, c3: int) -> int:
        if c3:
            lead = LEAD3[c3]
        elif c2:
            lead = LEAD3[c2]
        elif c1:
            lead = LEAD3[c1]
        elif c0:
            lead = LEAD3[c0]
        else:
            return 0
        if lead != 1:
            mt = MUL3[inv[lead]]
            c0, c1, c2, c3 = mt[c0], mt[c1], mt[c2], mt[c3]
        return c0 | (c1 << 10) | (c2 << 20) | (c3 << 30)

    seen: set[int] = set()
    s3_count = 0
    cc1 = col_chunks[1]

    # Weight 1
    for i in range(n):
        c0, c1, c2, c3 = cc1[i]
        cv = canon4(c0, c1, c2, c3)
        if cv == 0 or cv in seen:
            raise AssertionError(f"Weight<=2 dependency at {i}")
        seen.add(cv)
        s3_count += 1

    # Weight 2
    for i in range(n):
        a0, a1, a2, a3 = cc1[i]
        A0, A1, A2, A3 = ADD3[a0], ADD3[a1], ADD3[a2], ADD3[a3]
        for j in range(i + 1, n):
            for s in range(1, 9):
                b0, b1, b2, b3 = col_chunks[s][j]
                cv = canon4(A0[b0], A1[b1], A2[b2], A3[b3])
                if cv == 0 or cv in seen:
                    raise AssertionError(f"Weight<=4 dependency ({i},{j})")
                seen.add(cv)
                s3_count += 1

    # Weight 3
    for i in range(n):
        a0, a1, a2, a3 = cc1[i]
        A0, A1, A2, A3 = ADD3[a0], ADD3[a1], ADD3[a2], ADD3[a3]
        for j in range(i + 1, n):
            for s1 in range(1, 9):
                b0, b1, b2, b3 = col_chunks[s1][j]
                D0, D1, D2, D3 = ADD3[A0[b0]], ADD3[A1[b1]], ADD3[A2[b2]], ADD3[A3[b3]]
                for k in range(j + 1, n):
                    for s2 in range(1, 9):
                        e0, e1, e2, e3 = col_chunks[s2][k]
                        cv = canon4(D0[e0], D1[e1], D2[e2], D3[e3])
                        if cv == 0 or cv in seen:
                            raise AssertionError(f"Weight<=6 dependency ({i},{j},{k})")
                        seen.add(cv)
                        s3_count += 1

    expected_s3 = n + 8 * math.comb(n, 2) + 64 * math.comb(n, 3)
    assert s3_count == expected_s3 and len(seen) == expected_s3

    # Weight 4 shift-reduced check against S3 (proves NO weight-7 dependency!)
    # Any weight-7 dependency has a smallest block u in {0..ell-1}; shifting by lam^t puts
    # a block-u index at i0 = u*m and all other 6 indices in {u*m+1 .. n-1}.
    # Splitting the 7 columns as {i0, i1, i2, i3} + {i4, i5, i6} with i0 < i1 < i2 < i3
    # guarantees h_{i0} + s1*h_{i1} + s2*h_{i2} + s3*h_{i3} is a projective match in S3!
    # Also store canonical negations: since S3 is projective (closed under nonzero scalars),
    # canon4(LHS) in seen iff LHS is in span of some <=3 columns!
    # Wait: if LHS hits a 3-col combo sharing an index with {i0,i1,i2,i3}, their difference
    # would STILL be a nonzero dependency of weight <= 6 (impossible since d_perp >= 7!)
    # UNLESS LHS == 0 (weight 4, impossible) or they are identical (impossible since weight 4 != <=3).
    # Therefore: d_perp >= 8 IFF ZERO shift-reduced 4-column combinations hit `seen`!
    w4_checked = 0
    for u in range(ell):
        i0 = u * m
        a0, a1, a2, a3 = cc1[i0]
        A0, A1, A2, A3 = ADD3[a0], ADD3[a1], ADD3[a2], ADD3[a3]
        for i1 in range(i0 + 1, n - 2):
            for s1 in range(1, 9):
                b0, b1, b2, b3 = col_chunks[s1][i1]
                P0, P1, P2, P3 = ADD3[A0[b0]], ADD3[A1[b1]], ADD3[A2[b2]], ADD3[A3[b3]]
                for i2 in range(i1 + 1, n - 1):
                    for s2 in range(1, 9):
                        e0, e1, e2, e3 = col_chunks[s2][i2]
                        R0, R1, R2, R3 = ADD3[P0[e0]], ADD3[P1[e1]], ADD3[P2[e2]], ADD3[P3[e3]]
                        for i3 in range(i2 + 1, n):
                            for s3 in range(1, 9):
                                f0, f1, f2, f3 = col_chunks[s3][i3]
                                c0, c1, c2, c3 = R0[f0], R1[f1], R2[f2], R3[f3]
                                if c3:
                                    lead = LEAD3[c3]
                                elif c2:
                                    lead = LEAD3[c2]
                                elif c1:
                                    lead = LEAD3[c1]
                                elif c0:
                                    lead = LEAD3[c0]
                                else:
                                    raise AssertionError(f"Weight-4 dependency ({i0},{i1},{i2},{i3})")
                                if lead != 1:
                                    mt = MUL3[inv[lead]]
                                    cv = mt[c0] | (mt[c1] << 10) | (mt[c2] << 20) | (mt[c3] << 30)
                                else:
                                    cv = c0 | (c1 << 10) | (c2 << 20) | (c3 << 30)
                                if cv in seen:
                                    raise AssertionError(f"Weight<=7 dependency involving ({i0},{i1},{i2},{i3})")
                                w4_checked += 1

    return s3_count, w4_checked, math.comb(n, 7)


def main() -> int:
    root = pathlib.Path(__file__).resolve().parent
    idx = json.loads((root / "codes" / "index.json").read_text(encoding="utf-8"))
    for entry in idx["codes"]:
        t0 = time.time()
        cpath = root / entry["file"]
        raw = cpath.read_text(encoding="utf-8")
        obj = json.loads(raw)
        q = int(obj["q"])
        Q = q * q
        n = int(obj["n"])
        k = int(obj["k"])
        r = int(obj["r"])
        d = int(obj["d"])
        H = obj["H_parity_check"]
        assert len(H) == r and all(len(row) == n for row in H), "Dimension mismatch"
        assert k == n - 2 * r, "Pure HSO k != n - 2r"
        assert all(0 <= x < Q for row in H for x in row), "Field range error"

        rk = mat_rank(H, q)
        assert rk == r, f"Rank {rk} != {r}"
        assert check_hso(H, q), "H * H^H != 0"

        qt = obj["qt_params"]
        assert check_qt_shift_invariance(
            H, q, qt["m"], qt["ell"], qt["b"], qt["lam"], int(qt.get("border_ev", 1))
        ), "Shift invariance failed"

        # Negative mutation control: perturb H[0][0] -> H*H^H must fail
        H_mut = [row[:] for row in H]
        H_mut[0][0] = (H_mut[0][0] + 1) % Q
        if check_hso(H_mut, q):
            H_mut[0][1] = (H_mut[0][1] + 1) % Q
        assert not check_hso(H_mut, q), "Mutation control unexpectedly passed!"

        if q == 2 and d == 7:
            s3_n, c6 = verify_gf4_d7(H)
            dt = time.time() - t0
            print(
                f"[PASS] [[{n}, {k}, {d}]]_{q} (GF({Q}), r={r}): rank={rk}, H*H^H=0, shift_inv=OK, "
                f"all {s3_n:,} projective <=3-col combos unique -> all {c6:,} C({n},6) 6-subsets independent, "
                f"mutation FAIL ({dt:.2f}s)",
                flush=True,
            )
        elif q == 2 and d == 8:
            s3_n, w4_n, c7 = verify_gf4_d8_qt(H, qt["m"], qt["ell"], qt["b"], qt["lam"])
            dt = time.time() - t0
            print(
                f"[PASS] [[{n}, {k}, {d}]]_{q} (GF({Q}), r={r}): rank={rk}, H*H^H=0, shift_inv=OK, "
                f"all {s3_n:,} <=3-col combos unique + {w4_n:,} shift-reduced 4-col MITM checks = 0 hits "
                f"-> all {c7:,} C({n},7) 7-subsets independent, mutation FAIL ({dt:.2f}s)",
                flush=True,
            )
        elif q == 2 and d == 9:
            half_n, cross_n, c8 = verify_gf4_d9_dc(H, qt["m"], qt["ell"], qt["b"], qt["lam"])
            dt = time.time() - t0
            print(
                f"[PASS] [[{n}, {k}, {d}]]_{q} (GF({Q}), r={r}): rank={rk}, H*H^H=0, shift_inv=OK, "
                f"all {half_n:,} half-block <=4-col combos unique & disjoint + {cross_n:,} shift-reduced cross checks = 0 hits "
                f"-> all {c8:,} C({n},8) 8-subsets independent, mutation FAIL ({dt:.2f}s)",
                flush=True,
            )
        elif q == 3 and d == 7:
            s3_n, c6 = verify_gf9_d7(H)
            dt = time.time() - t0
            print(
                f"[PASS] [[{n}, {k}, {d}]]_{q} (GF({Q}), r={r}): rank={rk}, H*H^H=0, shift_inv=OK, "
                f"all {s3_n:,} projective <=3-col combos unique -> all {c6:,} C({n},6) 6-subsets independent, "
                f"mutation FAIL ({dt:.2f}s)",
                flush=True,
            )
        elif q == 3 and d == 8:
            s3_n, w4_n, c7 = verify_gf9_d8_qt(H, qt["m"], qt["ell"], qt["b"], qt["lam"])
            dt = time.time() - t0
            print(
                f"[PASS] [[{n}, {k}, {d}]]_{q} (GF({Q}), r={r}): rank={rk}, H*H^H=0, shift_inv=OK, "
                f"all {s3_n:,} <=3-col combos unique + {w4_n:,} shift-reduced 4-col MITM checks = 0 hits "
                f"-> all {c7:,} C({n},7) 7-subsets independent, mutation FAIL ({dt:.2f}s)",
                flush=True,
            )
        else:
            raise ValueError(f"Unsupported parameters q={q}, d={d}")

    print(f"ALL {len(idx['codes'])}/{len(idx['codes'])} PURE HSO QUANTUM CODES EXHAUSTIVELY VERIFIED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

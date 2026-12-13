#!/usr/bin/env python3
"""Zero-dependency independent exhaustive verifier for Release #170.

Verifies all 7 explicit LCD codes (6 ternary Euclidean over GF(3) and 1 quaternary
Hermitian over GF(4)):
  1. Systematic generator matrix form G = [I_k | A] and zero zero-columns.
  2. Full generator rank k and nonsingular Gram matrix (G G^T over GF(3), G G^H over GF(4))
     with exact determinant matching codes/index.json.
  3. Exhaustive enumeration of all q^k codewords verifying minimum distance d, A_d,
     and the complete weight enumerator against codes/index.json.
  4. Negative mutation controls confirming that perturbed matrices fail verification.
"""

import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent
INDEX_PATH = ROOT / "codes" / "index.json"

MUL4 = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
CONJ4 = (0, 1, 3, 2)
INV4 = (0, 1, 3, 2)


def load_matrix(path: pathlib.Path, q: int):
    rows = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        row = [int(ch) for ch in s]
        for v in row:
            if not (0 <= v < q):
                raise ValueError(f"Invalid symbol {v} for GF({q}) in {path}")
        rows.append(row)
    return rows


def check_systematic_and_support(G, n, k):
    if len(G) != k or any(len(r) != n for r in G):
        return False, "dimension mismatch"
    for i in range(k):
        for j in range(k):
            if G[i][j] != (1 if i == j else 0):
                return False, f"not systematic at ({i},{j})"
    for j in range(n):
        if all(G[i][j] == 0 for i in range(k)):
            return False, f"zero column at {j}"
    return True, "ok"


def gram_rank_det_gf3(G):
    k, n = len(G), len(G[0])
    M = [[sum(G[i][t] * G[j][t] for t in range(n)) % 3 for j in range(k)] for i in range(k)]
    det = 1
    rank = 0
    for c in range(k):
        piv = -1
        for i in range(rank, k):
            if M[i][c] != 0:
                piv = i
                break
        if piv < 0:
            det = 0
            continue
        if piv != rank:
            M[rank], M[piv] = M[piv], M[rank]
            det = (3 - det) % 3
        pv = M[rank][c]
        det = (det * pv) % 3
        for i in range(rank + 1, k):
            f = M[i][c]
            if f:
                mult = (f * pv) % 3
                for j in range(c, k):
                    M[i][j] = (M[i][j] - mult * M[rank][j]) % 3
        rank += 1
    return rank, (det if rank == k else 0)


def gram_rank_det_gf4(G):
    k, n = len(G), len(G[0])
    M = [[0] * k for _ in range(k)]
    for i in range(k):
        for j in range(k):
            s = 0
            for t in range(n):
                s ^= MUL4[G[i][t]][CONJ4[G[j][t]]]
            M[i][j] = s
    det = 1
    rank = 0
    for c in range(k):
        piv = -1
        for i in range(rank, k):
            if M[i][c] != 0:
                piv = i
                break
        if piv < 0:
            det = 0
            continue
        if piv != rank:
            M[rank], M[piv] = M[piv], M[rank]
        pv = M[rank][c]
        det = MUL4[det][pv]
        inv = INV4[pv]
        for i in range(rank + 1, k):
            f = M[i][c]
            if f:
                mult = MUL4[f][inv]
                for j in range(c, k):
                    M[i][j] ^= MUL4[mult][M[rank][j]]
        rank += 1
    return rank, (det if rank == k else 0)


def exhaustive_we_gf3(G):
    k, n = len(G), len(G[0])
    r0, r1 = [], []
    for row in G:
        b0 = b1 = 0
        for j, v in enumerate(row):
            if v == 1:
                b0 |= (1 << j)
            elif v == 2:
                b1 |= (1 << j)
        r0.append(b0)
        r1.append(b1)
    full_mask = (1 << n) - 1
    counts = [0] * (n + 1)
    counts[0] = 1
    b0_list, b1_list = [0], [0]
    for i in range(k):
        rb0, rb1 = r0[i], r1[i]
        rbz = (~(rb0 | rb1)) & full_mask
        if i < k - 1:
            nb0, nb1 = list(b0_list), list(b1_list)
            for a0, a1 in zip(b0_list, b1_list):
                az = (~(a0 | a1)) & full_mask
                nb0.append((a0 & rbz) | (az & rb0) | (a1 & rb1))
                nb1.append((a1 & rbz) | (az & rb1) | (a0 & rb0))
                nb0.append((a0 & rbz) | (az & rb1) | (a1 & rb0))
                nb1.append((a1 & rbz) | (az & rb0) | (a0 & rb1))
            b0_list, b1_list = nb0, nb1
        else:
            for idx in range(len(b0_list)):
                a0, a1 = b0_list[idx], b1_list[idx]
                if idx > 0:
                    counts[(a0 | a1).bit_count()] += 1
                az = (~(a0 | a1)) & full_mask
                c0 = (a0 & rbz) | (az & rb0) | (a1 & rb1)
                c1 = (a1 & rbz) | (az & rb1) | (a0 & rb0)
                counts[(c0 | c1).bit_count()] += 1
                d0 = (a0 & rbz) | (az & rb1) | (a1 & rb0)
                d1 = (a1 & rbz) | (az & rb0) | (a0 & rb1)
                counts[(d0 | d1).bit_count()] += 1
    assert sum(counts) == 3 ** k
    d = min(w for w in range(1, n + 1) if counts[w] > 0)
    return d, counts[d], {str(w): c for w, c in enumerate(counts) if c > 0}


def exhaustive_we_gf4(G):
    k, n = len(G), len(G[0])
    rows_lo, rows_hi = [], []
    for row in G:
        lo = hi = 0
        for j, v in enumerate(row):
            if v & 1:
                lo |= (1 << j)
            if v & 2:
                hi |= (1 << j)
        rows_lo.append((lo, hi, hi ^ lo))
        rows_hi.append((hi, hi ^ lo, lo))
    counts = [0] * (n + 1)
    counts[0] = 1
    m_lo, m_hi = [0], [0]
    for i in range(2, k):
        l1, l2, l3 = rows_lo[i]
        h1, h2, h3 = rows_hi[i]
        nlo, nhi = list(m_lo), list(m_hi)
        for a, b in zip(m_lo, m_hi):
            nlo.append(a ^ l1); nhi.append(b ^ h1)
            nlo.append(a ^ l2); nhi.append(b ^ h2)
            nlo.append(a ^ l3); nhi.append(b ^ h3)
        m_lo, m_hi = nlo, nhi
    bases_x3 = [
        (rows_lo[0][0], rows_hi[0][0]),
        (rows_lo[0][0] ^ rows_lo[1][0], rows_hi[0][0] ^ rows_hi[1][0]),
        (rows_lo[0][0] ^ rows_lo[1][1], rows_hi[0][0] ^ rows_hi[1][1]),
        (rows_lo[0][0] ^ rows_lo[1][2], rows_hi[0][0] ^ rows_hi[1][2]),
        (rows_lo[1][0], rows_hi[1][0]),
    ]
    for bl, bh in bases_x3:
        for a, b in zip(m_lo, m_hi):
            counts[((a ^ bl) | (b ^ bh)).bit_count()] += 3
    for idx in range(1, len(m_lo)):
        counts[(m_lo[idx] | m_hi[idx]).bit_count()] += 1
    assert sum(counts) == 4 ** k
    d = min(w for w in range(1, n + 1) if counts[w] > 0)
    return d, counts[d], {str(w): c for w, c in enumerate(counts) if c > 0}


def verify_single_code(rec, G):
    n, k, q = rec["n"], rec["k"], rec["q"]
    ok, msg = check_systematic_and_support(G, n, k)
    if not ok:
        return False, msg
    if q == 3:
        rank, det = gram_rank_det_gf3(G)
        if rank != k or det != rec["gram_det"] or det == 0:
            return False, f"Gram check failed: rank={rank}/{k}, det={det} (expected {rec['gram_det']})"
        d, Ad, we = exhaustive_we_gf3(G)
    elif q == 4:
        rank, det = gram_rank_det_gf4(G)
        if rank != k or det != rec["gram_det"] or det == 0:
            return False, f"Hermitian Gram check failed: rank={rank}/{k}, det={det} (expected {rec['gram_det']})"
        d, Ad, we = exhaustive_we_gf4(G)
    else:
        return False, f"unsupported q={q}"
    if d != rec["d"] or Ad != rec["A_d"] or we != rec["weight_enumerator"]:
        return False, f"WE mismatch: got d={d}, A_d={Ad}; expected d={rec['d']}, A_d={rec['A_d']}"
    return True, f"[{n}, {k}, {d}]_{q} A_d={Ad} (proj={Ad // (q - 1)}) rank={rank}/{k} det={det}"


def main():
    index = json.loads(INDEX_PATH.read_text())
    codes = index["codes"]
    assert len(codes) == index["total_codes"] == 7

    for rec in codes:
        G = load_matrix(ROOT / rec["file"], rec["q"])
        ok, info = verify_single_code(rec, G)
        if not ok:
            print(f"FAIL {rec['id']}: {info}")
            sys.exit(1)
        print(f"PASS {rec['id']:15s}: {info}")

    # Negative mutation controls: perturb the last entry of a GF(3) code and the GF(4) code
    for target_idx in (0, -1):
        rec = codes[target_idx]
        G_mut = load_matrix(ROOT / rec["file"], rec["q"])
        G_mut[-1][-1] = (G_mut[-1][-1] + 1) % rec["q"]
        ok_mut, msg_mut = verify_single_code(rec, G_mut)
        if ok_mut:
            print(f"FAIL MUTATION CONTROL: perturbed {rec['id']} unexpectedly passed!")
            sys.exit(1)
        print(f"PASS MUTATION CONTROL ({rec['id']}): rejected as expected ({msg_mut})")

    print(f"ALL {len(codes)} CODES + MUTATION CONTROLS PASSED.")


if __name__ == "__main__":
    main()

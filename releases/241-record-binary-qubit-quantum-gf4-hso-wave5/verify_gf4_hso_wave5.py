#!/usr/bin/env python3
r"""
Standalone zero-dependency Python 3 verifier for VerifyHash Release #241:
  8 explicit pure GF(4) Hermitian self-orthogonal codes [[n, k, d]]_2
  + 3 single-step CRSS (1998) Theorem 6 corollaries.

Independently verifies for every explicit code (zero symmetry assumptions):
  1. Matrix dimensions r x n and GF(4) alphabet {0, 1, 2, 3}.
  2. Exact Hermitian self-orthogonality G * G^dagger == 0 over GF(4) (conj: x -> x^2).
  3. Exact row rank(G) == r over GF(4).
  4. Exact pure dual witness v* in C^{perp_H} \ C of exact Hamming weight d.
  5. Exact zero-symmetry lower bound d(C^{perp_H}) >= d via exact meet-in-the-middle
     syndrome enumeration over all nonzero dual vectors of weight <= d - 1.
  6. Exact MacWilliams dual weight enumerator cross-check for r <= 12.
  7. Fail-closed mutation control (perturbing one generator entry breaks HSO).
  8. Exact parameter derivation for all 3 single-step CRSS Theorem 6 corollaries.
"""
import json, pathlib, sys, time

MUL4 = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)
INV4  = (0, 1, 3, 2)
CONJ4 = (0, 1, 3, 2)


def load_mat(path: pathlib.Path):
    rows = []
    for ln in path.read_text().splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        rows.append([int(x) for x in s.split()])
    return rows


def verify_hso(G):
    r, n = len(G), len(G[0])
    for i in range(r):
        gi = G[i]
        for j in range(i, r):
            gj = G[j]
            acc = 0
            for c in range(n):
                acc ^= MUL4[gi[c]][CONJ4[gj[c]]]
            if acc != 0:
                return False
    return True


def rank_gf4(rows):
    A = [list(row) for row in rows]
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
        inv = INV4[A[rk][c]]
        if inv != 1:
            A[rk] = [MUL4[x][inv] for x in A[rk]]
        prow = A[rk]
        for i in range(rk + 1, m):
            f = A[i][c]
            if f:
                ri = A[i]
                for j in range(c, n):
                    ri[j] ^= MUL4[f][prow[j]]
        rk += 1
    return rk


def verify_witness(G, wit, expected_d):
    r, n = len(G), len(G[0])
    if len(wit) != expected_d:
        return False, "witness weight mismatch"
    seen = set()
    v = [0] * n
    for col, val in wit:
        if not (0 <= col < n) or val not in (1, 2, 3) or col in seen:
            return False, "invalid witness support"
        seen.add(col)
        v[col] = val
    for i in range(r):
        acc = 0
        gi = G[i]
        for col, val in wit:
            acc ^= MUL4[gi[col]][CONJ4[val]]
        if acc != 0:
            return False, "witness not in Hermitian dual"
    if rank_gf4(G + [v]) != r + 1:
        return False, "witness is in C (not pure)"
    return True, "ok"


def build_col_syndromes(G):
    """Pack each column g_c and its multiples 1*g_c, w*g_c, w^2*g_c into 64-bit ints (lo | hi<<32)."""
    r, n = len(G), len(G[0])
    assert r <= 31
    s1, s2, s3 = [], [], []
    for c in range(n):
        lo = hi = 0
        for i in range(r):
            v = G[i][c]
            if v & 1:
                lo |= 1 << i
            if v & 2:
                hi |= 1 << i
        xh = lo ^ hi
        s1.append(lo | (hi << 32))
        s2.append(hi | (xh << 32))
        s3.append(xh | (lo << 32))
    return s1, s2, s3


def exact_mitm_d_gt(G, w_max):
    """
    Exact zero-symmetry meet-in-the-middle syndrome check proving d(C^{perp_H}) > w_max.
    Scales every nonzero syndrome s by the inverse of its first nonzero GF(4) entry,
    reducing scalar multiples to a single representative. A nonzero dual vector of weight
    <= 2t exists iff some normalized weight-<=t vector has syndrome 0 or two distinct
    normalized weight-<=t vectors share the same scaled syndrome. When w_max = 2t + 1,
    all weight-(t+1) normalized vectors are additionally queried against the weight-<=t set.
    """
    n = len(G[0])
    s1, s2, s3 = build_col_syndromes(G)
    t = w_max // 2
    MASK32 = 0xFFFFFFFF

    def norm_syn(s):
        lo = s & MASK32
        hi = s >> 32
        nz = lo | hi
        if nz == 0:
            return 0
        lsb = nz & -nz
        f = (1 if (lo & lsb) else 0) | (2 if (hi & lsb) else 0)
        if f == 1:
            return s
        if f == 2:
            return (lo ^ hi) | (lo << 32)
        return hi | ((lo ^ hi) << 32)

    table = set()
    # Weight 1
    for c0 in range(n):
        k = norm_syn(s1[c0])
        if k == 0 or k in table:
            return False
        table.add(k)
    # Weight 2
    if t >= 2:
        for c0 in range(n - 1):
            a0 = s1[c0]
            for c1 in range(c0 + 1, n):
                for sc in (s1[c1], s2[c1], s3[c1]):
                    k = norm_syn(a0 ^ sc)
                    if k == 0 or k in table:
                        return False
                    table.add(k)
    # Weight 3
    if t >= 3:
        for c0 in range(n - 2):
            a0 = s1[c0]
            for c1 in range(c0 + 1, n - 1):
                for sc1 in (s1[c1], s2[c1], s3[c1]):
                    a1 = a0 ^ sc1
                    for c2 in range(c1 + 1, n):
                        k = norm_syn(a1 ^ s1[c2])
                        if k == 0 or k in table:
                            return False
                        table.add(k)
                        k = norm_syn(a1 ^ s2[c2])
                        if k == 0 or k in table:
                            return False
                        table.add(k)
                        k = norm_syn(a1 ^ s3[c2])
                        if k == 0 or k in table:
                            return False
                        table.add(k)
    # Weight 4 (exact for w_max == 8, proving d_perp >= 9!)
    if t >= 4:
        for c0 in range(n - 3):
            a0 = s1[c0]
            for c1 in range(c0 + 1, n - 2):
                for sc1 in (s1[c1], s2[c1], s3[c1]):
                    a1 = a0 ^ sc1
                    for c2 in range(c1 + 1, n - 1):
                        for sc2 in (s1[c2], s2[c2], s3[c2]):
                            a2 = a1 ^ sc2
                            for c3 in range(c2 + 1, n):
                                k = norm_syn(a2 ^ s1[c3])
                                if k == 0 or k in table:
                                    return False
                                table.add(k)
                                k = norm_syn(a2 ^ s2[c3])
                                if k == 0 or k in table:
                                    return False
                                table.add(k)
                                k = norm_syn(a2 ^ s3[c3])
                                if k == 0 or k in table:
                                    return False
                                table.add(k)

    if w_max % 2 == 0:
        return True

    # Odd w_max = 2t + 1: query all normalized weight-(t+1) vectors against table
    if t == 2:
        # Query weight 3 (w_max == 5, proving d_perp >= 6)
        for c0 in range(n - 2):
            a0 = s1[c0]
            for c1 in range(c0 + 1, n - 1):
                for sc1 in (s1[c1], s2[c1], s3[c1]):
                    a1 = a0 ^ sc1
                    for c2 in range(c1 + 1, n):
                        if norm_syn(a1 ^ s1[c2]) in table:
                            return False
                        if norm_syn(a1 ^ s2[c2]) in table:
                            return False
                        if norm_syn(a1 ^ s3[c2]) in table:
                            return False
        return True
    raise ValueError(f"Unsupported odd w_max={w_max}")


def exact_macwilliams_small_r(G):
    """Exact MacWilliams transform over GF(4) for r <= 12 (independent cross-check)."""
    import math
    r, n = len(G), len(G[0])
    rlo = [0] * r
    rhi = [0] * r
    for i in range(r):
        lo = hi = 0
        for c in range(n):
            v = G[i][c]
            if v & 1:
                lo |= 1 << c
            if v & 2:
                hi |= 1 << c
        rlo[i], rhi[i] = lo, hi
    A = [0] * (n + 1)
    A[0] = 1
    # Enumerate scalar-normalized codewords (first nonzero coeff = 1)
    def dfs(idx, lo, hi, started):
        if idx == r:
            if started:
                A[(lo | hi).bit_count()] += 3
            return
        dfs(idx + 1, lo, hi, started)
        a, b = rlo[idx], rhi[idx]
        dfs(idx + 1, lo ^ a, hi ^ b, True)
        if started:
            dfs(idx + 1, lo ^ b, hi ^ a ^ b, True)
            dfs(idx + 1, lo ^ a ^ b, hi ^ a, True)
    dfs(0, 0, 0, False)
    assert sum(A) == 4 ** r
    denom = 4 ** r
    for k in range(1, n + 1):
        tot = 0
        for i, Ai in enumerate(A):
            if not Ai:
                continue
            K = 0
            for j in range(k + 1):
                if j <= i and k - j <= n - i:
                    term = (3 ** (k - j)) * math.comb(i, j) * math.comb(n - i, k - j)
                    K = K - term if (j & 1) else K + term
            tot += Ai * K
        if tot != 0:
            assert tot > 0 and tot % denom == 0
            return k, tot // denom
    return n + 1, 0


def main():
    t0 = time.time()
    root = pathlib.Path(__file__).resolve().parent
    idx = json.loads((root / "codes" / "index.json").read_text())
    explicit = idx["explicit_codes"]
    corols = idx["corollaries"]
    by_id = {}

    print(f"Verifying {len(explicit)} explicit GF(4) HSO codes + {len(corols)} single-step CRSS corollaries...")
    for entry in explicit:
        cid = entry["code_id"]
        n, k, r, d = entry["n"], entry["k"], entry["r"], entry["d"]
        G = load_mat(root / entry["file"])
        assert len(G) == r and all(len(row) == n for row in G), f"{cid}: shape mismatch"
        assert n - 2 * r == k, f"{cid}: k != n - 2r"
        assert all(v in (0, 1, 2, 3) for row in G for v in row), f"{cid}: non-GF(4) entry"
        assert verify_hso(G), f"{cid}: G * G^dagger != 0"
        assert rank_gf4(G) == r, f"{cid}: rank < r"

        ok_w, msg_w = verify_witness(G, entry["pure_dual_witness"], d)
        assert ok_w, f"{cid}: witness failed: {msg_w}"

        t1 = time.time()
        assert exact_mitm_d_gt(G, d - 1), f"{cid}: zero-symmetry MITM found dual codeword of weight < {d}"
        mw_note = ""
        if r <= 12:
            mw_d, mw_Ad = exact_macwilliams_small_r(G)
            assert mw_d == d, f"{cid}: MacWilliams d={mw_d} != {d}"
            assert mw_Ad == entry["A_d_dual"], f"{cid}: MacWilliams A_d={mw_Ad} != {entry['A_d_dual']}"
            mw_note = f", MacWilliams A_{d}={mw_Ad}"

        # Fail-closed mutation control: flip one entry in G -> must break HSO
        G_mut = [list(row) for row in G]
        G_mut[0][0] ^= 1
        assert not verify_hso(G_mut), f"{cid}: mutation control unexpectedly passed HSO!"

        dt = time.time() - t1
        by_id[cid] = entry
        print(f"  [PASS] {cid:18s} | [[{n:2d},{k:2d},{d}]]_2 (r={r:2d}, pure) | HSO=OK rk={r} "
              f"MITM(w<={d-1})=EXACT{mw_note} wit=OK mut=FAIL_OK ({dt:.2f}s)")

    for cor in corols:
        parent = by_id[cor["parent_code_id"]]
        op = cor["operation"]
        if op == "lengthen":
            assert parent["k"] > 0
            assert cor["n"] == parent["n"] + 1 and cor["k"] == parent["k"] and cor["d_lower_bound"] == parent["d"]
        elif op == "subcode":
            assert parent["k"] > 1 and parent["pure"]
            assert cor["n"] == parent["n"] and cor["k"] == parent["k"] - 1 and cor["d_lower_bound"] == parent["d"]
        else:
            raise AssertionError(f"Unknown op {op}")
        print(f"  [PASS] COROLLARY {cor['quantum_parameters']:15s} | via {op}({parent['quantum_parameters']})")

    print(f"\nALL {len(explicit)} EXPLICIT CODES + {len(corols)} COROLLARIES VERIFIED (100% ZERO-SYMMETRY EXACT) in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()

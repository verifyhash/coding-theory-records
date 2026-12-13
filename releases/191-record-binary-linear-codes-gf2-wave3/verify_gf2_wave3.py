#!/usr/bin/env python3
"""Standalone zero-dependency verifier for 11 record binary linear codes over GF(2).

Independently:
  1. Reconstructs all three algebraic parent codes from scratch over GF(2^8) and GF(2)[x]/(x^127+1):
     - C1 = Gamma(L, (x^16 + x)^6) = [240, 21, 104]_2 (Carrasquillo-Lopez et al., arXiv:2010.07278)
     - C2 = Gamma(L, x^72 + x^52 + x^42 + x^32 + x^22 + x^2) = [240, 23, 90]_2 (and canonical
       intermediate codes M_1, M_omega defined by the degree-11 Goppa syndrome S_11 in F_4)
     - C_Chen = [256, 23, 104]_2 8-divisible Construction-XX 2-quasi-cyclic code (Eric Z. Chen, 2006)
  2. Rebuilds all 11 codes from their algebraic recipes and checks exact RREF identity against codes/*.txt.
  3. Checks full rank k, zero all-zero columns (non-degeneracy), and exact exhaustive minimum distance d,
     multiplicity A_d, maximum weight max_w, and even-weight parity over all 2^k - 1 nonzero codewords.
  4. Executes 3 fail-closed negative mutation controls (one per parent family).
"""
import json
import pathlib
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parent
CODES_DIR = ROOT / "codes"

PRIM = 0x11D
EXP_T = [0] * 512
LOG_T = [0] * 256
_x = 1
for _i in range(255):
    EXP_T[_i] = EXP_T[_i + 255] = _x
    LOG_T[_x] = _i
    _x <<= 1
    if _x & 0x100:
        _x ^= PRIM


def gmul(a: int, b: int) -> int:
    return 0 if (a == 0 or b == 0) else EXP_T[LOG_T[a] + LOG_T[b]]


def gpow(a: int, e: int) -> int:
    return (1 if e == 0 else 0) if a == 0 else EXP_T[(LOG_T[a] * e) % 255]


def ginv(a: int) -> int:
    return EXP_T[255 - LOG_T[a]]


def eval_g1(a: int) -> int:
    return gpow(a, 96) ^ gpow(a, 66) ^ gpow(a, 36) ^ gpow(a, 6)


def eval_g2(a: int) -> int:
    return gpow(a, 72) ^ gpow(a, 52) ^ gpow(a, 42) ^ gpow(a, 32) ^ gpow(a, 22) ^ gpow(a, 2)


def rref_gf2(rows: list[int], n: int) -> list[int]:
    mat = list(rows)
    k = len(mat)
    r = 0
    for col in range(n):
        if r == k:
            break
        piv = -1
        for i in range(r, k):
            if (mat[i] >> col) & 1:
                piv = i
                break
        if piv == -1:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        for i in range(k):
            if i != r and ((mat[i] >> col) & 1):
                mat[i] ^= mat[r]
        r += 1
    return [row for row in mat if row != 0]


def nullspace_gf2(h_rows: list[int], n: int) -> list[int]:
    R = rref_gf2(h_rows, n)
    piv_cols = []
    piv_map = {}
    for row in R:
        lsb = (row & -row).bit_length() - 1
        piv_cols.append(lsb)
        piv_map[lsb] = row
    piv_set = set(piv_cols)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = 1 << fc
        for pc in piv_cols:
            if (piv_map[pc] >> fc) & 1:
                vec |= 1 << pc
        basis.append(vec)
    return rref_gf2(basis, n)


def build_goppa(L: list[int], eval_g, deg: int) -> list[int]:
    n = len(L)
    invs = [ginv(eval_g(a)) for a in L]
    pows = [1] * n
    h_rows = []
    for _ in range(deg):
        for bit in range(8):
            row = 0
            for i in range(n):
                if (gmul(pows[i], invs[i]) >> bit) & 1:
                    row |= 1 << i
            h_rows.append(row)
        for i in range(n):
            pows[i] = gmul(pows[i], L[i])
    return nullspace_gf2(h_rows, n)


def syndrome_s11(row: int, L: list[int]) -> int:
    s = 0
    for i, a in enumerate(L):
        if (row >> i) & 1:
            s ^= gmul(gpow(a, 11), ginv(eval_g1(a)))
    return s


def shorten_cols(rows: list[int], n: int, cols: list[int]) -> tuple[list[int], int]:
    cur = list(rows)
    cur_n = n
    for col in sorted(cols, reverse=True):
        piv = next((i for i, r in enumerate(cur) if (r >> col) & 1), -1)
        assert piv != -1
        pr = cur[piv]
        nxt = []
        for i, r in enumerate(cur):
            if i == piv:
                continue
            if (r >> col) & 1:
                r ^= pr
            lo = r & ((1 << col) - 1)
            hi = r >> (col + 1)
            nxt.append(lo | (hi << col))
        cur = nxt
        cur_n -= 1
    return rref_gf2(cur, cur_n), cur_n


def puncture_cols(rows: list[int], n: int, del_cols: list[int]) -> tuple[list[int], int]:
    dset = set(del_cols)
    keep = [c for c in range(n) if c not in dset]
    out = []
    for r in rows:
        nr = 0
        for j, c in enumerate(keep):
            if (r >> c) & 1:
                nr |= 1 << j
        out.append(nr)
    return rref_gf2(out, len(keep)), len(keep)


def extend_parity(rows: list[int], n: int) -> tuple[list[int], int]:
    return rref_gf2([(r | (1 << n)) if (r.bit_count() & 1) else r for r in rows], n + 1), n + 1


def cx_punctured(base_c1: list[int], coset_v: int, tail_m: int, del_cols: list[int]) -> tuple[list[int], int]:
    dset = set(del_cols)
    keep = [c for c in range(240) if c not in dset]
    def punc_one(r: int) -> int:
        nr = 0
        for j, c in enumerate(keep):
            if (r >> c) & 1:
                nr |= 1 << j
        return nr
    p_c1 = [punc_one(r) for r in base_c1]
    tail_mask = ((1 << tail_m) - 1) << len(keep)
    p_v = punc_one(coset_v) | tail_mask
    n_out = len(keep) + tail_m
    return rref_gf2(p_c1 + [p_v], n_out), n_out


def qc2_basis(p1_exps: list[int], p2_exps: list[int], m: int = 127) -> list[int]:
    a = sum(1 << e for e in p1_exps)
    b = sum(1 << e for e in p2_exps)
    mask = (1 << m) - 1
    rows = []
    for _ in range(m):
        rows.append(a | (b << m))
        a = ((a << 1) | (a >> (m - 1))) & mask
        b = ((b << 1) | (b >> (m - 1))) & mask
    return rref_gf2(rows, 2 * m)


def in_span_rref(vec: int, basis: list[int]) -> bool:
    x = vec
    for b in basis:
        lsb = (b & -b).bit_length() - 1
        if (x >> lsb) & 1:
            x ^= b
    return x == 0


def load_code_txt(path: pathlib.Path) -> tuple[list[int], int]:
    rows = []
    n = None
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        if n is None:
            n = len(s)
        assert len(s) == n
        r = 0
        for i, ch in enumerate(s):
            if ch == "1":
                r |= 1 << i
            elif ch != "0":
                raise ValueError(f"Invalid bit character {ch!r}")
        rows.append(r)
    assert n is not None
    return rows, n


def exhaustive_weight_stats(rows: list[int], n: int) -> tuple[int, int, int, bool]:
    """Exact exhaustive Gray-code enumeration of all 2^k - 1 nonzero codewords."""
    k = len(rows)
    # Chunk into low 10-bit Gray-code block for speed in pure Python
    lo = min(k, 10)
    hi = k - lo
    lo_rows = rows[:lo]
    hi_rows = rows[lo:]

    # Precompute 2^lo Gray steps
    lo_flips = [lo_rows[(s & -s).bit_length() - 1] for s in range(1, 1 << lo)]
    # Precompute 2^lo block vectors
    block = [0] * (1 << lo)
    cur = 0
    for idx, f in enumerate(lo_flips, 1):
        cur ^= f
        block[idx] = cur

    min_w = n + 1
    A_d = 0
    max_w = 0
    odd_seen = False

    # Outer Gray code over hi bits
    base = 0
    for h_step in range(1 << hi):
        if h_step > 0:
            base ^= hi_rows[(h_step & -h_step).bit_length() - 1]
        start = 1 if h_step == 0 else 0
        for j in range(start, 1 << lo):
            w = (base ^ block[j]).bit_count()
            if w & 1:
                odd_seen = True
            if w < min_w:
                min_w = w
                A_d = 1
            elif w == min_w:
                A_d += 1
            if w > max_w:
                max_w = w
    return min_w, A_d, max_w, (not odd_seen)


def main() -> int:
    t0 = time.perf_counter()
    idx = json.loads((CODES_DIR / "index.json").read_text())

    # 1. Reconstruct algebraic parents
    F16 = {a for a in range(256) if (gpow(a, 16) ^ a) == 0}
    L240 = [a for a in range(256) if a not in F16]
    assert L240 == idx["goppa_support_L"], "Support L mismatch with index.json"

    C1 = build_goppa(L240, eval_g1, 96)
    C2 = build_goppa(L240, eval_g2, 72)
    assert len(C1) == 21 and len(C2) == 23

    omega = idx["goppa_omega"]
    assert omega == EXP_T[85] == 214
    non_c1 = [r for r in C2 if syndrome_s11(r, L240) != 0]
    b_a = non_c1[0]
    s_a = syndrome_s11(b_a, L240)
    b_b = next(r for r in non_c1[1:] if syndrome_s11(r, L240) != s_a)
    coset_map = {}
    for mask in range(1, 4):
        v = (b_a if (mask & 1) else 0) ^ (b_b if (mask & 2) else 0)
        coset_map[syndrome_s11(v, L240)] = v
    vec_s1 = coset_map[1]
    vec_sw = coset_map[omega]

    cp = idx["chen_256_23_polynomials"]
    QC_C2 = qc2_basis(cp["c2_p1"], cp["c2_p2"])
    QC_C3 = qc2_basis(cp["c3_p1"], cp["c3_p2"])
    e_c2 = next(v for v in QC_C2 if not in_span_rref(v, QC_C3))
    e_c3 = next(v for v in QC_C3 if not in_span_rref(v, QC_C2))
    QC_C0 = rref_gf2([v if in_span_rref(v, QC_C3) else (v ^ e_c2) for v in QC_C2], 254)
    C_CHEN = rref_gf2(QC_C0 + [e_c2 | (1 << 254), e_c3 | (1 << 255)], 256)
    assert len(C_CHEN) == 23

    print(f"[INFO] Reconstructed algebraic parents C1[240,21], C2[240,23], C_Chen[256,23] in {time.perf_counter()-t0:.2f}s")

    # 2. Verify every released code
    codes = idx["codes"]
    assert len(codes) == idx["num_codes"] == 11
    for rec in codes:
        rows, n = load_code_txt(CODES_DIR / rec["file"])
        k = len(rows)
        assert n == rec["n"] and k == rec["k"], f"Shape mismatch in {rec['file']}"

        # Rebuild from recipe and compare exact RREF
        fam = rec["family"]
        if fam == "goppa_shortened_punctured":
            sh, sh_n = shorten_cols(C1, 240, rec["shorten_cols"])
            rebuilt, rn = puncture_cols(sh, sh_n, rec["puncture_cols"])
            if rec["extended"]:
                rebuilt, rn = extend_parity(rebuilt, rn)
        elif fam == "goppa_construction_x_punctured":
            cv = vec_s1 if rec["coset"].startswith("M_1") else vec_sw
            rebuilt, rn = cx_punctured(C1, cv, rec["tail_len"], rec["puncture_cols"])
            if rec["extended"]:
                rebuilt, rn = extend_parity(rebuilt, rn)
        elif fam == "chen_qc_punctured":
            rebuilt, rn = puncture_cols(C_CHEN, 256, rec["puncture_cols"])
            if rec["extended"]:
                rebuilt, rn = extend_parity(rebuilt, rn)
        else:
            raise ValueError(f"Unknown family {fam}")

        assert rn == n and rref_gf2(rows, n) == rebuilt, f"Algebraic reconstruction mismatch on {rec['file']}"

        # Full rank & non-degeneracy (no all-zero columns)
        assert len(rref_gf2(rows, n)) == k, f"Rank deficit on {rec['file']}"
        col_or = 0
        for r in rows:
            col_or |= r
        assert col_or == (1 << n) - 1, f"Degenerate all-zero column found in {rec['file']}"

        # Exact exhaustive minimum distance over all 2^k - 1 nonzero codewords
        tc = time.perf_counter()
        d, A_d, max_w, even_w = exhaustive_weight_stats(rows, n)
        dt = time.perf_counter() - tc
        assert d == rec["d"], f"{rec['file']}: d={d} != {rec['d']}"
        assert A_d == rec["A_d"], f"{rec['file']}: A_d={A_d} != {rec['A_d']}"
        assert max_w == rec["max_w"], f"{rec['file']}: max_w={max_w} != {rec['max_w']}"
        assert even_w == rec["even_weight"], f"{rec['file']}: even={even_w} != {rec['even_weight']}"
        assert rec["d"] > rec["codetables_lb"] and rec["d"] <= rec["codetables_ub"]
        assert rec["gain"] == rec["d"] - rec["codetables_lb"]
        print(
            f"[PASS] {rec['file']:20s} [{n},{k},{d}] A_d={A_d:<5d} max_w={max_w} "
            f"even={str(even_w):<5s} (ct={rec['codetables_lb']}..{rec['codetables_ub']}, +{rec['gain']}) [{dt:.2f}s]"
        )

    # 3. Three fail-closed negative mutation controls (one per parent family)
    # Control 1 (Goppa shortened/punctured): flip 1 bit in last row of [227,17,97]
    r0, n0 = load_code_txt(CODES_DIR / codes[0]["file"])
    r0[-1] ^= 1 << (n0 - 1)
    d_m, ad_m, mw_m, _ = exhaustive_weight_stats(r0, n0)
    assert (d_m, ad_m, mw_m) != (codes[0]["d"], codes[0]["A_d"], codes[0]["max_w"]), "Control 1 failed!"
    print(f"[PASS] Negative control 1 (1-bit mutation on {codes[0]['file']} detected: d={d_m}, A_d={ad_m})")

    # Control 2 (Construction-X nested Goppa): drop 1 bit on row 0 of [244,22,97] -> RREF mismatch
    r4, n4 = load_code_txt(CODES_DIR / codes[4]["file"])
    r4_mut = list(r4)
    r4_mut[0] ^= 1 << (n4 - 1)
    assert rref_gf2(r4_mut, n4) != rref_gf2(r4, n4), "Control 2 failed!"
    print(f"[PASS] Negative control 2 (1-bit mutation on {codes[4]['file']} detected by RREF check)")

    # Control 3 (Chen 2-QC): duplicate row 0 onto row 1 of [248,23,97] -> rank deficit
    r9, n9 = load_code_txt(CODES_DIR / codes[9]["file"])
    r9_mut = list(r9)
    r9_mut[1] = r9_mut[0]
    assert len(rref_gf2(r9_mut, n9)) < codes[9]["k"], "Control 3 failed!"
    print(f"[PASS] Negative control 3 (rank-drop mutation on {codes[9]['file']} detected)")

    print(f"\nALL {len(codes)}/11 CODES EXHAUSTIVELY VERIFIED + 3/3 NEGATIVE CONTROLS PASSED in {time.perf_counter()-t0:.2f}s!")
    return 0


if __name__ == "__main__":
    sys.exit(main())

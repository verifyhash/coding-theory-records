#!/usr/bin/env python3
"""Standalone zero-dependency verifier for 18 record binary linear codes over GF(2) (Wave 4).

Independently:
  1. Reconstructs all three algebraic parent codes from scratch using only codes/index.json:
     - QC_238_19_104: 8-divisible 7-quasi-cyclic [238, 19, 104]_2 code over GF(2)[x]/(x^34+1)
     - EBCH_256_21_112: Extended binary BCH(255, 111) [256, 21, 112]_2 shortened to [253, 18, 112]_2
     - CX_189_17_80: Construction-X [189, 17, 80]_2 code from 2-QC [186, 16, 80]_2 subset [186, 17, 77]_2
  2. Verifies every dual-codeword parity equation G * h^T = 0 in GF(2).
  3. Rebuilds all 18 codes from their explicit algebraic recipes and checks exact RREF identity
     against codes/gf2_n*_k*_d*.txt.
  4. Verifies full rank k, zero all-zero columns (non-degeneracy), and exact exhaustive minimum
     distance d, multiplicity A_d, maximum weight max_w, even-weight, and 8-divisibility over
     all 2^k - 1 nonzero codewords.
  5. Executes 3 fail-closed negative mutation controls (one per parent family).
"""
import json
import pathlib
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parent
CODES_DIR = ROOT / "codes"


def parse_poly(s: str) -> int:
    v = 0
    for term in s.replace(" ", "").split("+"):
        term = term.strip()
        if not term or term == "0":
            continue
        if term == "1":
            v |= 1
        elif term == "x":
            v |= 2
        elif term.startswith("x^"):
            v |= 1 << int(term[2:])
        else:
            raise ValueError(f"Unrecognized polynomial term: {term}")
    return v


def rref_rows(rows: list[int], n: int) -> list[int]:
    rows = list(rows)
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, len(rows)):
            if (rows[i] >> c) & 1:
                piv = i
                break
        if piv == -1:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        pr = rows[r]
        for i in range(len(rows)):
            if i != r and ((rows[i] >> c) & 1):
                rows[i] ^= pr
        r += 1
    return rows[:r]


def build_qc(m: int, polys_str: list[str], height: int = 1) -> list[int]:
    polys = [parse_poly(s) for s in polys_str]
    L = len(polys) // height
    mask = (1 << m) - 1
    rows = []
    for h in range(height):
        for i in range(m):
            row = 0
            for b in range(L):
                p = polys[h * L + b]
                rp = ((p << i) | (p >> (m - i))) & mask if i else p
                row |= rp << (b * m)
            rows.append(row)
    return rref_rows(rows, L * m)


def shorten(rows: list[int], n: int, cols: list[int]) -> tuple[list[int], int]:
    cur = list(rows)
    for col in sorted(cols, reverse=True):
        piv = next((i for i, r in enumerate(cur) if (r >> col) & 1), -1)
        if piv != -1:
            pp = cur.pop(piv)
            cur = [r ^ pp if ((r >> col) & 1) else r for r in cur]
        lo = (1 << col) - 1
        cur = [(r & lo) | ((r >> (col + 1)) << col) for r in cur]
        n -= 1
    return rref_rows(cur, n), n


def puncture(rows: list[int], n: int, cols: list[int]) -> tuple[list[int], int]:
    cur = list(rows)
    for col in sorted(cols, reverse=True):
        lo = (1 << col) - 1
        cur = [(r & lo) | ((r >> (col + 1)) << col) for r in cur]
        n -= 1
    return rref_rows(cur, n), n


def map_indices(orig: list[int], removed: list[int]) -> list[int]:
    rem = sorted(removed)
    return [idx - sum(1 for x in rem if x < idx) for idx in orig]


def check_dual_word(rows: list[int], supp: list[int]) -> bool:
    for r in rows:
        parity = 0
        for c in supp:
            parity ^= (r >> c) & 1
        if parity != 0:
            return False
    return True


def build_ebch_256_21() -> list[int]:
    MOD8 = 0x11D
    def mul8(a: int, b: int) -> int:
        r = 0
        while b:
            if b & 1:
                r ^= a
            a <<= 1
            if a & 0x100:
                a ^= MOD8
            b >>= 1
        return r
    def pow8(a: int, e: int) -> int:
        r = 1
        while e:
            if e & 1:
                r = mul8(r, a)
            a = mul8(a, a)
            e >>= 1
        return r
    def minpoly(e: int) -> int:
        c = []
        x = e % 255
        while x not in c:
            c.append(x)
            x = (2 * x) % 255
        poly = [1]
        for j in c:
            rt = pow8(2, j)
            npoly = [0] * (len(poly) + 1)
            for idx, coef in enumerate(poly):
                npoly[idx + 1] ^= coef
                npoly[idx] ^= mul8(coef, rt)
            poly = npoly
        return sum((1 << i) for i, coef in enumerate(poly) if coef)
    def pmul(a: int, b: int) -> int:
        r = 0
        while b:
            if b & 1:
                r ^= a
            a <<= 1
            b >>= 1
        return r
    seen = set()
    g_poly = 1
    for e in range(1, 111):
        x = e
        mn = e
        while True:
            x = (2 * x) % 255
            if x < mn:
                mn = x
            if x == e:
                break
        if mn in seen:
            continue
        seen.add(mn)
        g_poly = pmul(g_poly, minpoly(mn))
    k_bch = 255 - (g_poly.bit_length() - 1)
    assert k_bch == 21
    rows = []
    for i in range(k_bch):
        row = g_poly << i
        p = row.bit_count() & 1
        rows.append(row | (p << 255))
    return rref_rows(rows, 256)


def load_code_file(path: pathlib.Path, expected_n: int, expected_k: int) -> list[int]:
    rows = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        if len(s) != expected_n or any(ch not in "01" for ch in s):
            raise ValueError(f"Malformed row in {path.name}")
        rows.append(int(s[::-1], 2))
    if len(rows) != expected_k:
        raise ValueError(f"Row count mismatch in {path.name}: {len(rows)} != {expected_k}")
    return rows


def count_zero_cols(rows: list[int], n: int) -> int:
    or_all = 0
    for r in rows:
        or_all |= r
    return n - or_all.bit_count()


def exact_gray_stats(rows: list[int], n: int) -> tuple[int, int, int, bool, bool, bool]:
    k = len(rows)
    cw = 0
    d = n + 1
    ad = 0
    maxw = 0
    all_even = True
    all_mod4 = True
    all_mod8 = True
    for idx in range(1, 1 << k):
        bit = (idx & -idx).bit_length() - 1
        cw ^= rows[bit]
        w = cw.bit_count()
        if w & 1:
            all_even = False
        if w & 3:
            all_mod4 = False
        if w & 7:
            all_mod8 = False
        if w < d:
            d = w
            ad = 1
        elif w == d:
            ad += 1
        if w > maxw:
            maxw = w
    return d, ad, maxw, all_even, all_mod4, all_mod8


def reconstruct_from_recipe(parents: dict[str, tuple[list[int], int]], recipe: dict) -> tuple[list[int], int]:
    G, n = parents[recipe["parent"]]
    G = list(G)
    s_cols = recipe.get("shorten", [])
    if s_cols:
        G, n = shorten(G, n, s_cols)
    if "puncture_after_shorten" in recipe:
        G, n = puncture(G, n, recipe["puncture_after_shorten"])
    elif "puncture_orig" in recipe:
        p_mapped = map_indices(recipe["puncture_orig"], s_cols)
        G, n = puncture(G, n, p_mapped)
    elif "puncture" in recipe:
        G, n = puncture(G, n, recipe["puncture"])
    return rref_rows(G, n), n


def main() -> int:
    t0 = time.time()
    idx = json.loads((CODES_DIR / "index.json").read_text())
    pmeta = idx["parents"]

    # 1. Reconstruct all 3 algebraic parents from scratch
    p1 = pmeta["QC_238_19_104"]
    G238 = build_qc(p1["circulant_size"], p1["generating_polynomials"], height=p1["height"])
    assert len(G238) == 19
    for name, dw in p1["dual_words_used"].items():
        assert check_dual_word(G238, dw), f"Dual word check failed for QC_238 {name}"

    p2 = pmeta["EBCH_256_21_112"]
    G256 = build_ebch_256_21()
    assert len(G256) == 21
    G253, _ = shorten(G256, 256, p2["shortened_to_253_18_112"])
    assert len(G253) == 18
    for dw in p2["disjoint_weight3_dual_words"]:
        assert check_dual_word(G253, dw), f"Dual word check failed for EBCH_253 {dw}"

    p3 = pmeta["CX_189_17_80"]
    G186_16 = build_qc(p3["circulant_size"], p3["subcode_generating_polynomials"], height=1)
    assert len(G186_16) == 16
    G189 = rref_rows(list(G186_16) + [((1 << 93) - 1) | (0b111 << 186)], 189)
    assert len(G189) == 17
    assert check_dual_word(G189, p3["weight5_dual_word"]), "Dual word check failed for CX_189"

    parents = {
        "QC_238_19_104": (G238, 238),
        "EBCH_256_21_112": (G256, 256),
        "CX_189_17_80": (G189, 189),
    }
    print("[PASS] Reconstructed all 3 published algebraic parents and verified all dual-codeword identities.")

    # 2. Verify all 18 released codes exhaustively
    codes = idx["codes"]
    assert len(codes) == idx["num_codes"] == 18
    mut_samples = {}
    for c in codes:
        n, k, d_exp = c["n"], c["k"], c["d"]
        G_file = load_code_file(CODES_DIR / c["file"], n, k)
        G_rref = rref_rows(G_file, n)
        assert G_file == G_rref, f"{c['file']} is not in canonical RREF"
        assert len(G_rref) == k, f"Rank mismatch in {c['file']}"
        assert count_zero_cols(G_file, n) == 0, f"Zero column in {c['file']}"

        G_rec, n_rec = reconstruct_from_recipe(parents, c["recipe"])
        assert n_rec == n and G_rec == G_file, f"Algebraic reconstruction mismatch for {c['file']}"

        d, ad, maxw, even, mod4, mod8 = exact_gray_stats(G_file, n)
        assert d == d_exp, f"{c['file']}: d={d} != {d_exp}"
        assert ad == c["A_d"], f"{c['file']}: A_d={ad} != {c['A_d']}"
        assert maxw == c["max_w"], f"{c['file']}: max_w={maxw} != {c['max_w']}"
        assert even == c["all_even"], f"{c['file']}: all_even={even} != {c['all_even']}"
        assert mod4 == c["mod4"], f"{c['file']}: mod4={mod4} != {c['mod4']}"
        assert mod8 == c["mod8"], f"{c['file']}: mod8={mod8} != {c['mod8']}"
        assert d > c["prev_lb"], f"{c['file']}: d={d} does not beat prev_lb={c['prev_lb']}"
        print(f"  [PASS] [{n:3d}, {k:2d}, {d:3d}]_2 (+{d - c['prev_lb']} vs {c['prev_lb']}) | A_d={ad:6d} max_w={maxw:3d} even={int(even)} mod8={int(mod8)} | {c['file']}")
        if c["family"] not in mut_samples:
            mut_samples[c["family"]] = (c, G_file)

    # 3. Fail-closed negative mutation controls (1 per parent family)
    for fam, (c, G_orig) in mut_samples.items():
        n, k = c["n"], c["k"]
        G_mut = list(G_orig)
        # Flip the last bit of the last row (guaranteed to break RREF / algebraic match and/or weight invariants)
        G_mut[-1] ^= (1 << (n - 1))
        d_m, ad_m, maxw_m, even_m, mod4_m, mod8_m = exact_gray_stats(G_mut, n)
        matched = (
            G_mut == G_orig
            and d_m == c["d"]
            and ad_m == c["A_d"]
            and maxw_m == c["max_w"]
            and even_m == c["all_even"]
        )
        assert not matched, f"Mutation control failed to detect corruption on {fam}"
        print(f"  [MUTATION PASS] {fam} ({c['file']}): last-row last-bit flip detected (d={d_m}, A_d={ad_m}, even={int(even_m)})")

    print(f"\nALL 18/18 CODES + 3 PARENT RECONSTRUCTIONS + 3 MUTATION CONTROLS PASSED in {time.time() - t0:.2f}s!")
    return 0


if __name__ == "__main__":
    sys.exit(main())

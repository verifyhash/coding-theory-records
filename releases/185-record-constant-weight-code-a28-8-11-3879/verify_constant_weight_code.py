#!/usr/bin/env python3
"""Independent zero-dependency verifier for the binary constant-weight code A(28, 8, 11) >= 3879.

Checks:
1. Exact codeword count M = 3879, length n = 28, constant Hamming weight w = 11, and zero duplicates.
2. Exact reconstruction of all 3,879 codewords as the union of 44 orbits under the order-192
   permutation group G = <g1, g2> <= S_28 specified in codes/a28_8_11_3879_orbits.json.
3. Exhaustive O(M^2) pairwise Hamming distance check across all 7,521,381 distinct pairs,
   verifying exact minimum distance d = 8 and matching the full distance spectrum in codes/index.json.
4. Coordinate-weight profile and 4-bit suffix stratification on coordinates {24, 25, 26, 27}.
5. Dual fail-closed mutation controls:
   (a) Perturbing one bit of the last codeword must trigger a weight-check failure.
   (b) Replacing the last codeword with a weight-11 vector at distance 6 from the first codeword
       must trigger a minimum-distance failure.
"""
from collections import Counter
import json
import pathlib
import sys


def parse_cycles(cycle_str: str, n: int) -> tuple[int, ...]:
    p = list(range(n))
    for part in cycle_str.split(")"):
        if "(" not in part:
            continue
        cyc = [int(x.strip()) for x in part.split("(")[1].split(",")]
        for i, c in enumerate(cyc):
            p[c] = cyc[(i + 1) % len(cyc)]
    return tuple(p)


def compose(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(a[b[i]] for i in range(len(a)))


def generate_group(gens: list[tuple[int, ...]], n: int) -> list[tuple[int, ...]]:
    ident = tuple(range(n))
    seen = {ident}
    group = [ident]
    head = 0
    while head < len(group):
        cur = group[head]
        head += 1
        for g in gens:
            nxt = compose(g, cur)
            if nxt not in seen:
                seen.add(nxt)
                group.append(nxt)
    return group


def apply_perm(p: tuple[int, ...], word: str) -> str:
    out = ["0"] * len(p)
    for i, ch in enumerate(word):
        if ch == "1":
            out[p[i]] = "1"
    return "".join(out)


def check_code(words: list[str], n: int, d: int, w: int) -> tuple[int, dict[int, int]]:
    if len(words) != len(set(words)):
        raise ValueError("Duplicate codewords detected")
    vals = []
    for idx, s in enumerate(words):
        if len(s) != n or any(ch not in "01" for ch in s):
            raise ValueError(f"Invalid binary word at index {idx}")
        v = int(s, 2)
        if v.bit_count() != w:
            raise ValueError(f"Weight violation at index {idx}: got {v.bit_count()}, expected {w}")
        vals.append(v)

    hist: Counter[int] = Counter()
    min_d = n + 1
    m = len(vals)
    for i in range(m):
        vi = vals[i]
        for j in range(i + 1, m):
            dist = (vi ^ vals[j]).bit_count()
            hist[dist] += 1
            if dist < min_d:
                min_d = dist
    if min_d < d:
        raise ValueError(f"Minimum distance violation: got {min_d}, required >= {d}")
    return min_d, dict(sorted(hist.items()))


def main() -> int:
    root = pathlib.Path(__file__).resolve().parent
    index = json.loads((root / "codes" / "index.json").read_text())
    entry = index["entries"][0]
    n, d, w, expected_m = entry["n"], entry["d"], entry["w"], entry["M"]

    code_lines = [
        line.strip()
        for line in (root / entry["code_file"]).read_text().splitlines()
        if line.strip() and not line.startswith("#")
    ]
    assert len(code_lines) == expected_m, f"Expected {expected_m} words, got {len(code_lines)}"

    # 1. Exhaustive weight, uniqueness, and pairwise distance verification
    min_d, hist = check_code(code_lines, n, d, w)
    assert min_d == entry["exact_min_distance"], f"min_d mismatch: {min_d}"
    assert sum(hist.values()) == entry["total_pairs"]
    assert {str(k): v for k, v in hist.items()} == entry["distance_spectrum"]

    # 2. Group orbit reconstruction check
    orb_data = json.loads((root / entry["orbits_file"]).read_text())
    gens = [parse_cycles(g, n) for g in orb_data["group"]["generators_0indexed"]]
    group = generate_group(gens, n)
    assert len(group) == orb_data["group"]["order"] == entry["group_order"]

    reconstructed = set()
    size_hist: Counter[int] = Counter()
    for orb in orb_data["orbits"]:
        rep = orb["rep"]
        assert [i for i, ch in enumerate(rep) if ch == "1"] == orb["support"]
        orbit_words = {apply_perm(p, rep) for p in group}
        assert len(orbit_words) == orb["size"]
        assert reconstructed.isdisjoint(orbit_words), "Overlapping orbits detected"
        reconstructed.update(orbit_words)
        size_hist[len(orbit_words)] += 1

    assert reconstructed == set(code_lines), "Reconstructed orbit union does not match code file"
    assert {str(k): v for k, v in sorted(size_hist.items())} == entry["orbit_size_histogram"]

    # 3. Coordinate weight and suffix stratification check
    col_w = [sum(1 for s in code_lines if s[i] == "1") for i in range(n)]
    assert col_w == entry["coordinate_weights"]
    suf_dist = dict(sorted(Counter(s[24:] for s in code_lines).items()))
    assert suf_dist == entry["suffix_distribution"]

    # 4. Dual fail-closed mutation controls
    # Control A: flip one bit of the last codeword -> weight violation must fail
    mut_weight = list(code_lines)
    last = mut_weight[-1]
    mut_weight[-1] = last[:-1] + ("0" if last[-1] == "1" else "1")
    try:
        check_code(mut_weight, n, d, w)
    except ValueError:
        pass
    else:
        raise AssertionError("Mutation control A (weight violation) unexpectedly passed!")

    # Control B: replace last codeword with a weight-11 vector at distance 6 from codeword 0
    w0 = list(code_lines[0])
    ones = [i for i, c in enumerate(w0) if c == "1"][:3]
    zeros = [i for i, c in enumerate(w0) if c == "0"][:3]
    near = list(w0)
    for i in ones:
        near[i] = "0"
    for j in zeros:
        near[j] = "1"
    near_str = "".join(near)
    assert near_str.count("1") == w
    assert (int(code_lines[0], 2) ^ int(near_str, 2)).bit_count() == 6
    mut_dist = list(code_lines)
    mut_dist[-1] = near_str
    try:
        check_code(mut_dist, n, d, w)
    except ValueError:
        pass
    else:
        raise AssertionError("Mutation control B (distance-6 violation) unexpectedly passed!")

    print(
        f"PASS: A({n}, {d}, {w}) >= {expected_m} verified "
        f"(orbits={len(orb_data['orbits'])}, |G|={len(group)}, "
        f"pairs={entry['total_pairs']}, exact_min_d={min_d}, "
        f"dual fail-closed mutation controls passed)."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())

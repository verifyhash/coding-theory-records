#!/usr/bin/env python3
"""Zero-dependency 80-digit Decimal MGS verifier for Real Grassmannian Packings G(m, n)."""
from __future__ import annotations
from decimal import Decimal, ROUND_FLOOR, getcontext
import json
import pathlib

getcontext().prec = 80


def load_frames(path: pathlib.Path, m: int, n: int, N: int) -> list[list[list[Decimal]]]:
    nums: list[Decimal] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.split("#", 1)[0].strip()
        if not s:
            continue
        for tok in s.split():
            nums.append(Decimal(tok))
    exp = N * n * m
    assert len(nums) == exp, f"Expected {exp} numbers, got {len(nums)}"
    frames = []
    idx = 0
    for _ in range(N):
        vecs = []
        for _ in range(n):
            vecs.append(nums[idx:idx + m])
            idx += m
        frames.append(vecs)
    return frames


def mgs(vecs: list[list[Decimal]]) -> list[list[Decimal]]:
    out: list[list[Decimal]] = []
    for v in vecs:
        w = list(v)
        for u in out:
            dot = sum(w[k] * u[k] for k in range(len(w)))
            w = [w[k] - dot * u[k] for k in range(len(w))]
        nrm = sum(x * x for x in w).sqrt()
        assert nrm > 0, "Rank-deficient subspace frame"
        out.append([x / nrm for x in w])
    return out


def frame_err(U: list[list[Decimal]]) -> Decimal:
    n = len(U)
    m = len(U[0])
    mx = Decimal(0)
    for a in range(n):
        for b in range(n):
            dot = sum(U[a][k] * U[b][k] for k in range(m))
            err = abs(dot - (Decimal(1) if a == b else Decimal(0)))
            if err > mx:
                mx = err
    return mx


def min_chordal_d2(frames: list[list[list[Decimal]]]) -> tuple[Decimal, tuple[int, int]]:
    N = len(frames)
    n = len(frames[0])
    m = len(frames[0][0])
    nd = Decimal(n)
    best = None
    worst = (-1, -1)
    for i in range(N):
        Ui = frames[i]
        for j in range(i + 1, N):
            Uj = frames[j]
            frob2 = Decimal(0)
            for a in range(n):
                ua = Ui[a]
                for b in range(n):
                    ub = Uj[b]
                    dot = sum(ua[k] * ub[k] for k in range(m))
                    frob2 += dot * dot
            d2 = nd - frob2
            if best is None or d2 < best:
                best = d2
                worst = (i, j)
    assert best is not None
    return best, worst


def main() -> int:
    root = pathlib.Path(__file__).resolve().parent
    idx = json.loads((root / "packings" / "index.json").read_text(encoding="utf-8"))
    for entry in idx["packings"]:
        m, n, N = int(entry["m"]), int(entry["n"]), int(entry["N"])
        raw = load_frames(root / "packings" / entry["file"], m, n, N)
        frames = [mgs(U) for U in raw]
        max_err = max(frame_err(U) for U in frames)
        assert max_err < Decimal("1e-70"), f"Ortho error too large for {entry['label']}: {max_err}"
        d2_min, worst = min_chordal_d2(frames)
        lb12 = d2_min.quantize(Decimal("1e-12"), rounding=ROUND_FLOOR)
        assert lb12 >= Decimal(entry["certified_lb_12"]), (
            f"LB mismatch for {entry['label']}: {lb12} < {entry['certified_lb_12']}"
        )
        assert lb12 > Decimal(entry["baseline_d2"]), (
            f"Does not beat baseline for {entry['label']}: {lb12} <= {entry['baseline_d2']}"
        )
        # Negative mutation control: nudge worst_pair[0] toward worst_pair[1]
        i0, i1 = worst
        mut = list(frames)
        eps = Decimal("1e-4")
        mut[i0] = mgs([[frames[i0][a][k] + eps * frames[i1][a][k] for k in range(m)] for a in range(n)])
        d2_mut, _ = min_chordal_d2(mut)
        assert d2_mut < d2_min, f"Mutation control failed for {entry['label']}"
        print(
            f"[PASS] {entry['label']}: max_ortho_err={max_err:.2e}, "
            f"d_c^2_lb12={lb12} > prev={entry['baseline_d2']}, mutation FAIL",
            flush=True,
        )
    print(f"ALL {len(idx['packings'])}/{len(idx['packings'])} GRASSMANNIAN PACKINGS VERIFIED (80-DIGIT MGS).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

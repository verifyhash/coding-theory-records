#!/usr/bin/env python3
"""
Zero-Dependency Exact Verifier for Pure HSO Quantum Error-Correcting Codes over GF(25) (q=5).

For each code [[n, k, d]]_5 (Q = 25, GF(25) = GF(5)[x]/(x^2 - 2)) in `codes/index.json`:
  1. Independently verifies in pure Python:
     - Matrix dimensions r x n (k = n - 2r) and valid GF(25) entries in 0..24.
     - Exact matrix rank(H) == r over GF(25).
     - Exact Hermitian self-orthogonality H * H^H == 0 over GF(25).
     - Exact cyclic/quasi-twisted shift invariance.
     - Negative mutation control (perturbing H[0][0] causes H * H^H == 0 to FAIL).
  2. Compiles and runs the bundled zero-dependency C++17 exact zero-hash verifier
     (`codes/q5_exact_checker.cpp`) to exhaustively prove d_perp >= 8 over ALL
     C(n, 7) 7-subsets using sorted prefix-indexed binary search (ZERO hashing,
     ZERO Bloom filters, exact algebraic pair-count assertions).
"""
from __future__ import annotations

import json
import os
import pathlib
import subprocess
import sys
import tempfile
import time


def build_gf25():
    add = [[0] * 25 for _ in range(25)]
    sub = [[0] * 25 for _ in range(25)]
    mul = [[0] * 25 for _ in range(25)]
    conj = [0] * 25
    inv = [0] * 25
    for i in range(25):
        a, b = i % 5, i // 5
        conj[i] = a + ((5 - b) % 5) * 5
        for j in range(25):
            c, d = j % 5, j // 5
            add[i][j] = ((a + c) % 5) + ((b + d) % 5) * 5
            sub[i][j] = ((a - c) % 5) + ((b - d) % 5) * 5
            mul[i][j] = ((a * c + 2 * b * d) % 5) + ((a * d + b * c) % 5) * 5
    for i in range(1, 25):
        for j in range(1, 25):
            if mul[i][j] == 1:
                inv[i] = j
                break
    return add, sub, mul, conj, inv


def mat_rank_gf25(H: list[list[int]]) -> int:
    add, sub, mul, conj, inv = build_gf25()
    M = [row[:] for row in H]
    nr, nc = len(M), len(M[0])
    rk = 0
    for col in range(nc):
        if rk == nr:
            break
        piv = -1
        for rr in range(rk, nr):
            if M[rr][col] != 0:
                piv = rr
                break
        if piv < 0:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        iv = inv[M[rk][col]]
        M[rk] = [mul[x][iv] for x in M[rk]]
        for rr in range(nr):
            if rr == rk:
                continue
            f = M[rr][col]
            if f != 0:
                M[rr] = [sub[M[rr][c]][mul[f][M[rk][c]]] for c in range(nc)]
        rk += 1
    return rk


def check_hso_gf25(H: list[list[int]]) -> bool:
    add, sub, mul, conj, inv = build_gf25()
    r, n = len(H), len(H[0])
    for i in range(r):
        for j in range(i, r):
            s = 0
            for c in range(n):
                s = add[s][mul[H[i][c]][conj[H[j][c]]]]
            if s != 0:
                return False
    return True


def check_shift_inv_gf25(H: list[list[int]], m: int, ell: int, b: int, lam: int) -> bool:
    add, sub, mul, conj, inv = build_gf25()
    r, n = len(H), len(H[0])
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
            sr[ell * m + j] = row[ell * m + j]
        shifted.append(sr)
    return mat_rank_gf25(H + shifted) == r


def main() -> int:
    root = pathlib.Path(__file__).resolve().parent
    idx = json.loads((root / "codes" / "index.json").read_text(encoding="utf-8"))
    cpp_src = root / "codes" / "q5_exact_checker.cpp"
    assert cpp_src.exists(), "Missing codes/q5_exact_checker.cpp"

    threads = max(1, min(20, (os.cpu_count() or 4)))
    with tempfile.TemporaryDirectory(prefix="q5_verify_") as td:
        bin_path = pathlib.Path(td) / "q5_exact_checker"
        cp = subprocess.run(
            ["g++", "-O3", "-march=native", "-pthread", str(cpp_src), "-o", str(bin_path)],
            capture_output=True,
            text=True,
        )
        if cp.returncode != 0:
            cp = subprocess.run(
                ["g++", "-O3", "-pthread", str(cpp_src), "-o", str(bin_path)],
                capture_output=True,
                text=True,
                check=True,
            )

        for entry in idx["codes"]:
            t0 = time.time()
            cpath = root / entry["file"]
            obj = json.loads(cpath.read_text(encoding="utf-8"))
            q, Q, n, k, r, d = int(obj["q"]), int(obj["Q"]), int(obj["n"]), int(obj["k"]), int(obj["r"]), int(obj["d"])
            assert q == 5 and Q == 25 and k == n - 2 * r
            H = obj["H_parity_check"]
            assert len(H) == r and all(len(row) == n for row in H)
            assert all(0 <= x < 25 for row in H for x in row)
            assert mat_rank_gf25(H) == r, "Rank check failed"
            assert check_hso_gf25(H), "H * H^H != 0"
            qt = obj["qt_params"]
            assert check_shift_inv_gf25(H, qt["m"], qt["ell"], qt["b"], qt["lam"]), "Shift invariance failed"

            # Pure-Python negative mutation control
            H_mut = [row[:] for row in H]
            H_mut[0][0] = (H_mut[0][0] + 1) % 25
            assert not check_hso_gf25(H_mut), "Mutation control unexpectedly passed!"

            # Exact zero-hash C++17 exhaustive wt<=(d-1) verification
            run_cp = subprocess.run(
                [str(bin_path), str(cpath), str(threads)],
                capture_output=True,
                text=True,
            )
            ok_marker = f"PASS ALL wt<={d - 1} ZERO-HASH EXHAUSTIVE"
            if run_cp.returncode != 0 or ok_marker not in run_cp.stdout:
                print(run_cp.stdout)
                print(run_cp.stderr, file=sys.stderr)
                raise AssertionError(f"Exact C++ verifier failed for {entry['label']}")
            dt = time.time() - t0
            for line in run_cp.stdout.splitlines():
                if line.startswith("PASS "):
                    print(f"  {line}", flush=True)
            print(
                f"[PASS] [[{n}, {k}, {d}]]_{q} (GF({Q}), r={r}): pure-Python + zero-hash C++17 exhaustive "
                f"d_perp>={d} verified ({dt:.1f}s @ {threads}t)",
                flush=True,
            )

    print(f"ALL {len(idx['codes'])}/{len(idx['codes'])} PURE HSO GF(25) QUANTUM CODES EXHAUSTIVELY VERIFIED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

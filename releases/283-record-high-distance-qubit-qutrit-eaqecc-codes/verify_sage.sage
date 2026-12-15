# Independent SageMath verification script for Release #283
import json, pathlib
from sage.all import GF, Matrix, LinearCode

idx = json.loads((pathlib.Path("codes") / "index.json").read_text())
F4 = GF(4, name='w', modulus=[1, 1, 1])
w4 = F4.gen()
M4 = [F4(0), F4(1), w4, w4**2]

F9 = GF(9, name='w', modulus=[1, 0, 1])
w9 = F9.gen()
M9 = [F9(a) + F9(b) * w9 for b in range(3) for a in range(3)]

for e in idx["codes"]:
    q, n, k, d, c, r = e["q"], e["n"], e["k"], e["d"], e["c"], e["r"]
    F, M = (F4, M4) if q == 2 else (F9, M9)
    rows = [[M[int(t)] for t in L.split()] for L in (pathlib.Path("codes") / e["file"]).read_text().splitlines() if L.strip() and not L.startswith("#")]
    H = Matrix(F, rows)
    assert H.rank() == r
    Hdag = Matrix(F, n, r, lambda i, j: H[j, i]**q)
    assert (H * Hdag).rank() == c
    assert n - 2*r + c == k
    Hconj = Matrix(F, r, n, lambda i, j: H[i, j]**q)
    Dperp = LinearCode(Hconj).dual_code()
    assert Dperp.minimum_distance() == d
    print(f"SAGE PASS: {e['file']} -> [[{n}, {k}, {d}; {c}]]_{q}")

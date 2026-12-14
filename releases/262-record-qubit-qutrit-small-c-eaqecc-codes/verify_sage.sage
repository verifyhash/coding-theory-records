#!/usr/bin/env sage
"""Independent SageMath verification script for Release 262."""
import json
from pathlib import Path

ROOT = Path(".")
idx = json.loads((ROOT / "codes/index.json").read_text())

R2 = GF(2)["x"]; x2 = R2.gen()
F4 = GF(4, name="w", modulus=x2**2 + x2 + 1); w4 = F4.gen()
MAP4 = [F4(0), F4(1), w4, w4**2]

R3 = GF(3)["x"]; x3 = R3.gen()
F9 = GF(9, name="w", modulus=x3**2 + 1); w9 = F9.gen()
MAP9 = [F9(a) + F9(b) * w9 for b in range(3) for a in range(3)]

for entry in idx["codes"]:
    q = entry["q"]
    F, MP = (F4, MAP4) if q == 2 else (F9, MAP9)
    lines = [l.strip() for l in (ROOT / "codes" / entry["file"]).read_text().splitlines()
             if l.strip() and not l.startswith("#")]
    r, n = map(int, lines[0].split())
    H = matrix(F, [[MP[int(v)] for v in lines[1 + i].split()] for i in range(r)])
    assert H.rank() == r == entry["r"]
    H_dag = H.apply_map(lambda a: a**q).transpose()
    c = (H * H_dag).rank()
    assert c == entry["c"]
    k = n - 2 * r + c
    assert k == entry["k"]
    H_conj = H.apply_map(lambda a: a**q)
    C = LinearCode(H_conj).dual_code()
    d = C.minimum_distance()
    assert d == entry["d"]
    print(f"[SAGE OK] [[{n}, {k}, {d}; {c}]]_{q} (r={r}, h={r-c})")

print("ALL 10 SAGEMATH CHECKS PASSED!")

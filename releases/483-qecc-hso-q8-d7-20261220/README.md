# Improved Pure HSO Quantum Error-Correcting Code over GF(64): [[94, 76, 7]]_8

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25453921.svg)](https://doi.org/10.5281/zenodo.25453921)

This release provides an explicit, machine-verified pure Hermitian self-orthogonal (HSO) quantum error-correcting code over `GF(64)` strictly improving the published lower bound on Markus Grassl's `codetables.de` QECC tables.

| Quantum Code | Field | `r` | `codetables.de` Bound Update | Quasi-Cyclic Structure | `H` SHA-256 |
|---|---|---|---|---|---|
| `[[94, 76, 7]]_8` | `GF(64)` | `9` | `[6, 9]` -> **`[7, 9]`** | `m=13, ell=7, b=3, lam=1` | `b623916e99439d43...` |

## Improved `codetables.de` Cells & Literature Note

- **True-global-frontier advance (`r = 9, d = 7, q = 8`):** Prior `codetables.de` maximum length at `(r = 9, d = 7)` was `n = 86`.
- **Valid propagation rules improve 5 live cells:** `[[94, 76]]_8 [6,9] -> [7,9]`, `[[94, 75]]_8 [6,10] -> [7,10]`, `[[94, 74]]_8 [6,10] -> [7,10]`, `[[94, 73]]_8 [6,11] -> [7,11]`, `[[95, 76]]_8 [6,10] -> [7,10]`.

## Exact Zero-Hash Verification

Run the bundled zero-dependency verifier (requires Python 3.10+ and `g++` with C++17):

```bash
python3 verify_qecc_fq.py
```

The verifier independently checks `rank(H) == 9`, `H * H^H == 0` over `GF(64) = GF(2)[x]/(x^6 + x + 1) encoded 0..63 with conj(u) = u^8` (with mutation control), exact `m = 13` cyclic shift invariance, and exhaustively proves `d_perp >= 7` across all shift-reduced weight-`<= 6` combinations using deterministic sorted binary search (zero hashing, zero Bloom filters).

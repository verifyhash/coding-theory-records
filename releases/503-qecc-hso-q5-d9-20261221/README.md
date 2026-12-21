# Improved Pure HSO Quantum Error-Correcting Code over GF(25): [[95, 67, 9]]_5

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25492780.svg)](https://doi.org/10.5281/zenodo.25492780)

This release provides an explicit, machine-verified pure Hermitian self-orthogonal (HSO) quantum error-correcting code over `GF(25)` strictly improving the published lower bound on Markus Grassl's `codetables.de` QECC tables.

| Quantum Code | Field | `r` | `codetables.de` Bound Update | Quasi-Cyclic Structure | `H` SHA-256 |
|---|---|---|---|---|---|
| `[[95, 67, 9]]_5` | `GF(25)` | `14` | `[8, 14]` -> **`[9, 14]`** | `m=31, ell=3, b=2, lam=1` | `6a6916d398c610ac...` |

## Improved `codetables.de` Cells & Literature Note

- **True-global-frontier advance (`r = 14, d = 9, q = 5`):** Prior `codetables.de` maximum length at `(r = 14, d = 9)` was `n = 91`.
- **Valid propagation rules improve 1 live cells:** `[[95, 67]]_5 [8,14] -> [9,14]`.
- **Prior-art transparency:** Bag-Dinh-Panario (Dec 2024): 0 hits for 95,67 / 95,65..69 / 94,68 / 95..99,67..69 (max d=9 is [[93,65,9]]_5).

## Exact Zero-Hash Verification

Run the bundled zero-dependency verifier (requires Python 3.10+ and `g++` with C++17):

```bash
python3 verify_qecc_fq.py
```

The verifier independently checks `rank(H) == 14`, `H * H^H == 0` over `GF(25) = GF(5)[x]/(x^2 - 2), element a + 5*b in 0..24, conj(a + 5b) = a + ((-b)%5)*5` (with mutation control), exact `m = 31` cyclic shift invariance, and exhaustively proves `d_perp >= 9` across all shift-reduced weight-`<= 8` combinations using deterministic sorted binary search (zero hashing, zero Bloom filters).

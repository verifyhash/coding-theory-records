# Improved Pure HSO Quantum Error-Correcting Code over GF(25): [[79, 53, 9]]_5

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25502042.svg)](https://doi.org/10.5281/zenodo.25502042)

This release provides an explicit, machine-verified pure Hermitian self-orthogonal (HSO) quantum error-correcting code over `GF(25)` strictly improving the published lower bound on Markus Grassl's `codetables.de` QECC tables.

| Quantum Code | Field | `r` | `codetables.de` Bound Update | Quasi-Cyclic Structure | `H` SHA-256 |
|---|---|---|---|---|---|
| `[[79, 53, 9]]_5` | `GF(25)` | `13` | `[8, 13]` -> **`[9, 13]`** | `m=39, ell=2, b=1, lam=1` | `0dbecbb461cc5c28...` |

## Improved `codetables.de` Cells & Literature Note

- **True-global-frontier advance (`r = 13, d = 9, q = 5`):** Prior `codetables.de` maximum length at `(r = 13, d = 9)` was `n = 66`.
- **Valid propagation rules improve 1 live cells:** `[[79, 53]]_5 [8,13] -> [9,13]`.
- **Prior-art transparency:** 0 hits for 79,53.

## Exact Zero-Hash Verification

Run the bundled zero-dependency verifier (requires Python 3.10+ and `g++` with C++17):

```bash
python3 verify_qecc_fq.py
```

The verifier independently checks `rank(H) == 13`, `H * H^H == 0` over `GF(25) = GF(5)[x]/(x^2 - 2), element a + 5*b in 0..24, conj(a + 5b) = a + ((-b)%5)*5` (with mutation control), exact `m = 39` cyclic shift invariance, and exhaustively proves `d_perp >= 9` across all shift-reduced weight-`<= 8` combinations using deterministic sorted binary search (zero hashing, zero Bloom filters).

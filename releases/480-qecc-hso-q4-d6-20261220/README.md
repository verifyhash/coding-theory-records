# Improved Pure HSO Quantum Error-Correcting Code over GF(16): [[70, 54, 6]]_4

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25452881.svg)](https://doi.org/10.5281/zenodo.25452881)

This release provides an explicit, machine-verified pure Hermitian self-orthogonal (HSO) quantum error-correcting code over `GF(16)` strictly improving the published lower bound on Markus Grassl's `codetables.de` QECC tables.

| Quantum Code | Field | `r` | `codetables.de` Bound Update | Quasi-Cyclic Structure | `H` SHA-256 |
|---|---|---|---|---|---|
| `[[70, 54, 6]]_4` | `GF(16)` | `8` | `[5, 8]` -> **`[6, 8]`** | `m=17, ell=4, b=2, lam=1` | `74962c6f62e23e6f...` |

## Improved `codetables.de` Cells & Literature Note

- **True-global-frontier advance (`r = 8, d = 6, q = 4`):** Prior `codetables.de` maximum length at `(r = 8, d = 6)` was `n = 66`.
- **Valid propagation rules improve 3 live cells:** `[[70, 54]]_4 [5,8] -> [6,8]`, `[[70, 53]]_4 [5,8] -> [6,8]`, `[[71, 54]]_4 [5,8] -> [6,8]`.

## Exact Zero-Hash Verification

Run the bundled zero-dependency verifier (requires Python 3.10+ and `g++` with C++17):

```bash
python3 verify_qecc_fq.py
```

The verifier independently checks `rank(H) == 8`, `H * H^H == 0` over `GF(16) = GF(2)[x]/(x^4 + x + 1) encoded 0..15 with conj(u) = u^4` (with mutation control), exact `m = 17` cyclic shift invariance, and exhaustively proves `d_perp >= 6` across all shift-reduced weight-`<= 5` combinations using deterministic sorted binary search (zero hashing, zero Bloom filters).

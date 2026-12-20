# Improved Pure HSO Quantum Error-Correcting Code over GF(25): [[96, 76, 7]]_5

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25449610.svg)](https://doi.org/10.5281/zenodo.25449610)

This release provides an explicit, machine-verified pure Hermitian self-orthogonal (HSO) quantum error-correcting code over `GF(25)` strictly improving the published lower bound on Markus Grassl's `codetables.de` QECC tables.

| Quantum Code | Field | `r` | `codetables.de` Bound Update | Quasi-Cyclic Structure | `H` SHA-256 |
|---|---|---|---|---|---|
| `[[96, 76, 7]]_5` | `GF(25)` | `10` | `[6, 10]` -> **`[7, 10]`** | `m=19, ell=5, b=1, lam=1` | `12849024def2babd...` |

## Improved `codetables.de` Cells & Literature Note

- **True-global-frontier advance (`r = 10, d = 7, q = 5`):** Prior `codetables.de` maximum length at `(r = 10, d = 7)` was `n = 88`.
- **Valid propagation rules improve 7 live cells:** `[[96, 76]]_5 [6,10] -> [7,10]`, `[[97, 76]]_5 [6,10] -> [7,10]`, `[[98, 76]]_5 [6,11] -> [7,11]`, `[[99, 76]]_5 [6,11] -> [7,11]`, `[[96, 75]]_5 [6,10] -> [7,10]`, `[[97, 75]]_5 [6,11] -> [7,11]`, `[[98, 75]]_5 [6,11] -> [7,11]`.
- **Prior-art transparency:** Bag-Dinh-Panario (Dec 2024) ends at [[93,72,7]]_5; [[96,76,7]]_5 is strictly +3 length and +4 higher k.

## Exact Zero-Hash Verification

Run the bundled zero-dependency verifier (requires Python 3.10+ and `g++` with C++17):

```bash
python3 verify_qecc_fq.py
```

The verifier independently checks `rank(H) == 10`, `H * H^H == 0` over `GF(25) = GF(5)[x]/(x^2 - 2), element a + 5*b in 0..24, conj(a + 5b) = a + ((-b)%5)*5` (with mutation control), exact `m = 19` cyclic shift invariance, and exhaustively proves `d_perp >= 7` across all shift-reduced weight-`<= 6` combinations using deterministic sorted binary search (zero hashing, zero Bloom filters).

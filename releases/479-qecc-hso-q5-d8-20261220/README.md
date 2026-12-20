# Improved Pure HSO Quantum Error-Correcting Code over GF(25): [[83, 61, 8]]_5

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25452810.svg)](https://doi.org/10.5281/zenodo.25452810)

This release provides an explicit, machine-verified pure Hermitian self-orthogonal (HSO) quantum error-correcting code over `GF(25)` strictly improving the published lower bound on Markus Grassl's `codetables.de` QECC tables.

| Quantum Code | Field | `r` | `codetables.de` Bound Update | Quasi-Cyclic Structure | `H` SHA-256 |
|---|---|---|---|---|---|
| `[[83, 61, 8]]_5` | `GF(25)` | `11` | `[6, 11]` -> **`[8, 11]`** | `m=41, ell=2, b=1, lam=1` | `c85c2c3c3968302b...` |

## Improved `codetables.de` Cells & Literature Note

- **True-global-frontier advance (`r = 11, d = 8, q = 5`):** Prior `codetables.de` maximum length at `(r = 11, d = 8)` was `n = 66`.
- **Valid propagation rules improve 13 live cells:** `[[83, 61]]_5 [6,11] -> [8,11]`, `[[83, 60]]_5 [7,11] -> [8,11]`, `[[83, 59]]_5 [7,12] -> [8,12]`, `[[83, 58]]_5 [7,13] -> [8,13]`, `[[84, 61]]_5 [6,11] -> [8,11]`, `[[84, 60]]_5 [7,12] -> [8,12]`, `[[84, 59]]_5 [7,12] -> [8,12]`, `[[85, 61]]_5 [7,12] -> [8,12]`, `[[85, 60]]_5 [7,12] -> [8,12]`, `[[86, 61]]_5 [7,12] -> [8,12]`, `[[82, 62]]_5 [6,10] -> [7,10]`, `[[82, 61]]_5 [6,10] -> [7,10]`, `[[83, 62]]_5 [6,10] -> [7,10]`.
- **Prior-art transparency:** Bag-Dinh-Panario (Dec 2024) reports [[84,62,7]]_5 (d=7, NOT d=8); [[84,62,7]]_5 and [[85,62,7]]_5 excluded from improved_live_cells.

## Exact Zero-Hash Verification

Run the bundled zero-dependency verifier (requires Python 3.10+ and `g++` with C++17):

```bash
python3 verify_qecc_fq.py
```

The verifier independently checks `rank(H) == 11`, `H * H^H == 0` over `GF(25) = GF(5)[x]/(x^2 - 2), element a + 5*b in 0..24, conj(a + 5b) = a + ((-b)%5)*5` (with mutation control), exact `m = 41` cyclic shift invariance, and exhaustively proves `d_perp >= 8` across all shift-reduced weight-`<= 7` combinations using deterministic sorted binary search (zero hashing, zero Bloom filters).

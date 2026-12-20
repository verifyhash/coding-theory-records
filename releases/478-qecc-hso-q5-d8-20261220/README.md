# Improved Pure HSO Quantum Error-Correcting Code over GF(25): [[98, 74, 8]]_5

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25452081.svg)](https://doi.org/10.5281/zenodo.25452081)

This release provides an explicit, machine-verified pure Hermitian self-orthogonal (HSO) quantum error-correcting code over `GF(25)` strictly improving the published lower bound on Markus Grassl's `codetables.de` QECC tables.

| Quantum Code | Field | `r` | `codetables.de` Bound Update | Quasi-Cyclic Structure | `H` SHA-256 |
|---|---|---|---|---|---|
| `[[98, 74, 8]]_5` | `GF(25)` | `12` | `[7, 12]` -> **`[8, 12]`** | `m=19, ell=5, b=3, lam=1` | `0a1e99039a74aeff...` |

## Improved `codetables.de` Cells & Literature Note

- **True-global-frontier advance (`r = 12, d = 8, q = 5`):** Prior `codetables.de` maximum length at `(r = 12, d = 8)` was `n = 91`.
- **Valid propagation rules improve 9 live cells:** `[[98, 74]]_5 [7,12] -> [8,12]`, `[[98, 73]]_5 [7,12] -> [8,12]`, `[[98, 72]]_5 [7,13] -> [8,13]`, `[[98, 71]]_5 [7,13] -> [8,13]`, `[[99, 74]]_5 [7,12] -> [8,12]`, `[[99, 73]]_5 [7,13] -> [8,13]`, `[[99, 72]]_5 [7,13] -> [8,13]`, `[[100, 74]]_5 [7,13] -> [8,13]`, `[[100, 73]]_5 [7,13] -> [8,13]`.
- **Prior-art transparency:** Bag-Dinh-Panario (Dec 2024) max d=8 is [[93,68,8]]_5; 0 hits for [[98..100,70..76,7..9]]_5.

## Exact Zero-Hash Verification

Run the bundled zero-dependency verifier (requires Python 3.10+ and `g++` with C++17):

```bash
python3 verify_qecc_fq.py
```

The verifier independently checks `rank(H) == 12`, `H * H^H == 0` over `GF(25) = GF(5)[x]/(x^2 - 2), element a + 5*b in 0..24, conj(a + 5b) = a + ((-b)%5)*5` (with mutation control), exact `m = 19` cyclic shift invariance, and exhaustively proves `d_perp >= 8` across all shift-reduced weight-`<= 7` combinations using deterministic sorted binary search (zero hashing, zero Bloom filters).

# Improved Pure HSO Quantum Error-Correcting Code over GF(25): [[94, 74, 7]]_5

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25447925.svg)](https://doi.org/10.5281/zenodo.25447925)

This release provides an explicit, machine-verified pure Hermitian self-orthogonal (HSO) quantum error-correcting code over `GF(25)` strictly improving the published lower bound on Markus Grassl's `codetables.de` QECC tables.

| Quantum Code | Field | `r` | `codetables.de` Bound Update | Quasi-Cyclic Structure | `H` SHA-256 |
|---|---|---|---|---|---|
| `[[94, 74, 7]]_5` | `GF(25)` | `10` | `[6, 10]` -> **`[7, 10]`** | `m=31, ell=3, b=1, lam=1` | `3d14329bbccf44f3...` |

## Improved `codetables.de` Cells & Literature Note

- **True-global-frontier advance (`r = 10, d = 7, q = 5`):** Prior `codetables.de` maximum length at `(r = 10, d = 7)` was `n = 88`.
- **Valid propagation rules improve 7 live cells:** `[[94, 74]]_5 [6,10] -> [7,10]`, `[[95, 74]]_5 [6,10] -> [7,10]`, `[[96, 74]]_5 [6,11] -> [7,11]`, `[[97, 74]]_5 [6,11] -> [7,11]`, `[[94, 73]]_5 [6,10] -> [7,10]`, `[[95, 73]]_5 [6,11] -> [7,11]`, `[[96, 73]]_5 [6,11] -> [7,11]`.
- **Prior-art transparency:** Bag-Dinh-Panario (Dec 2024) reports [[93,72,7]]_5 (r=10.5, k=72). All k<=72 cells implied by ancilla+a/subcode-t from [[93,72,7]]_5 are excluded from improved_live_cells. [[94,74,7]]_5 (k=74) is strictly +1 length and +2 higher k (and 0 hits in arXiv:2412.13613).

## Exact Zero-Hash Verification

Run the bundled zero-dependency verifier (requires Python 3.10+ and `g++` with C++17):

```bash
python3 verify_qecc_q5.py
```

The verifier independently checks `rank(H) == 10`, `H * H^H == 0` over `GF(25) = GF(5)[x]/(x^2 - 2)` (with mutation control), exact `m = 31` cyclic shift invariance, and exhaustively proves `d_perp >= 7` across all shift-reduced weight-`<= 6` combinations using deterministic prefix-indexed sorted binary search (zero hashing, zero Bloom filters).

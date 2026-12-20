# Improved Pure HSO Quantum Error-Correcting Code over GF(25): [[93, 69, 8]]_5

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25447863.svg)](https://doi.org/10.5281/zenodo.25447863)

This release provides an explicit, machine-verified pure Hermitian self-orthogonal (HSO) quantum error-correcting code over `GF(25)` strictly improving the published lower bound on Markus Grassl's `codetables.de` QECC tables.

| Quantum Code | Field | `r` | `codetables.de` Bound Update | Quasi-Cyclic Structure | `H` SHA-256 |
|---|---|---|---|---|---|
| `[[93, 69, 8]]_5` | `GF(25)` | `12` | `[7, 12]` -> **`[8, 12]`** | `m=31, ell=3, lam=1` | `b78faeb8a55454bb...` |

## Improved `codetables.de` Cells & Literature Note

- **True-global-frontier advance (`r = 12, d = 8, q = 5`):** Prior `codetables.de` maximum length at `(r = 12, d = 8)` was `[[91, 67, 8]]_5` (`+2` qudits longer).
- **Valid propagation rules improve 5 live cells:** `[[93, 69]]_5 [7,12] -> [8,12]`, `[[94, 69]]_5 [7,12] -> [8,12]`, `[[95, 69]]_5 [7,13] -> [8,13]`, `[[96, 69]]_5 [7,13] -> [8,13]`, and `[[92, 70]]_5 [6,11] -> [7,11]`.
- **Prior-art transparency:** Bag–Dinh–Panario (`arXiv:2412.13613`) reported `[[93, 68, 8]]_5` (`k = 68`); our `[[93, 69, 8]]_5` achieves `+1` strictly higher logical dimension (`k = 69`), and all `k = 68` subcode cells are explicitly excluded from claimed improvements.

## Exact Zero-Hash Verification

Run the bundled zero-dependency verifier (requires Python 3.10+ and `g++` with C++17):

```bash
python3 verify_qecc_q5.py
```

The verifier independently checks `rank(H) == 12`, `H * H^H == 0` over `GF(25) = GF(5)[x]/(x^2 - 2)` (with mutation control), exact `m = 31` cyclic shift invariance, and exhaustively proves `d_perp >= 8` across all `6,124,750,871,887,872` shift-reduced weight-7 pairs using deterministic prefix-indexed sorted binary search (zero hashing, zero Bloom filters).

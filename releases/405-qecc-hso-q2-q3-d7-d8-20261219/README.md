# Improved Pure HSO Quantum Error-Correcting Codes: [[99, 69, 7]]_2, [[52, 28, 8]]_3

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25419878.svg)](https://doi.org/10.5281/zenodo.25419878)

## Summary

This release provides machine-verified pure Hermitian self-orthogonal (HSO) stabilizer quantum error-correcting codes over `GF(4)` (`q = 2`) and `GF(9)` (`q = 3`) that strictly improve the published lower bounds on Markus Grassl's `codetables.de` QECC tables.

| Quantum Code | Field | `r` | `codetables.de` Bound Update | Quasi-Twisted Structure | `H` SHA-256 |
| --- | :---: | :---: | :---: | :---: | --- |
| `[[99, 69, 7]]_2` | `GF(4)` | `15` | `[6, 9]` -> **`[7, 9]`** | `m=33, ell=3, lam=1` | `895a0d8b4a7abb88...` |
| `[[52, 28, 8]]_3` | `GF(9)` | `12` | `[7, 11]` -> **`[8, 11]`** | `m=13, ell=4, lam=2` | `762b763f5e5f8916...` |

## Exact Independent Verification

Run the zero-dependency Python 3 verifier included in this release:

```bash
python3 verify_qecc_q23.py
```

For every code `[[n, n - 2r, d]]_q`, `verify_qecc_q23.py` deterministically verifies:
1. Exact full rank `rank(H) == r` over `GF(q^2)`.
2. Exact Hermitian self-orthogonality `H * H^H == 0` over `GF(q^2)`.
3. Exact `lam`-quasi-twisted shift invariance `rowspace(shift(H)) == rowspace(H)`.
4. Exact deterministic proof that no `<= d - 1` columns are linearly dependent (zero sampling; all `C(99, 6) = 1,120,529,256` 6-subsets for `[[99, 69, 7]]_2` and all `C(52, 7) = 133,784,560` 7-subsets for `[[52, 28, 8]]_3`), plus a negative mutation control.

## License

MIT License — VerifyHash (`https://verifyhash.com`).

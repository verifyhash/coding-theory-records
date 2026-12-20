# Improved Pure HSO Quantum Error-Correcting Codes: [[53, 33, 7]]_3

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25444075.svg)](https://doi.org/10.5281/zenodo.25444075)

## Summary

This release provides machine-verified pure Hermitian self-orthogonal (HSO) stabilizer quantum error-correcting codes over `GF(4)` (`q = 2`) and `GF(9)` (`q = 3`) that strictly improve the published lower bounds on Markus Grassl's `codetables.de` QECC tables.

| Quantum Code | Field | `r` | `codetables.de` Bound Update | Quasi-Twisted Structure | `H` SHA-256 |
| --- | :---: | :---: | :---: | :---: | --- |
| `[[53, 33, 7]]_3` | `GF(9)` | `10` | `[6, 9]` -> **`[7, 9]`** | `m=13, ell=4, lam=6` | `291e0bf1e6bb47fd...` |

## Exact Independent Verification

Run the zero-dependency Python 3 verifier included in this release:

```bash
python3 verify_qecc_q23.py
```

For every code `[[n, n - 2r, d]]_q`, `verify_qecc_q23.py` deterministically verifies:
1. Exact full rank `rank(H) == r` over `GF(q^2)`.
2. Exact Hermitian self-orthogonality `H * H^H == 0` over `GF(q^2)`.
3. Exact `lam`-quasi-twisted shift invariance `rowspace(shift(H)) == rowspace(H)`.
4. Exact deterministic proof that no `<= d - 1` columns are linearly dependent (zero sampling; all `C(53, 6) = 22,957,480` 6-subsets for `[[53, 33, 7]]_3`), plus a negative mutation control.

## License

MIT License — VerifyHash (`https://verifyhash.com`).

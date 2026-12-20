# Improved Pure HSO Quantum Error-Correcting Codes: [[74, 38, 9]]_2

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25446327.svg)](https://doi.org/10.5281/zenodo.25446327)

## Summary

This release provides machine-verified pure Hermitian self-orthogonal (HSO) stabilizer quantum error-correcting codes over `GF(4)` (`q = 2`) and `GF(9)` (`q = 3`) that strictly improve the published lower bounds on Markus Grassl's `codetables.de` QECC tables.

| Quantum Code | Field | `r` | `codetables.de` Bound Update | Quasi-Twisted Structure | `H` SHA-256 |
| --- | :---: | :---: | :---: | :---: | --- |
| `[[74, 38, 9]]_2` | `GF(4)` | `18` | `[8, 12]` -> **`[9, 12]`** | `m=37, ell=2, lam=1` | `9a3673661e33c7c3...` |

## Exact Independent Verification

Run the zero-dependency Python 3 verifier included in this release:

```bash
python3 verify_qecc_q23.py
```

For every code `[[n, n - 2r, d]]_q`, `verify_qecc_q23.py` deterministically verifies:
1. Exact full rank `rank(H) == r` over `GF(q^2)`.
2. Exact Hermitian self-orthogonality `H * H^H == 0` over `GF(q^2)`.
3. Exact `lam`-quasi-twisted shift invariance `rowspace(shift(H)) == rowspace(H)`.
4. Exact deterministic proof that no `<= d - 1` columns are linearly dependent (zero sampling; all `C(74, 8) = 15,071,474,661` 8-subsets for `[[74, 38, 9]]_2`), plus a negative mutation control.

## License

MIT License — VerifyHash (`https://verifyhash.com`).

# Improved Pure HSO Quantum Error-Correcting Codes: [[51, 27, 7]]_2, [[48, 28, 7]]_3

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25443113.svg)](https://doi.org/10.5281/zenodo.25443113)

## Summary

This release provides machine-verified pure Hermitian self-orthogonal (HSO) stabilizer quantum error-correcting codes over `GF(4)` (`q = 2`) and `GF(9)` (`q = 3`) that strictly improve the published lower bounds on Markus Grassl's `codetables.de` QECC tables.

| Quantum Code | Field | `r` | `codetables.de` Bound Update | Quasi-Twisted Structure | `H` SHA-256 |
| --- | :---: | :---: | :---: | :---: | --- |
| `[[51, 27, 7]]_2` | `GF(4)` | `12` | `[6, 8]` -> **`[7, 8]`** | `m=17, ell=3, lam=1` | `a1cd2e8db76602c3...` |
| `[[48, 28, 7]]_3` | `GF(9)` | `10` | `[6, 9]` -> **`[7, 9]`** | `m=16, ell=3, lam=1` | `a90bb4322b3dc4b8...` |

## Exact Independent Verification

Run the zero-dependency Python 3 verifier included in this release:

```bash
python3 verify_qecc_q23.py
```

For every code `[[n, n - 2r, d]]_q`, `verify_qecc_q23.py` deterministically verifies:
1. Exact full rank `rank(H) == r` over `GF(q^2)`.
2. Exact Hermitian self-orthogonality `H * H^H == 0` over `GF(q^2)`.
3. Exact `lam`-quasi-twisted shift invariance `rowspace(shift(H)) == rowspace(H)`.
4. Exact deterministic proof that no `<= d - 1` columns are linearly dependent (zero sampling; all `C(51, 6) = 18,009,460` 6-subsets for `[[51, 27, 7]]_2`; all `C(48, 6) = 12,271,512` 6-subsets for `[[48, 28, 7]]_3`), plus a negative mutation control.

## License

MIT License — VerifyHash (`https://verifyhash.com`).

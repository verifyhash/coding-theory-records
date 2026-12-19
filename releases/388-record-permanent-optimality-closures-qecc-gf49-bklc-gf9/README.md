# Permanent Optimality Closures (LB == UB) in codetables.de: Quantum [[73, 63, 5]]_7 and Classical [18, 12, 6]_9

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25412490.svg)](https://doi.org/10.5281/zenodo.25412490)

## Summary

This release provides two explicit, machine-verified **permanent optimality closures (`LB == UB`)** for open Gap-1 entries in Markus Grassl's `codetables.de` database:

| Family | Parameters | Prior `codetables.de` Bounds | New Certified Value | Artifact |
| :--- | :--- | :--- | :--- | :--- |
| Quantum (`q=7`, `GF(49)`) | `[[73, 63, 5]]_7` | `[4, 5]` | **`5` (exact `LB == UB`)** | `codes/q7_73_63_d5_hso.txt` |
| Classical (`GF(9)`) | `[18, 12, 6]_9` | `[5, 6]` | **`6` (exact `LB == UB`)** | `codes/bklc_gf9_18_12_d6.txt` |

Because both codes attain the proven theoretical upper bound listed in `codetables.de`, these table entries are **permanently closed** (`LB == UB`).

## Verification

Run the zero-dependency Python 3 verifier included in this release:

```bash
python3 verify_codes.py
sha256sum -c SHA256SUMS
```

### Mathematical Definitions
- **`[[73, 63, 5]]_7` (`codes/q7_73_63_d5_hso.txt`):** Explicit `5 x 73` generator matrix `H` over `GF(49) = GF(7)[x]/(x^2 - 3)` (encoding `a = a0 + 7*a1`, Frobenius conjugate `conj(a0 + a1*x) = a0 - a1*x`). Verified `rank(H) = 5`, `H * H^H = 0`, and all `126,217` single and pairwise-span projective points in `PG(4, 49)` are distinct and nonzero — proving every `4` columns of `H` (`1,088,430` quadruples) are linearly independent (`d_perp >= 5`). By the Hermitian construction (Ashikhmin–Knill / Ketkar et al., 2006, Theorem 14), this yields a pure `[[73, 63, 5]]_7` quantum stabilizer code.
- **`[18, 12, 6]_9` (`codes/bklc_gf9_18_12_d6.txt`):** Explicit `6 x 18` parity-check matrix `H` over `GF(9) = GF(3)[x]/(x^2 + 1)` (encoding `a = a0 + 3*a1`). Verified `rank(H) = 6` and all `C(18, 5) = 8,568` column quintuples are exhaustively verified linearly independent over `GF(9)`, proving `d >= 6`.

## License

MIT License. Copyright (c) 2026 VerifyHash.

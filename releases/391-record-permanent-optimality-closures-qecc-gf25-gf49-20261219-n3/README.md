# Permanent Optimality Closures (LB == UB) in codetables.de: [[36, 24, 6]]_5, [[75, 65, 5]]_7, [[76, 66, 5]]_7

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25413094.svg)](https://doi.org/10.5281/zenodo.25413094)

## Summary

This release provides 3 explicit, machine-verified **permanent optimality closures (`LB == UB`)** for open Gap-1 entries in Markus Grassl's `codetables.de` database:

| Family | Parameters | Prior `codetables.de` Bounds | New Certified Value | Artifact |
| :--- | :--- | :--- | :--- | :--- |
| Quantum (`q=5`, `GF(25)`) | `[[36, 24, 6]]_5` | `[5, 6]` | **`6` (exact `LB == UB`)** | `codes/q5_36_24_d6_hso.txt` |
| Quantum (`q=7`, `GF(49)`) | `[[75, 65, 5]]_7` | `[4, 5]` | **`5` (exact `LB == UB`)** | `codes/q7_75_65_d5_hso.txt` |
| Quantum (`q=7`, `GF(49)`) | `[[76, 66, 5]]_7` | `[4, 5]` | **`5` (exact `LB == UB`)** | `codes/q7_76_66_d5_hso.txt` |

Because every code attains the proven theoretical upper bound listed in `codetables.de`, these table entries are **permanently closed** (`LB == UB`).

## Verification

Run the zero-dependency Python 3 verifier included in this release:

```bash
python3 verify_codes.py
sha256sum -c SHA256SUMS
```

### Mathematical Definitions
- **`[[36, 24, 6]]_5` (`codes/q5_36_24_d6_hso.txt`):** Explicit `6 x 36` generator matrix `H` over `GF(25) = GF(5)[x]/(x^2 - 2), integer a = a0 + 5*a1, Frobenius conj(a0 + a1*x) = a0 - a1*x`. Verified `rank(H) = 6`, `H * H^H = 0`, and every `5` columns linearly independent (`d_perp >= 6`), closing `[5, 6]` to exact `6` (`LB == UB`) via the Hermitian stabilizer construction (Ketkar et al., 2006, Theorem 14).
- **`[[75, 65, 5]]_7` (`codes/q7_75_65_d5_hso.txt`):** Explicit `5 x 75` generator matrix `H` over `GF(49) = GF(7)[x]/(x^2 - 3), integer a = a0 + 7*a1, Frobenius conj(a0 + a1*x) = a0 - a1*x`. Verified `rank(H) = 5`, `H * H^H = 0`, and every `4` columns linearly independent (`d_perp >= 5`), closing `[4, 5]` to exact `5` (`LB == UB`) via the Hermitian stabilizer construction (Ketkar et al., 2006, Theorem 14).
- **`[[76, 66, 5]]_7` (`codes/q7_76_66_d5_hso.txt`):** Explicit `5 x 76` generator matrix `H` over `GF(49) = GF(7)[x]/(x^2 - 3), integer a = a0 + 7*a1, Frobenius conj(a0 + a1*x) = a0 - a1*x`. Verified `rank(H) = 5`, `H * H^H = 0`, and every `4` columns linearly independent (`d_perp >= 5`), closing `[4, 5]` to exact `5` (`LB == UB`) via the Hermitian stabilizer construction (Ketkar et al., 2006, Theorem 14).

## License

MIT License. Copyright (c) 2026 VerifyHash.

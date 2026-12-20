# Exact Rational Delsarte LP Upper-Bound Certificates for GF(5), GF(8), GF(9), GF(16) Linear Codes on MinT (53 Root Duals, 609 Upper-Bound Reductions up to -3)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25442330.svg)](https://doi.org/10.5281/zenodo.25442330)

## Summary

This release provides **53** non-dominated, zero-floating-point **exact rational Delsarte Linear Programming (LP) dual certificates** over the Hamming association scheme `H(n, q)` for `GF(5), GF(8), GF(9), GF(16)`. Each root certificate supplies explicit non-negative exact rational Krawtchouk coefficients `beta_j in Q_{>=0}` (`beta_0 > 0`) proving `A_q(n, d) <= Lambda(0) / beta_0 < q^k`, thereby ruling out the existence of **both linear and nonlinear** `q`-ary codes of size `>= q^k` and minimum distance `>= d`.

Propagating these `53` exact rational roots via elementary linear code shortening (`[n+1, k+1, d]_q => [n, k, >=d]_q`), puncturing (`[n+1, k, d+1]_q => [n, k, >=d]_q`) strictly lowers **609** live upper-bound entries on the `MinT` (`mint.sbg.ac.at`) linear code database (beyond `codetables.de`'s length/field range) as of `2026-12-20` (`444` by `UB - 1`, `162` by `UB - 2`, `3` by `UB - 3`).

### Breakdown by Finite Field

| Field | Exact Rational Roots | Live Table Reductions | `UB - 2+` | `UB - 3+` | `LB == UB` Closures |
| :---: | ---: | ---: | ---: | ---: | ---: |
| `GF(5)` | `17` | **`149`** | `44` | `0` | **`0`** |
| `GF(8)` | `19` | **`223`** | `51` | `0` | **`0`** |
| `GF(9)` | `14` | **`203`** | `70` | `3` | **`0`** |
| `GF(16)` | `3` | **`34`** | `0` | `0` | **`0`** |
| **Total** | **`53`** | **`609`** | **`165`** | **`3`** | **`0`** |


### Live `MinT` (`mint.sbg.ac.at`) Spot-Checks (`2026-12-20`)

All `12/12` spot-checked high-`n` parameters (beyond `codetables.de`'s length/field range) strictly improve live `MinT`:

| Code | Live `MinT` UB | **Verified New UB** | Reduction |
| :---: | :---: | :---: | :---: |
| `[152, 7]_5` | `118` | **`116`** | `-2` |
| `[153, 7]_5` | `119` | **`117`** | `-2` |
| `[153, 8]_5` | `118` | **`116`** | `-2` |
| `[148, 8]_8` | `124` | **`122`** | `-2` |
| `[149, 8]_8` | `125` | **`123`** | `-2` |
| `[150, 8]_8` | `126` | **`124`** | `-2` |
| `[159, 11]_9` | `133` | **`130`** | `-3` |
| `[160, 11]_9` | `134` | **`131`** | `-3` |
| `[160, 12]_9` | `133` | **`130`** | `-3` |
| `[134, 4]_16` | `124` | **`123`** | `-1` |
| `[134, 9]_16` | `118` | **`117`** | `-1` |
| `[135, 7]_16` | `121` | **`120`** | `-1` |

## Exact Independent Verification (Zero Floating-Point Arithmetic)

Run the standalone zero-dependency Python 3 verifier included in this release:

```bash
python3 verify_delsarte_ub_bundle.py
sha256sum -c SHA256SUMS
```

Using only Python stdlib `fractions.Fraction` and `math.comb` (zero floating-point operations), `verify_delsarte_ub_bundle.py` deterministically verifies all `53` exact rational roots, two mandatory negative mutation controls, and all `609` propagated upper-bound derivations.

## License

MIT License — VerifyHash (`https://verifyhash.com`).

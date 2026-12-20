# Exact Rational Delsarte LP Upper-Bound Certificates for GF(2), GF(3) Linear Codes (50 Root Duals, 1,319 codetables.de/MinT Reductions up to -6)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25442280.svg)](https://doi.org/10.5281/zenodo.25442280)

## Summary

This release provides **50** non-dominated, zero-floating-point **exact rational Delsarte Linear Programming (LP) dual certificates** over the Hamming association scheme `H(n, q)` for `GF(2), GF(3)`. Each root certificate supplies explicit non-negative exact rational Krawtchouk coefficients `beta_j in Q_{>=0}` (`beta_0 > 0`) proving `A_q(n, d) <= Lambda(0) / beta_0 < q^k`, thereby ruling out the existence of **both linear and nonlinear** `q`-ary codes of size `>= q^k` and minimum distance `>= d`.

Propagating these `50` exact rational roots via elementary linear code shortening (`[n+1, k+1, d]_q => [n, k, >=d]_q`), puncturing (`[n+1, k, d+1]_q => [n, k, >=d]_q`) and binary parity extension (`NO [n+1, k, 2r]_2 => NO [n, k, 2r-1]_2`) strictly lowers **1,319** live upper-bound entries on Markus Grassl's `codetables.de/BKLC` database as of `2026-12-20` (`467` by `UB - 1`, `511` by `UB - 2`, `174` by `UB - 3`, `155` by `UB - 4`, `11` by `UB - 5`, `1` by `UB - 6`).

### Breakdown by Finite Field

| Field | Exact Rational Roots | Live Table Reductions | `UB - 2+` | `UB - 3+` | `LB == UB` Closures |
| :---: | ---: | ---: | ---: | ---: | ---: |
| `GF(2)` | `35` | **`709`** | `565` | `330` | **`0`** |
| `GF(3)` | `15` | **`610`** | `287` | `11` | **`0`** |
| **Total** | **`50`** | **`1,319`** | **`852`** | **`341`** | **`0`** |


### Live Double-Table Spot-Checks (`codetables.de/BKLC` & `MinT` `2026-12-20`)

All `8/8` spot-checked parameters strictly improve **both** live `codetables.de/BKLC` and live `MinT` (`mint.sbg.ac.at`):

| Code | Live `codetables.de` | Live `MinT` UB | **Verified New UB** | Gain (`codetables` / `MinT`) |
| :---: | :---: | :---: | :---: | :---: |
| `[256, 53]_2` | `[72, 98]` | `98` | **`92`** | `-6` / `-6` |
| `[251, 52]_2` | `[70, 95]` | `96` | **`90`** | `-5` / `-6` |
| `[252, 52]_2` | `[71, 96]` | `96` | **`91`** | `-5` / `-5` |
| `[252, 53]_2` | `[70, 95]` | `96` | **`90`** | `-5` / `-6` |
| `[210, 30]_3` | `[94, 116]` | `119` | **`113`** | `-3` / `-6` |
| `[211, 30]_3` | `[95, 117]` | `120` | **`114`** | `-3` / `-6` |
| `[211, 31]_3` | `[92, 116]` | `119` | **`113`** | `-3` / `-6` |
| `[212, 31]_3` | `[93, 117]` | `120` | **`114`** | `-3` / `-6` |

## Exact Independent Verification (Zero Floating-Point Arithmetic)

Run the standalone zero-dependency Python 3 verifier included in this release:

```bash
python3 verify_delsarte_ub_bundle.py
sha256sum -c SHA256SUMS
```

Using only Python stdlib `fractions.Fraction` and `math.comb` (zero floating-point operations), `verify_delsarte_ub_bundle.py` deterministically verifies all `50` exact rational roots, two mandatory negative mutation controls, and all `1,319` propagated upper-bound derivations.

## License

MIT License — VerifyHash (`https://verifyhash.com`).

# Exact Rational Delsarte LP Upper-Bound Certificates for GF(2), GF(3), GF(4) Linear Codes (367 Root Duals, 7,334 codetables.de/MinT Reductions up to -6, 2 Permanent Closures)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25441638.svg)](https://doi.org/10.5281/zenodo.25441638)

## Summary

This release provides **367** non-dominated, zero-floating-point **exact rational Delsarte Linear Programming (LP) dual certificates** over the Hamming association scheme `H(n, q)` for `GF(2), GF(3), GF(4)`. Each root certificate supplies explicit non-negative exact rational Krawtchouk coefficients `beta_j in Q_{>=0}` (`beta_0 > 0`) proving `A_q(n, d) <= Lambda(0) / beta_0 < q^k`, thereby ruling out the existence of **both linear and nonlinear** `q`-ary codes of size `>= q^k` and minimum distance `>= d`.

Propagating these `367` exact rational roots via elementary linear code shortening (`[n+1, k+1, d]_q => [n, k, >=d]_q`), puncturing (`[n+1, k, d+1]_q => [n, k, >=d]_q`) and binary parity extension (`NO [n+1, k, 2r]_2 => NO [n, k, 2r-1]_2`) strictly lowers **7,334** live upper-bound entries on Markus Grassl's `codetables.de/BKLC` database as of `2026-12-20` (`3,923` by `UB - 1`, `2,499` by `UB - 2`, `600` by `UB - 3`, `265` by `UB - 4`, `45` by `UB - 5`, `2` by `UB - 6`), including **2** permanent `LB == UB` closures.

### Breakdown by Finite Field

| Field | Exact Rational Roots | Live `codetables.de` Reductions | `UB - 2+` | `UB - 3+` | `LB == UB` Closures |
| :---: | ---: | ---: | ---: | ---: | ---: |
| `GF(2)` | `215` | **`4,946`** | `3,297` | `912` | **`0`** |
| `GF(3)` | `110` | **`2,244`** | `96` | `0` | **`0`** |
| `GF(4)` | `42` | **`144`** | `18` | `0` | **`2`** |
| **Total** | **`367`** | **`7,334`** | **`3,411`** | **`912`** | **`2`** |

### Permanent `LB == UB` Closures

| Code | Field | `codetables.de` (`2026-12-20`) | Verified Exact `d_max` | Exact Rational Proof |
| :---: | :---: | :---: | :---: | --- |
| `[254, 7, 186]_4` | `GF(4)` | `[186, 187]` | **`186` (Exact `LB == UB`)** | Root `#337` (`shorten=0, puncture=0`) |
| `[255, 7, 187]_4` | `GF(4)` | `[187, 188]` | **`187` (Exact `LB == UB`)** | Root `#337` (`shorten=0, puncture=1`) |

### Live Double-Table Spot-Checks (`codetables.de/BKLC` & `MinT` `2026-12-20`)

All `18/18` spot-checked parameters strictly improve **both** live `codetables.de/BKLC` and live `MinT` (`mint.sbg.ac.at`):

| Code | Live `codetables.de` | Live `MinT` UB | **Verified New UB** | Gain (`codetables` / `MinT`) |
| :---: | :---: | :---: | :---: | :---: |
| `[255, 48]_2` | `[76, 100]` | `100` | **`94`** | `-6` / `-6` |
| `[256, 49]_2` | `[76, 100]` | `100` | **`94`** | `-6` / `-6` |
| `[246, 48]_2` | `[70, 95]` | `95` | **`90`** | `-5` / `-5` |
| `[247, 42]_2` | `[82, 99]` | `99` | **`94`** | `-5` / `-5` |
| `[247, 48]_2` | `[71, 96]` | `96` | **`91`** | `-5` / `-5` |
| `[247, 49]_2` | `[69, 95]` | `95` | **`90`** | `-5` / `-5` |
| `[206, 25]_3` | `[97, 117]` | `120` | **`115`** | `-2` / `-5` |
| `[206, 26]_3` | `[95, 116]` | `120` | **`114`** | `-2` / `-6` |
| `[207, 26]_3` | `[96, 117]` | `120` | **`115`** | `-2` / `-5` |
| `[207, 27]_3` | `[95, 116]` | `120` | **`114`** | `-2` / `-6` |
| `[208, 27]_3` | `[96, 117]` | `120` | **`115`** | `-2` / `-5` |
| `[208, 28]_3` | `[95, 116]` | `119` | **`114`** | `-2` / `-5` |
| `[254, 7]_4` | `[186, 187]` | `187` | **`186`** | `-1` / `-1` |
| `[255, 7]_4` | `[187, 188]` | `188` | **`187`** | `-1` / `-1` |
| `[217, 7]_4` | `[154, 160]` | `160` | **`158`** | `-2` / `-2` |
| `[254, 20]_4` | `[150, 171]` | `176` | **`169`** | `-2` / `-7` |
| `[255, 11]_4` | `[175, 183]` | `184` | **`181`** | `-2` / `-3` |
| `[255, 12]_4` | `[172, 181]` | `183` | **`179`** | `-2` / `-4` |

## Exact Independent Verification (Zero Floating-Point Arithmetic)

Run the standalone zero-dependency Python 3 verifier included in this release:

```bash
python3 verify_delsarte_ub_bundle.py
sha256sum -c SHA256SUMS
```

Using only Python stdlib `fractions.Fraction` and `math.comb` (zero floating-point operations), `verify_delsarte_ub_bundle.py` deterministically verifies all `367` exact rational roots, two mandatory negative mutation controls, and all `7,334` propagated upper-bound derivations.

## License

MIT License — VerifyHash (`https://verifyhash.com`).

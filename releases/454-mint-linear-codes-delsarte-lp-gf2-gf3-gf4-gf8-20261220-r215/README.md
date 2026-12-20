# Exact Rational Delsarte LP Upper-Bound Certificates for GF(2), GF(3), GF(4), GF(8) Linear Codes on MinT (215 Root Duals, 1,787 Upper-Bound Reductions up to -7, 3 Permanent Closures)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25442377.svg)](https://doi.org/10.5281/zenodo.25442377)

## Summary

This release provides **215** non-dominated, zero-floating-point **exact rational Delsarte Linear Programming (LP) dual certificates** over the Hamming association scheme `H(n, q)` for `GF(2), GF(3), GF(4), GF(8)`. Each root certificate supplies explicit non-negative exact rational Krawtchouk coefficients `beta_j in Q_{>=0}` (`beta_0 > 0`) proving `A_q(n, d) <= Lambda(0) / beta_0 < q^k`, thereby ruling out the existence of **both linear and nonlinear** `q`-ary codes of size `>= q^k` and minimum distance `>= d`.

Propagating these `215` exact rational roots via elementary linear code shortening (`[n+1, k+1, d]_q => [n, k, >=d]_q`), puncturing (`[n+1, k, d+1]_q => [n, k, >=d]_q`) and binary parity extension (`NO [n+1, k, 2r]_2 => NO [n, k, 2r-1]_2`) strictly lowers **1,787** live upper-bound entries on the `MinT` (`mint.sbg.ac.at`) linear code database (beyond `codetables.de`'s length/field range) as of `2026-12-20` (`375` by `UB - 1`, `547` by `UB - 2`, `228` by `UB - 3`, `220` by `UB - 4`, `268` by `UB - 5`, `136` by `UB - 6`, `13` by `UB - 7`), including **3** permanent `LB == UB` closures.

### Breakdown by Finite Field

| Field | Exact Rational Roots | Live Table Reductions | `UB - 2+` | `UB - 3+` | `LB == UB` Closures |
| :---: | ---: | ---: | ---: | ---: | ---: |
| `GF(2)` | `47` | **`402`** | `291` | `123` | **`0`** |
| `GF(3)` | `86` | **`574`** | `486` | `390` | **`0`** |
| `GF(4)` | `55` | **`407`** | `379` | `296` | **`3`** |
| `GF(8)` | `27` | **`404`** | `256` | `56` | **`0`** |
| **Total** | **`215`** | **`1,787`** | **`1,412`** | **`865`** | **`3`** |

### Permanent `LB == UB` Closures

| Code | Field | `codetables.de` (`2026-12-20`) | Verified Exact `d_max` | Exact Rational Proof |
| :---: | :---: | :---: | :---: | --- |
| `[258, 7, 189]_4` | `GF(4)` | `[189, 190]` | **`189` (Exact `LB == UB`)** | Root `#133` (`shorten=0, puncture=0`) |
| `[259, 7, 190]_4` | `GF(4)` | `[190, 191]` | **`190` (Exact `LB == UB`)** | Root `#133` (`shorten=0, puncture=1`) |
| `[260, 7, 191]_4` | `GF(4)` | `[191, 192]` | **`191` (Exact `LB == UB`)** | Root `#133` (`shorten=0, puncture=2`) |

### Live `MinT` (`mint.sbg.ac.at`) Spot-Checks (`2026-12-20`)

All `11/11` spot-checked high-`n` parameters (beyond `codetables.de`'s length/field range) strictly improve live `MinT`:

| Code | Live `MinT` UB | **Verified New UB** | Reduction |
| :---: | :---: | :---: | :---: |
| `[258, 7]_4` | `190` | **`189`** | `-1` |
| `[259, 7]_4` | `191` | **`190`** | `-1` |
| `[260, 7]_4` | `192` | **`191`** | `-1` |
| `[262, 54]_2` | `100` | **`94`** | `-6` |
| `[263, 55]_2` | `100` | **`94`** | `-6` |
| `[244, 23]_3` | `147` | **`141`** | `-6` |
| `[244, 24]_3` | `146` | **`140`** | `-6` |
| `[258, 20]_4` | `179` | **`172`** | `-7` |
| `[259, 20]_4` | `180` | **`173`** | `-7` |
| `[166, 12]_8` | `136` | **`133`** | `-3` |
| `[166, 14]_8` | `134` | **`131`** | `-3` |

## Exact Independent Verification (Zero Floating-Point Arithmetic)

Run the standalone zero-dependency Python 3 verifier included in this release:

```bash
python3 verify_delsarte_ub_bundle.py
sha256sum -c SHA256SUMS
```

Using only Python stdlib `fractions.Fraction` and `math.comb` (zero floating-point operations), `verify_delsarte_ub_bundle.py` deterministically verifies all `215` exact rational roots, two mandatory negative mutation controls, and all `1,787` propagated upper-bound derivations.

## License

MIT License — VerifyHash (`https://verifyhash.com`).

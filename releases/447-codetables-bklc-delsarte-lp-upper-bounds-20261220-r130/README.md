# Exact Rational Delsarte LP Upper-Bound Certificates for Linear Codes on codetables.de/BKLC (130 Root Duals, 3,085 Upper-Bound Reductions, 4 Permanent Closures)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25441085.svg)](https://doi.org/10.5281/zenodo.25441085)

## Summary

This release provides **130** non-dominated, zero-floating-point **exact rational Delsarte Linear Programming (LP) dual certificates** over the Hamming association scheme `H(n, q)` for `q in {5, 7, 8, 9}`. Each root certificate supplies explicit non-negative exact rational Krawtchouk coefficients `beta_j in Q_{>=0}` (`beta_0 > 0`) proving `A_q(n, d) <= Lambda(0) / beta_0 < q^k`, thereby ruling out the existence of **both linear and nonlinear** `q`-ary codes of size `>= q^k` and minimum distance `>= d`.

Propagating these `130` exact rational roots via elementary linear code shortening (`[n+1, k+1, d]_q => [n, k, >=d]_q`) and puncturing (`[n+1, k, d+1]_q => [n, k, >=d]_q`) strictly lowers **3,085** live upper-bound entries on Markus Grassl's `codetables.de/BKLC` database as of `2026-12-20` (`3,002` by `UB - 1`, `82` by `UB - 2`, and `1` by `UB - 3`: `[124, 17]_9: [79, 98] -> [79, 95]`), including **4** exact `LB == UB` closures on `codetables.de/BKLC`.

*(Scholarly note: all `130` root proofs establish the stronger unrestricted nonlinear bound `A_q(n, d) < q^k` directly via Delsarte's theorem; for small-dimension linear Griesmer parameters such as `k = 4` over `GF(9)`, specialized linear-only non-existence results may also exist in the projective-geometry literature, while these certificates directly update the published `codetables.de/BKLC` upper bounds with machine-checkable rational duals.)*

### Breakdown by Finite Field

| Field | Exact Rational Roots | Live `codetables.de` Reductions | `UB - 2` | `UB - 3` | `LB == UB` Closures |
| :---: | ---: | ---: | ---: | ---: | ---: |
| `GF(5)` | `45` | **`862`** | `0` | `0` | **`1`** |
| `GF(7)` | `8` | **`76`** | `0` | `0` | **`0`** |
| `GF(8)` | `38` | **`1,091`** | `61` | `0` | **`0`** |
| `GF(9)` | `39` | **`1,056`** | `21` | `1` | **`3`** |
| **Total** | **`130`** | **`3,085`** | **`82`** | **`1`** | **`4`** |

### Exact `LB == UB` Closures on Live `codetables.de/BKLC`

| Code | Field | `codetables.de` (`2026-12-20`) | Verified Exact `d_max` | Exact Rational Proof |
| :---: | :---: | :---: | :---: | --- |
| `[123, 7, 93]_5` | `GF(5)` | `[93, 94]` | **`93` (Exact `LB == UB`)** | Root `#0` (`shorten=0, puncture=0`) |
| `[31, 4, 25]_9` | `GF(9)` | `[25, 26]` | **`25` (Exact `LB == UB`)** | Root `#91` (`shorten=0, puncture=0`) |
| `[32, 4, 26]_9` | `GF(9)` | `[26, 27]` | **`26` (Exact `LB == UB`)** | Root `#91` (`shorten=0, puncture=1`) |
| `[72, 4, 62]_9` | `GF(9)` | `[62, 63]` | **`62` (Exact `LB == UB`)** | Root `#93` (`shorten=0, puncture=0`) |

## Exact Independent Verification (Zero Floating-Point Arithmetic)

Run the standalone zero-dependency Python 3 verifier included in this release:

```bash
python3 verify_delsarte_ub_bundle.py
sha256sum -c SHA256SUMS
```

Using only Python stdlib `fractions.Fraction` and `math.comb` (zero floating-point operations), `verify_delsarte_ub_bundle.py` deterministically checks for all `130` roots:
1. `beta_0 > 0` and `beta_j >= 0` for all `j >= 1`.
2. `Lambda(x) = sum_j beta_j K_j(x; n, q) <= 0` for every integer `x in {d, d+1, ..., n}`.
3. Exact rational inequality `Lambda(0) / beta_0 < q^k`.
4. Two mandatory negative mutation controls (testing `d - 1` and negating a coefficient).
5. Exact shortening and puncturing parameter arithmetic for all `3,085` propagated reductions.

## License

MIT License — VerifyHash (`https://verifyhash.com`).

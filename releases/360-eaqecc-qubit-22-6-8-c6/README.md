# A [[22, 6, 8; 6]] entanglement-assisted quantum code over GF(2)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25263764.svg)](https://doi.org/10.5281/zenodo.25263764)

## Problem

An entanglement-assisted quantum error-correcting code (EAQECC) with parameters
`[[n, k, d; c]]_q` encodes `k` logical qudits into `n` physical qudits of local
dimension `q`, using `c` pre-shared maximally entangled pairs, and corrects any
`floor((d-1)/2)` errors. The non-catalytic setting is used throughout
(`c >= k > 1` is *not* reduced).

A GF(q^2)-linear code `C` of length `n` with a `kappa x n` generator matrix `H`
yields an EAQECC with

* `c = rank(H H^dagger)`, where `dagger` is conjugate transpose with `z -> z^q`,
* `k = n - 2*kappa + c`,
* `d >= min { wt(v) : v in C^{perp_h}, v != 0 }` (the *pure* distance), where
  `C^{perp_h} = { v : sum_i u_i conj(v_i) = 0 for all u in C }`.

## New verified value

| code | new lower bound | live bounds (prior art) |
|---|---|---|
| `[[22, 6, d; 6]]_2` | **d >= 8** | `d = 7 .. 12` |

The code is given in `codes/eaqecc_22_6_8_c6.json` by two length-11 vectors
`a, b` over GF(4) defining the `11 x 22` matrix `H = [circ(a) | circ(b)]`,
`circ(v)[i][j] = v[(j-i) mod 11]`. For this `H`:

* `rank(H) = 11`,
* `rank(H H^dagger) = 6` exactly, so `c = 6` and `k = 22 - 22 + 6 = 6`,
* the exact minimum nonzero weight of `C^{perp_h}` (a GF(4)-linear `[22, 11]`
  code) is `8`.

Hence `[[22, 6, 8; 6]]_2` exists, improving the lower bound from `7` to `8`.
The upper bound `12` is unchanged, so the cell remains open.

## Prior art

* Live table: **https://eaqecc.codetables.de/** (qubit table), retrieved
  2026-12-16, lists `[[22, 6, 7-12; 6]]_2`.
* No published construction attaining `d = 8` for this cell was found in the
  2024-2026 literature.

## Verification

```
python3 -I verify_eaqecc_22_6_8_c6.py
```

Prints `[VERIFY PASS]` and exits 0 only after reconstructing `H` from the
stored vectors, recomputing `rank(H)`, `rank(H H^dagger)` and `k` over GF(4)
by exact Gaussian elimination, confirming by direct Hermitian inner products
that the stored dual basis spans `C^{perp_h}`, and computing the minimum weight
of `C^{perp_h}` by exhaustive enumeration of all `4^11 - 1` nonzero codewords.
Fail-closed mutation tests and a rejected inflated-distance claim are included.
Runs in a few seconds with the Python standard library only.

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-16T01:40:22Z`
- **Strongest Prior Published Record Checked:** Live Grassl EAQECC qubit table (https://eaqecc.codetables.de/qubit.php, last updated 2025-07-10) lists [[22, 6, 7-12; 6]]_2 (from length reduction of [[28, 6, 7; 0]]_2 on https://codetables.de/QECC/QECC.php?q=4&n=28&k=6) and [[22, 6, 8-15; 9]]_2 (requiring c=9 ebits, from arXiv:2207.05647); in recent 2026 literature, Yang Li et al. (https://arxiv.org/abs/2607.02170) report [[23, 6, 8; 7]]_2, which is strictly beaten in both length and entanglement by [[22, 6, 8; 6]]_2.
- **Live External Sources Checked:**
  - https://eaqecc.codetables.de/
  - https://eaqecc.codetables.de/qubit.php
  - https://eaqecc.codetables.de/qutrit.php
  - https://codetables.de/QECC/QECC.php?q=4&n=28&k=6
  - https://codetables.de/BKLC/BKLC.php?q=4&n=22&k=11
  - https://arxiv.org/abs/2207.05647
  - https://arxiv.org/abs/2607.02170
  - https://arxiv.org/abs/2609.31300
<!-- VERIFYHASH_PRIOR_ART_END -->

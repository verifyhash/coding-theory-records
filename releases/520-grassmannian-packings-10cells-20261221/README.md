# New Real Grassmannian Packing Lower Bounds (10 Cells, Squared Chordal Distance)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25504480.svg)](https://doi.org/10.5281/zenodo.25504480)

Verified lower-bound certificates improving live real Grassmannian packing records (`https://cohn.mit.edu/grassmannian/` and cross-checked against public 2026 leaderboards) for packing `N` `n`-dimensional subspaces in `R^m` under squared chordal distance `d_c^2(U_i, U_j) = n - ||U_i^T U_j||_F^2`:

| Grassmannian | N | Previous Best `d_c^2` | New Certified Lower Bound | Gain |
|---|---:|---:|---:|---:|
| `G(10, 3)` | 52 | 2.1298836680 | **2.129883742756** | **+0.0000000748** |
| `G(10, 3)` | 54 | 2.1249974641 | **2.124997710275** | **+0.0000002462** |
| `G(10, 3)` | 55 | 2.1230211251 | **2.123022159504** | **+0.0000010344** |
| `G(10, 3)` | 59 | 2.0945773213 | **2.094582793543** | **+0.0000054722** |
| `G(10, 3)` | 60 | 2.0912674395 | **2.091270371969** | **+0.0000029325** |
| `G(10, 3)` | 62 | 2.0854805286 | **2.085483482367** | **+0.0000029538** |
| `G(10, 3)` | 63 | 2.0828473950 | **2.082849557050** | **+0.0000021621** |
| `G(10, 3)` | 64 | 2.0801085027 | **2.080108782604** | **+0.0000002799** |
| `G(10, 4)` | 54 | 2.4405041142 | **2.440504607205** | **+0.0000004930** |
| `G(11, 2)` | 66 | 1.6151316484856001064749387649796729141983 | **1.615430037046** | **+0.0002983886** |

## Independent 80-Digit Verification

Run the bundled zero-dependency verifier (Python 3.10+):

```bash
python3 verify_grassmannian.py
```

The verifier re-orthonormalizes every `m x n` subspace frame via Modified Gram-Schmidt in 80-digit `decimal.Decimal` (`||U_i^T U_i - I_n||_max < 1e-70`), computes all `N(N-1)/2` pairwise squared chordal distances, rounds the minimum strictly downward at the 12th decimal place, and executes a negative mutation control.

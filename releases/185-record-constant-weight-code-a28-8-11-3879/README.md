# New Record Constant-Weight Binary Code: $A(28, 8, 11) \ge 3,879$

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25165278.svg)](https://doi.org/10.5281/zenodo.25165278)

This release provides an explicit binary constant-weight code of length $n = 28$, minimum Hamming distance $d = 8$, constant Hamming weight $w = 11$, and cardinality $M = 3,879$, establishing the new lower bound

$$A(28, 8, 11) \ge 3,879.$$

This improves by **+37** codewords upon the live lower bound $A(28, 8, 11) \ge 3,842$ listed in Andries E. Brouwer's *Bounds for Constant Weight Codes* table (checked 2026-12-13; attributed to Thibaud Francony, 2026-12-07).

---

## Summary & Prior-Art Comparison

| Parameter | Previous Best Lower Bound | This Release | Improvement | Known Upper Bound |
| :--- | :---: | :---: | :---: | :---: |
| $A(28, 8, 11)$ | 3,842 [Fra26, Bro26] | **3,879** | **+37** | 11,896 [KT12, Bro26] |

---

## Algebraic Structure

The code $\mathcal{C} \subset \mathbb{F}_2^{28}$ is invariant under an explicit order-192 permutation group $G_{192} = \langle g_1, g_2 \rangle \le S_{28}$ acting transitively on coordinates $\{0, \dots, 23\}$ and fixing coordinates $\{24, 25, 26, 27\}$ pointwise:

- $g_1 = (0,4,8,12,17,20)(1,5,9,13,16,21)(2,6,10,15,18,22)(3,7,11,14,19,23)$
- $g_2 = (0,22)(1,23)(2,4)(3,5)(6,7)(8,9)(14,15)(16,17)$

Under $G_{192}$, $\mathcal{C}$ decomposes cleanly into **44 disjoint orbits** (all 44 explicit orbit representatives are provided in [`codes/a28_8_11_3879_orbits.json`](codes/a28_8_11_3879_orbits.json), and all 3,879 explicit binary codewords in [`codes/a28_8_11_3879.txt`](codes/a28_8_11_3879.txt)):

### Orbit-Size Decomposition

| Orbit Size | Number of Orbits | Codewords |
| :---: | :---: | :---: |
| 3 | 1 | 3 |
| 6 | 2 | 12 |
| 24 | 13 | 312 |
| 48 | 6 | 288 |
| 96 | 10 | 960 |
| 192 | 12 | 2,304 |
| **Total** | **44** | **3,879** |

### Suffix Stratification on Coordinates $\{24, 25, 26, 27\}$

Every codeword in $\mathcal{C}$ has odd Hamming weight ($1$ or $3$) on the four fixed coordinates $\{24, 25, 26, 27\}$, and hence even Hamming weight ($10$ or $8$) on the 24-coordinate $G_{192}$-domain $\{0, \dots, 23\}$:

| Suffix `(c24 c25 c26 c27)` | Suffix Weight | Weight on `0..23` | Codewords |
| :---: | :---: | :---: | :---: |
| `0001` | 1 | 10 | 648 |
| `0010` | 1 | 10 | 768 |
| `0100` | 1 | 10 | 672 |
| `0111` | 3 | 8 | 264 |
| `1000` | 1 | 10 | 648 |
| `1011` | 3 | 8 | 303 |
| `1101` | 3 | 8 | 312 |
| `1110` | 3 | 8 | 264 |
| **Total** | — | — | **3,879** |

- **Coordinate-weight profile:** Every coordinate $i \in \{0, \dots, 23\}$ has constant column weight **1,521**; the four fixed coordinates $24, 25, 26, 27$ have column weights **1,527, 1,512, 1,599, 1,527** respectively ($24 \times 1521 + 1527 + 1512 + 1599 + 1527 = 42,669 = 3879 \times 11$).
- **Maximality in $J(28, 11)$:** Exhaustive check over all $\binom{28}{11} = 21,474,180$ weight-11 vectors in $\mathbb{F}_2^{28}$ confirms zero additional weight-11 vectors lie at Hamming distance $\ge 8$ from every codeword in $\mathcal{C}$.

### Exact Pairwise Hamming Distance Spectrum

Across all $\binom{3879}{2} = 7,521,381$ unordered pairs of distinct codewords, the exact minimum Hamming distance is **8**:

| Hamming Distance $d$ | Number of Unordered Pairs |
| :---: | :---: |
| 8 | 425,868 |
| 10 | 811,056 |
| 12 | 2,038,416 |
| 14 | 2,367,648 |
| 16 | 1,310,961 |
| 18 | 485,976 |
| 20 | 78,240 |
| 22 | 3,216 |
| **Total** | **7,521,381** |

---

## Independent Verification

Run the standalone zero-dependency Python 3 verifier (checks all 3,879 words, exact weight 11, exact 44-orbit regeneration under $G_{192}$, exhaustive 7,521,381-pair Hamming distance spectrum, and dual fail-closed mutation controls):

```bash
python3 verify_constant_weight_code.py
```

Verify file integrity:

```bash
sha256sum -c SHA256SUMS
```

An independent Magma verification script is also included:

```bash
magma verify_magma.m
```

---

## Repository Contents

- [`codes/a28_8_11_3879.txt`](codes/a28_8_11_3879.txt) — All 3,879 explicit 28-bit weight-11 codewords.
- [`codes/a28_8_11_3879_orbits.json`](codes/a28_8_11_3879_orbits.json) — Generators of $G_{192}$ and all 44 orbit representatives.
- [`codes/index.json`](codes/index.json) — Machine-readable parameters, orbit histogram, and exact distance spectrum.
- [`verify_constant_weight_code.py`](verify_constant_weight_code.py) — Zero-dependency Python 3 exhaustive verifier with dual fail-closed mutation controls.
- [`verify_magma.m`](verify_magma.m) — Independent Magma CAS verification script.
- [`SHA256SUMS`](SHA256SUMS) — SHA-256 checksums for all release files.

---

## References

- **[Bro26]** A. E. Brouwer, *Bounds for Constant Weight Codes*, Eindhoven University of Technology, `https://www.win.tue.nl/~aeb/codes/Andw.html` (checked 2026-12-13).
- **[Fra26]** T. Francony, private communication to A. E. Brouwer (2026-12-07), establishing $A(28, 8, 11) \ge 3842$ in [Bro26].
- **[KT12]** H. K. Kim and P. T. Toan, *Improved Semidefinite Programming Bound on Sizes of Codes*, arXiv:1212.3467 (2012), establishing $A(28, 8, 11) \le 11896$.
- **[BSSS90]** A. E. Brouwer, J. B. Shearer, N. J. A. Sloane, and W. D. Smith, *A new table of constant weight codes*, IEEE Transactions on Information Theory **36**(6), 1334–1380 (1990).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-13T19:47:37Z`
- **Strongest Prior Published Record Checked:** A(28,8,11) >= 3842, Thibaud Francony (email 2026-12-07), listed in A. E. Brouwer's table https://www.win.tue.nl/~aeb/codes/Andw.html, which supersedes the older group code bound of 2688. The upper bound is 11896 (Kim & Toan, arXiv:1212.3467). None of the recent arXiv CW-code papers (2603.00174, 2608.13906, 2610.24025, 2611.24958) gives a value for (28,8,11).
- **Live External Sources Checked:**
  - https://www.win.tue.nl/~aeb/codes/Andw.html (Brouwer live table: 3842 <= A(28,8,11) <= 11896, Fra 2026-12-07 / KT)
  - https://arxiv.org/abs/2608.13906 (Echols, tabu search CW codes: no (28,8,11) entry)
  - https://arxiv.org/abs/2603.00174 (Rosin, automated discovery of CW codes: no (28,8,11) entry)
  - https://arxiv.org/abs/2610.24025 (Dzoba, prescribed-automorphism CW codes: d=6 only)
  - https://arxiv.org/abs/2611.24958 (Iskandar, 13 improved CW codes: d<=6 only)
  - https://arxiv.org/abs/1212.3467 (Kim & Toan SDP upper bound 11896)
  - https://www.combinatorics.org/ojs/index.php/eljc/article/view/v19i4p4/4435 (Smith & Montemanni, permutation-group CW codes)
<!-- VERIFYHASH_PRIOR_ART_END -->

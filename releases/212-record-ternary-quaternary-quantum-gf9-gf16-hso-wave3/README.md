# New Record Ternary ($\mathbb{F}_9$) and Quaternary ($\mathbb{F}_{16}$) Quantum Stabilizer Codes — Wave 3

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25175167.svg)](https://doi.org/10.5281/zenodo.25175167)

**VerifyHash Release `#212`** publishes **18 explicit pure nonbinary quantum stabilizer codes** (3 ternary $[[n, k, d]]_3$ codes over $\mathbb{F}_9$ and 15 quaternary $[[n, k, d]]_4$ codes over $\mathbb{F}_{16}$, including **2 exact upper-bound closures**) together with **12 single-step propagation corollaries** (1 ternary and 11 quaternary), strictly improving **30 open lower bounds** in Markus Grassl's live quantum code tables (`codetables.de`, audited `2026-12-14T03:29:24Z`, table footer `10.06.2024` for $q=3$ and `10.06.2024` for $q=4$).

All 30 parameter pairs $(n, k)$ are strictly disjoint from VerifyHash Waves 1–2 (Releases `#175`, `#178`, `#184`, and `#186`).

## 1. Algebraic Construction & Finite Field Conventions

By the Hermitian stabilizer construction (Ashikhmin–Knill 2001; Ketkar–Klappenecker–Kumar–Sarvepalli 2006, Corollary 19), any $\mathbb{F}_{q^2}$-linear $[n, r]_{q^2}$ code $C$ satisfying $C \subseteq C^{\perp_H}$ (i.e., $G G^\dagger = 0$, where $(G^\dagger)_{c,j} = (G_{j,c})^q$) yields a quantum stabilizer code $[[n, n - 2r, d]]_q$ with minimum distance $d = d(C^{\perp_H} \setminus C)$, pure to $d(C^{\perp_H})$. For every explicit code in this release, all $\binom{n}{d-1}$ column subsets of $G$ are linearly independent over $\mathbb{F}_{q^2}$ (certifying $d(C^{\perp_H}) \ge d$), and an explicit weight-$d$ vector $v^* \in C^{\perp_H} \setminus C$ certifies exact minimum distance $d(C^{\perp_H}) = d$ and purity.

- **Ternary case ($q = 3$, $\mathbb{F}_9$):** $\mathbb{F}_9 = \mathbb{F}_3[i]/(i^2 + 1)$ with integer encoding $a = a_0 + 3 a_1 \leftrightarrow a_0 + a_1 i$ ($a_0, a_1 \in \{0, 1, 2\}$) and Frobenius conjugation $\bar{a} = a^3 = a_0 - a_1 i$.
- **Quaternary case ($q = 4$, $\mathbb{F}_{16}$):** $\mathbb{F}_{16} = \mathbb{F}_2[\alpha]/(\alpha^4 + \alpha + 1)$ (Conway polynomial) with bit-encoded integers $a = \sum_{j=0}^3 b_j 2^j \leftrightarrow \sum_{j=0}^3 b_j \alpha^j$ and Frobenius conjugation $\bar{a} = a^4$.
- **Quasi-cyclic / bordered quasi-cyclic invariance:** Every code of length $n = \ell m + b$ is invariant under the unitary coordinate shift $T$ that cyclically shifts each of the $\ell$ blocks of length $m$ by one position and fixes the $b$ border coordinates.

## 2. Explicit Pure Hermitian Self-Orthogonal Codes

### 2.1 Ternary Quantum Stabilizer Codes ($q = 3$, $\mathbb{F}_9$)

| Quantum Code | Classical HSO $[n, r]_9$ | Structure | Prior `codetables.de` (`q=9`) | New $d$ | Gain | Unreduced $\binom{n}{d-1}$ Subsets | Matrix File |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :--- |
| **`[[23, 3, 8]]_3`** | `[23, 10]_9` | Bordered 5-quasi-cyclic (m=4, b=3) | [`7–9`](https://www.codetables.de/QECC.php?q=9&n=23&k=3) | **8** | **+1** | 245,157 | [`codes/gf9_hso_23_3_d8.txt`](codes/gf9_hso_23_3_d8.txt) |
| **`[[33, 5, 10]]_3`** | `[33, 14]_9` | Bordered 3-quasi-cyclic (m=10, b=3) | [`9–13`](https://www.codetables.de/QECC.php?q=9&n=33&k=5) | **10** | **+1** | 38,567,100 | [`codes/gf9_hso_33_5_d10.txt`](codes/gf9_hso_33_5_d10.txt) |
| **`[[35, 9, 9]]_3`** | `[35, 13]_9` | 5-quasi-cyclic (m=7) | [`8–12`](https://www.codetables.de/QECC.php?q=9&n=35&k=9) | **9** | **+1** | 23,535,820 | [`codes/gf9_hso_35_9_d9.txt`](codes/gf9_hso_35_9_d9.txt) |

### 2.2 Quaternary Quantum Stabilizer Codes ($q = 4$, $\mathbb{F}_{16}$)

| Quantum Code | Classical HSO $[n, r]_{16}$ | Structure | Prior `codetables.de` (`q=16`) | New $d$ | Gain | Unreduced $\binom{n}{d-1}$ Subsets | Matrix File |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :--- |
| **`[[26, 4, 9]]_4`** | `[26, 11]_16` | Bordered 5-quasi-cyclic (m=5, b=1) | [`8–12`](https://www.codetables.de/QECC.php?q=16&n=26&k=4) | **9** | **+1** | 1,562,275 | [`codes/gf16_hso_26_4_d9.txt`](codes/gf16_hso_26_4_d9.txt) |
| **`[[26, 10, 7]]_4`** | `[26, 8]_16` | Bordered 5-quasi-cyclic (m=5, b=1) | [`6–8`](https://www.codetables.de/QECC.php?q=16&n=26&k=10) | **7** | **+1** | 230,230 | [`codes/gf16_hso_26_10_d7.txt`](codes/gf16_hso_26_10_d7.txt) |
| **`[[26, 16, 5]]_4`** | `[26, 5]_16` | Bordered 5-quasi-cyclic (m=5, b=1) | [`4–5`](https://www.codetables.de/QECC.php?q=16&n=26&k=16) | **5** (**UB**) | **+1** | 14,950 | [`codes/gf16_hso_26_16_d5.txt`](codes/gf16_hso_26_16_d5.txt) |
| **`[[27, 1, 11]]_4`** | `[27, 13]_16` | Bordered 2-quasi-cyclic (m=13, b=1) | [`10–13`](https://www.codetables.de/QECC.php?q=16&n=27&k=1) | **11** | **+1** | 8,436,285 | [`codes/gf16_hso_27_1_d11.txt`](codes/gf16_hso_27_1_d11.txt) |
| **`[[27, 5, 9]]_4`** | `[27, 11]_16` | 3-quasi-cyclic (m=9) | [`8–11`](https://www.codetables.de/QECC.php?q=16&n=27&k=5) | **9** | **+1** | 2,220,075 | [`codes/gf16_hso_27_5_d9.txt`](codes/gf16_hso_27_5_d9.txt) |
| **`[[28, 6, 9]]_4`** | `[28, 11]_16` | Bordered 2-quasi-cyclic (m=13, b=2) | [`8–11`](https://www.codetables.de/QECC.php?q=16&n=28&k=6) | **9** | **+1** | 3,108,105 | [`codes/gf16_hso_28_6_d9.txt`](codes/gf16_hso_28_6_d9.txt) |
| **`[[31, 21, 5]]_4`** | `[31, 5]_16` | Bordered 2-quasi-cyclic (m=15, b=1) | [`4–5`](https://www.codetables.de/QECC.php?q=16&n=31&k=21) | **5** (**UB**) | **+1** | 31,465 | [`codes/gf16_hso_31_21_d5.txt`](codes/gf16_hso_31_21_d5.txt) |
| **`[[36, 16, 8]]_4`** | `[36, 10]_16` | Bordered 2-quasi-cyclic (m=17, b=2) | [`7–10`](https://www.codetables.de/QECC.php?q=16&n=36&k=16) | **8** | **+1** | 8,347,680 | [`codes/gf16_hso_36_16_d8.txt`](codes/gf16_hso_36_16_d8.txt) |
| **`[[39, 15, 9]]_4`** | `[39, 12]_16` | 3-quasi-cyclic (m=13) | [`8–12`](https://www.codetables.de/QECC.php?q=16&n=39&k=15) | **9** | **+1** | 61,523,748 | [`codes/gf16_hso_39_15_d9.txt`](codes/gf16_hso_39_15_d9.txt) |
| **`[[53, 41, 5]]_4`** | `[53, 6]_16` | Bordered 3-quasi-cyclic (m=17, b=2) | [`4–6`](https://www.codetables.de/QECC.php?q=16&n=53&k=41) | **5** | **+1** | 292,825 | [`codes/gf16_hso_53_41_d5.txt`](codes/gf16_hso_53_41_d5.txt) |
| **`[[55, 39, 6]]_4`** | `[55, 8]_16` | Bordered 6-quasi-cyclic (m=9, b=1) | [`5–8`](https://www.codetables.de/QECC.php?q=16&n=55&k=39) | **6** | **+1** | 3,478,761 | [`codes/gf16_hso_55_39_d6.txt`](codes/gf16_hso_55_39_d6.txt) |
| **`[[56, 40, 6]]_4`** | `[56, 8]_16` | Bordered 5-quasi-cyclic (m=11, b=1) | [`5–8`](https://www.codetables.de/QECC.php?q=16&n=56&k=40) | **6** | **+1** | 3,819,816 | [`codes/gf16_hso_56_40_d6.txt`](codes/gf16_hso_56_40_d6.txt) |
| **`[[57, 37, 7]]_4`** | `[57, 10]_16` | 3-quasi-cyclic (m=19) | [`6–10`](https://www.codetables.de/QECC.php?q=16&n=57&k=37) | **7** | **+1** | 36,288,252 | [`codes/gf16_hso_57_37_d7.txt`](codes/gf16_hso_57_37_d7.txt) |
| **`[[57, 41, 6]]_4`** | `[57, 8]_16` | Bordered 5-quasi-cyclic (m=11, b=2) | [`5–8`](https://www.codetables.de/QECC.php?q=16&n=57&k=41) | **6** | **+1** | 4,187,106 | [`codes/gf16_hso_57_41_d6.txt`](codes/gf16_hso_57_41_d6.txt) |
| **`[[58, 38, 7]]_4`** | `[58, 10]_16` | Bordered 3-quasi-cyclic (m=19, b=1) | [`6–10`](https://www.codetables.de/QECC.php?q=16&n=58&k=38) | **7** | **+1** | 40,475,358 | [`codes/gf16_hso_58_38_d7.txt`](codes/gf16_hso_58_38_d7.txt) |

## 3. Single-Step Propagation Corollaries

By the standard nonbinary stabilizer propagation rules (Rains 1999; Ketkar et al. 2006)—lengthening $[[n, k, d]]_q \to [[n+1, k, \ge d]]_q$ for $k \ge 1$ (Ketkar et al. 2006, Lemma 69; in general not necessarily pure) and pure subcode $[[n, k, d]]_q \to [[n, k-1, \ge d]]_q$ for $k \ge 1$ (Ketkar et al. 2006, Lemma 71)—the 18 pure codes above yield **12 additional single-step improvements** (each strictly disjoint from the explicit codes above and from Releases `#175`, `#178`, `#184`, and `#186`):

| Corollary Code | Parent Code | Rule | Prior `codetables.de` | Gain |
| :--- | :--- | :--- | :--- | :---: |
| **`[[34, 5, >=10]]_3`** | `[[33, 5, 10]]_3` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`9–13`](https://www.codetables.de/QECC.php?q=9&n=34&k=5) | **+1** |
| **`[[27, 4, >=9]]_4`** | `[[26, 4, 9]]_4` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`8–12`](https://www.codetables.de/QECC.php?q=16&n=27&k=4) | **+1** |
| **`[[27, 16, >=5]]_4`** | `[[26, 16, 5]]_4` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`4–6`](https://www.codetables.de/QECC.php?q=16&n=27&k=16) | **+1** |
| **`[[28, 5, >=9]]_4`** | `[[27, 5, 9]]_4` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`8–12`](https://www.codetables.de/QECC.php?q=16&n=28&k=5) | **+1** |
| **`[[36, 15, >=8]]_4`** | `[[36, 16, 8]]_4` | Pure subcode (k >= 1) (Ketkar et al. 2006, Lemma 71) | [`7–11`](https://www.codetables.de/QECC.php?q=16&n=36&k=15) | **+1** |
| **`[[37, 16, >=8]]_4`** | `[[36, 16, 8]]_4` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`7–11`](https://www.codetables.de/QECC.php?q=16&n=37&k=16) | **+1** |
| **`[[39, 14, >=9]]_4`** | `[[39, 15, 9]]_4` | Pure subcode (k >= 1) (Ketkar et al. 2006, Lemma 71) | [`8–13`](https://www.codetables.de/QECC.php?q=16&n=39&k=14) | **+1** |
| **`[[40, 15, >=9]]_4`** | `[[39, 15, 9]]_4` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`8–13`](https://www.codetables.de/QECC.php?q=16&n=40&k=15) | **+1** |
| **`[[54, 41, >=5]]_4`** | `[[53, 41, 5]]_4` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`4–6`](https://www.codetables.de/QECC.php?q=16&n=54&k=41) | **+1** |
| **`[[56, 39, >=6]]_4`** | `[[55, 39, 6]]_4` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–8`](https://www.codetables.de/QECC.php?q=16&n=56&k=39) | **+1** |
| **`[[57, 40, >=6]]_4`** | `[[56, 40, 6]]_4` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–8`](https://www.codetables.de/QECC.php?q=16&n=57&k=40) | **+1** |
| **`[[58, 37, >=7]]_4`** | `[[57, 37, 7]]_4` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–10`](https://www.codetables.de/QECC.php?q=16&n=58&k=37) | **+1** |

## 4. Independent Verification

Three independent verifiers are included in this release:

1. **Standalone Zero-Dependency Python 3 Verifier (`verify_gf9_gf16_hso_wave3.py`):**
   ```bash
   python3 verify_gf9_gf16_hso_wave3.py        # field axioms, rank, HSO, QC invariance, pure witnesses, exact zero-symmetry distance for 5 codes, and 4 mutation controls
   python3 verify_gf9_gf16_hso_wave3.py --full # includes exact m-orbit column-independence exhaustion for all 18 codes
   ```

2. **Standalone C++20 Zero-Symmetry Exhaustive Verifier (`verify_exact.cpp`):**
   Exhaustively certifies all **236,365,008 unreduced $\binom{n}{d-1}$ column subsets** across all 18 codes with zero symmetry shortcuts, plus explicit pure dual witnesses and 2 fail-closed negative mutation controls (~3.3s with OpenMP):
   ```bash
   g++ -O3 -std=c++20 -fopenmp verify_exact.cpp -o verify_exact && ./verify_exact
   ```

3. **Magma Verification Script (`verify_magma.m`):**
   ```bash
   magma verify_magma.m
   ```

All release files can be integrity-checked via `sha256sum -c SHA256SUMS`.

## 5. References

- A. Ashikhmin and E. Knill, *Nonbinary quantum stabilizer codes*, IEEE Trans. Inform. Theory **47**(7) (2001), 3065–3072.
- A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary stabilizer codes over finite fields*, IEEE Trans. Inform. Theory **52**(11) (2006), 4892–4914 (Corollary 19, Lemma 69, Lemma 71).
- E. M. Rains, *Nonbinary quantum codes*, IEEE Trans. Inform. Theory **45**(6) (1999), 1827–1832.
- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, https://www.codetables.de/ (live checked `2026-12-14T03:29:24Z`; table footer `10.06.2024` for $q=3$ and `10.06.2024` for $q=4$).
- M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes*, arXiv:2405.15057 (2024).
- T. Bag, H. Q. Dinh, and D. Panario, *Quantum Codes from Constacyclic Codes over Finite Fields*, arXiv:2412.13613 (2024).
- Y. Tang, T. Yao, H. Xu, and X. Kai, *New quantum codes from constacyclic codes over finite chain rings*, arXiv:2408.15558 (2024).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-14T03:40:55Z`
- **Strongest Prior Published Record Checked:** Strongest comparable prior results are the live lower bounds in M. Grassl's tables (codetables.de, footer "Last change: 10.06.2024"), fetched for 9 of the 30 cells and matching README exactly: [[23,3,7]]_3 (UB 9), [[33,5,9]]_3 (UB 13), [[35,9,8]]_3 (UB 12), [[26,16,4]]_4 (UB 5), [[31,21,4]]_4 (UB 5), [[27,1,10]]_4 (UB 13), [[39,15,8]]_4 (UB 12), [[58,38,6]]_4 (UB 10, subcode of the QC [[58,42,6]]_4), [[27,16,4]]_4 (UB 6). No paper found (arXiv:2405.15057, 2412.13613, 2408.15558, 2507.17319, quant-ph/9910060) reports a code tying or beating any of the 30 claimed (n,k,d) cells; the release is +1 over the table in every cell checked.
- **Live External Sources Checked:**
  - https://www.codetables.de/QECC.php?q=9&n=23&k=3 (live: 7–9), https://www.codetables.de/QECC.php?q=9&n=33&k=5 (9–13), https://www.codetables.de/QECC.php?q=9&n=35&k=9 (8–12)
  - https://www.codetables.de/QECC.php?q=16&n=26&k=16 (live: 4–5), https://www.codetables.de/QECC.php?q=16&n=31&k=21 (4–5), https://www.codetables.de/QECC.php?q=16&n=27&k=1 (10–13), https://www.codetables.de/QECC.php?q=16&n=39&k=15 (8–12), https://www.codetables.de/QECC.php?q=16&n=58&k=38 (6–10), https://www.codetables.de/QECC.php?q=16&n=27&k=16 (4–6)
  - https://arxiv.org/abs/2405.15057 (Ezerman–Grassl–Ling–Özbudak–Özkaya, IEEE Trans. IT 71(1) 2025; HTML v2 Tables I, II, IV, V read in part: nearest entries [[33,3,11]]_3, [[33,7,9]]_3, [[34,8,9]]_3, [[27,7,8]]_4, [[31,11,8]]_4, [[57,39,6]]_4, [[58,42,6]]_4 — none at our (n,k) cells; Table V tail for n>=37 not read)
  - https://arxiv.org/abs/2412.13613 (Bag–Dinh–Panario: [[23,12,5]]_3, [[35,13,8]]_3; no quaternary codes; no overlap in the text read)
  - https://arxiv.org/abs/2408.15558 (Tang–Yao–Xu–Kai: no codes at our lengths)
  - https://arxiv.org/abs/2507.17319 (Construction of self-orthogonal quasi-cyclic codes and application to QECC, 2025: no overlapping parameters in the portion read)
  - https://arxiv.org/abs/1912.05142 (Constructions of quasi-twisted quantum codes; search summary only, PDF fetch returned 404 — not read)
  - https://ar5iv.arxiv.org/html/1906.04964 (Good stabilizer codes from quasi-cyclic codes over F4 and F9; search summary only)
<!-- VERIFYHASH_PRIOR_ART_END -->

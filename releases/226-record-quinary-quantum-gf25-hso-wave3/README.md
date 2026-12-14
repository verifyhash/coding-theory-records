# New Record Quinary Quantum Stabilizer Codes over $\mathbb{F}_{25}$ — Wave 3

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25180332.svg)](https://doi.org/10.5281/zenodo.25180332)

This release presents **14 explicit pure Hermitian self-orthogonal (HSO) linear codes** over $\mathbb{F}_{25}$, yielding **14 pure quinary quantum stabilizer codes** $[[n, n - 2r, d]]_5$ via the Ashikhmin–Knill (2001) / Ketkar–Klappenecker–Kumar–Sarvepalli (2006) Hermitian construction, together with **2 single-step lengthening corollaries** (Ketkar et al. 2006, Lemma 69). In total, this release strictly improves **16 open lower bounds** in Markus Grassl's live quantum code tables (`codetables.de`, $q = 5$ / `q=25`, audited `2026-12-14T06:46:08Z`, table footer `Last change: 10.06.2024`), including **4 consecutive exact upper-bound closures** (`[[37, 27, 5]]_5`, `[[38, 28, 5]]_5`, `[[39, 29, 5]]_5`, `[[40, 30, 5]]_5`) achieving the exact maximum possible minimum distance.

All 16 improved parameter cells are strictly disjoint from VerifyHash Releases `#179` and `#193` as well as from recent 2024–2026 arXiv quinary quantum stabilizer code tables (`arXiv:2405.15057`, `arXiv:2412.13613`, `arXiv:2606.14253`, and `arXiv:2607.16069`).

## 1. Finite Field and Hermitian Convention

- **Field:** $\mathbb{F}_{25} = \mathbb{F}_5[w] / (w^2 + 4w + 2)$ (Conway polynomial; $w^2 = w + 3$, $w$ primitive of order 24).
- **Element encoding:** Integer $a = a_0 + 5 a_1 \in \{0, 1, \dots, 24\}$ represents $a_0 + a_1 w$ with $a_0, a_1 \in \{0, 1, 2, 3, 4\}$.
- **Hermitian conjugation:** Frobenius involution $\overline{x} = x^5$, with Hermitian inner product $\langle u, v \rangle_H = \sum_{i=1}^n u_i v_i^5$.
- **Quantum stabilizer correspondence (Ketkar et al. 2006, Corollary 19):** An $[n, r]_{25}$ linear code $C$ with full-rank generator matrix $G \in \mathbb{F}_{25}^{r \times n}$ satisfying $G G^\dagger = 0$ ($C \subseteq C^{\perp_H}$) and dual minimum distance $d = d(C^{\perp_H})$ yields a **pure** quinary quantum stabilizer code $[[n, n - 2r, d]]_5$. Every explicit code below is further accompanied by an explicit weight-$d$ pure dual codeword $v^* \in C^{\perp_H} \setminus C$, certifying both $d(C^{\perp_H}) = d$ and purity directly.

## 2. Explicit Pure Hermitian Self-Orthogonal Codes ($q = 5$, $\mathbb{F}_{25}$)

| Quantum Code | Classical HSO $[n, r]_{25}$ | Algebraic Structure | Prior `codetables.de` (`q=25`) | New $d$ | Gain | Unreduced $\binom{n}{d-1}$ Subsets | Matrix File |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :--- |
| **`[[19, 7, 6]]_5`** | `[19, 6]_25` | Bordered 3-quasi-cyclic (m=6, b=1) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=25&n=19&k=7) | **6** | **+1** | 11,628 | [`codes/gf25_hso_19_7_d6.txt`](codes/gf25_hso_19_7_d6.txt) |
| **`[[20, 6, 7]]_5`** | `[20, 7]_25` | Bordered 3-quasi-cyclic (m=6, b=2) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=25&n=20&k=6) | **7** | **+1** | 38,760 | [`codes/gf25_hso_20_6_d7.txt`](codes/gf25_hso_20_6_d7.txt) |
| **`[[23, 11, 6]]_5`** | `[23, 6]_25` | Bordered 2-quasi-cyclic (m=11, b=1) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=25&n=23&k=11) | **6** | **+1** | 33,649 | [`codes/gf25_hso_23_11_d6.txt`](codes/gf25_hso_23_11_d6.txt) |
| **`[[25, 13, 6]]_5`** | `[25, 6]_25` | Bordered 2-quasi-cyclic (m=12, b=1) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=25&n=25&k=13) | **6** | **+1** | 53,130 | [`codes/gf25_hso_25_13_d6.txt`](codes/gf25_hso_25_13_d6.txt) |
| **`[[28, 10, 8]]_5`** | `[28, 9]_25` | Bordered 3-quasi-cyclic (m=9, b=1) | [`7–10`](https://www.codetables.de/QECC/QECC.php?q=25&n=28&k=10) | **8** | **+1** | 1,184,040 | [`codes/gf25_hso_28_10_d8.txt`](codes/gf25_hso_28_10_d8.txt) |
| **`[[32, 10, 9]]_5`** | `[32, 11]_25` | 4-quasi-cyclic (m=8) | [`8–12`](https://www.codetables.de/QECC/QECC.php?q=25&n=32&k=10) | **9** | **+1** | 10,518,300 | [`codes/gf25_hso_32_10_d9.txt`](codes/gf25_hso_32_10_d9.txt) |
| **`[[33, 17, 7]]_5`** | `[33, 8]_25` | Bordered 4-quasi-cyclic (m=8, b=1) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=25&n=33&k=17) | **7** | **+1** | 1,107,568 | [`codes/gf25_hso_33_17_d7.txt`](codes/gf25_hso_33_17_d7.txt) |
| **`[[34, 12, 9]]_5`** | `[34, 11]_25` | Bordered 3-quasi-cyclic (m=11, b=1) | [`8–12`](https://www.codetables.de/QECC/QECC.php?q=25&n=34&k=12) | **9** | **+1** | 18,156,204 | [`codes/gf25_hso_34_12_d9.txt`](codes/gf25_hso_34_12_d9.txt) |
| **`[[34, 14, 8]]_5`** | `[34, 10]_25` | Bordered 4-quasi-cyclic (m=8, b=2) | [`7–11`](https://www.codetables.de/QECC/QECC.php?q=25&n=34&k=14) | **8** | **+1** | 5,379,616 | [`codes/gf25_hso_34_14_d8.txt`](codes/gf25_hso_34_14_d8.txt) |
| **`[[37, 17, 8]]_5`** | `[37, 10]_25` | Bordered 3-quasi-cyclic (m=12, b=1) | [`7–10`](https://www.codetables.de/QECC/QECC.php?q=25&n=37&k=17) | **8** | **+1** | 10,295,472 | [`codes/gf25_hso_37_17_d8.txt`](codes/gf25_hso_37_17_d8.txt) |
| **`[[37, 27, 5]]_5`** | `[37, 5]_25` | Bordered 3-quasi-cyclic (m=12, b=1) | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=25&n=37&k=27) | **5** (**UB**) | **+1** | 66,045 | [`codes/gf25_hso_37_27_d5.txt`](codes/gf25_hso_37_27_d5.txt) |
| **`[[38, 28, 5]]_5`** | `[38, 5]_25` | Bordered 3-quasi-cyclic (m=12, b=2) | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=25&n=38&k=28) | **5** (**UB**) | **+1** | 73,815 | [`codes/gf25_hso_38_28_d5.txt`](codes/gf25_hso_38_28_d5.txt) |
| **`[[39, 29, 5]]_5`** | `[39, 5]_25` | 3-quasi-cyclic (m=13) | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=25&n=39&k=29) | **5** (**UB**) | **+1** | 82,251 | [`codes/gf25_hso_39_29_d5.txt`](codes/gf25_hso_39_29_d5.txt) |
| **`[[40, 30, 5]]_5`** | `[40, 5]_25` | Bordered 3-quasi-cyclic (m=13, b=1) | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=25&n=40&k=30) | **5** (**UB**) | **+1** | 91,390 | [`codes/gf25_hso_40_30_d5.txt`](codes/gf25_hso_40_30_d5.txt) |

> **Note on Upper-Bound Closures:** The four distance-5 codes `[[37, 27, 5]]_5`, `[[38, 28, 5]]_5`, `[[39, 29, 5]]_5`, `[[40, 30, 5]]_5` close their respective `codetables.de` intervals `4–5` to exact equality (`5`), establishing optimal pure quinary quantum stabilizer codes at these parameters.

## 3. Single-Step Propagation Corollaries

By the nonbinary stabilizer lengthening rule $[[n, k, d]]_q \to [[n + 1, k, \ge d]]_q$ for $k \ge 1$ (Rains 1999; Ketkar et al. 2006, Lemma 69; in general not necessarily pure), the explicit codes above yield **2 additional single-step improvements** (strictly disjoint from the 14 explicit codes above, Releases `#179` and `#193`, and 2024–2026 arXiv tables):

| Corollary Code | Parent Code | Rule | Prior `codetables.de` (`q=25`) | Gain |
| :--- | :--- | :--- | :--- | :---: |
| **`[[29, 10, >=8]]_5`** | `[[28, 10, 8]]_5` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`7–10`](https://www.codetables.de/QECC/QECC.php?q=25&n=29&k=10) | **+1** |
| **`[[35, 12, >=9]]_5`** | `[[34, 12, 9]]_5` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`8–12`](https://www.codetables.de/QECC/QECC.php?q=25&n=35&k=12) | **+1** |

## 4. Independent Verification

Three independent verifiers are included in this release:

1. **Standalone Zero-Dependency Python 3 Verifier (`verify_gf25_hso_wave3.py`):**
   ```bash
   python3 verify_gf25_hso_wave3.py        # field axioms, rank, HSO, QC invariance, pure witnesses, exact zero-symmetry distance for 8 codes (incl. all 4 UB closures), and 4 mutation controls
   python3 verify_gf25_hso_wave3.py --full # includes exact m-orbit column-independence exhaustion for all 14 codes
   ```

2. **Standalone C++20 Zero-Symmetry Exhaustive Verifier (`verify_exact.cpp`):**
   Exhaustively certifies all **47,091,868 unreduced $\binom{n}{d-1}$ column subsets** across all 14 codes with zero symmetry shortcuts, plus explicit pure weight-$d$ dual witnesses and 2 fail-closed negative mutation controls (~0.8s with OpenMP):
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
- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, https://www.codetables.de/ (live checked `2026-12-14T06:46:08Z`; table footer `Last change: 10.06.2024` for $q = 5$ / `q=25`).
- M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes*, arXiv:2405.15057 (2024); IEEE Trans. Inform. Theory **71**(1) (2025).
- T. Bag, H. Q. Dinh, and D. Panario, *New Nonbinary Quantum Codes from Quasi-Twisted Codes with Scalar and Matrix Twists*, arXiv:2412.13613 (2024).
- M. Cao and K. Zhou, *Quantum codes and optimal pure quantum $(r,\delta)$-LRCs via the MP construction*, arXiv:2606.14253 (2026).
- R. Egan, P. Ó Catháin, and A. Švob, *Complex generalised weighing matrices in centraliser algebras of monomial representations*, arXiv:2607.16069 (2026).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-14T06:56:40Z`
- **Strongest Prior Published Record Checked:** The strongest prior results are the live entries in Grassl's codetables.de q=25 (quinary) tables. I fetched two of them: [[39,29,4]]_5 with upper bound 5 (stored generator matrix) and [[32,10,8]]_5 (shortened from [[33,9,9]]_5). The README's claimed baseline intervals give the other 14. The nearest literature table is arXiv:2210.08716, Table 7 (e.g. [[22,10,6]]_5, [[26,12,6]]_5, [[26,16,5]]_5). None of its codes ties or dominates any of the 16 claimed cells, directly or through standard propagation. No published code reaches [[19,7,6]], [[20,6,7]], [[23,11,6]], [[25,13,6]], [[28,10,8]], [[29,10,8]], [[32,10,9]], [[33,17,7]], [[34,12,9]], [[35,12,9]], [[34,14,8]], [[37,17,8]], or [[37..40, 27..30, 5]]_5 in any source I found.
- **Live External Sources Checked:**
  - https://www.codetables.de/QECC/QECC.php?q=25&n=39&k=29 (fetched live: [[39,29]]_5 LB 4, UB 5, stored generator matrix; footer Last change 10.06.2024)
  - https://www.codetables.de/QECC/QECC.php?q=25&n=32&k=10 (fetched live: [[32,10]]_5 LB 8, UB 12, from [[33,9,9]] by shortening)
  - https://arxiv.org/abs/2210.08716 (Hermitian dual-containing QC codes; Table 7 'New QECCs over F5': [[8,2,4]],[[12,6,4]],[[14,0,7]],[[14,2,6]],[[16,0,8]],[[16,2,7]],[[16,4,6]],[[16,6,5]],[[22,10,6]],[[26,12,6]],[[26,16,5]],[[32,26,5]] (the last one is a typo: it violates the quantum Singleton bound); none ties or beats, or yields by propagation, any of the 16 claimed cells)
  - https://arxiv.org/abs/2507.17319 (self-orthogonal QC codes; its only q=5 family has length >= 50, so nothing comparable)
  - https://arxiv.org/abs/2405.15057 (Ezerman–Grassl–Ling–Özbudak–Özkaya nearly self-orthogonal QT codes; cited in the README)
  - https://arxiv.org/abs/2412.13613 (Bag–Dinh–Panario QT scalar/matrix twists; q=5 codes are length ~84+; cited)
  - https://arxiv.org/abs/2108.03567 (Aydin–Liu–Yoshino database of quantum codes, q<=29; quantumcodes.info was unreachable: ECONNRESET)
  - https://arxiv.org/abs/1804.08213 and https://arxiv.org/pdf/2302.06169 (quantum MDS constructions over F_{q^2}, limited to n <= q^2+1 = 26 for q=5, so nothing comparable at n=37-40)
<!-- VERIFYHASH_PRIOR_ART_END -->

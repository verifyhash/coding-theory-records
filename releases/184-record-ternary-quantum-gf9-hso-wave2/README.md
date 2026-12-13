# New Record Ternary Quantum Stabilizer Codes `[[n, k, d]]_3` from Explicit `GF(9)`-Linear Hermitian Self-Orthogonal Codes (Wave 2)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25167765.svg)](https://doi.org/10.5281/zenodo.25167765)

This release provides **8 explicit `GF(9)`-linear Hermitian self-orthogonal (HSO) codes** $[n, r]_9$ ($G G^\dagger = 0$ over $\mathbb{F}_9 = \mathbb{F}_3[i]/(i^2 + 1)$) yielding **8 new pure ternary quantum stabilizer codes** $[[n, n - 2r, d]]_3$ via the Hermitian construction (Ashikhmin–Knill 2001; Ketkar et al. 2006, Corollary 19), including **2 exact upper-bound closures** (`[[13, 1, 6]]_3` and `[[20, 10, 5]]_3`), together with **3 single-step pure-lengthening corollaries** (standard pure-stabilizer lengthening for $k \ge 1$, Ketkar et al. 2006, Lemma 69).

Collectively, these explicit witnesses strictly raise **11 open lower bounds** in Markus Grassl's live *Bounds on the minimum distance of quantum codes* database (`codetables.de`, $q = 3$ / parameter `q=9` corresponding to the $\mathbb{F}_{3^2}$ stabilizer field: full table [`Tables_color.php?q=9`](https://codetables.de/QECC/Tables_color.php?q=9&n0=1&n1=100&k0=0&k1=100) last changed `23.05.2024`, per-cell pages [`QECC.php?q=9&n=<n>&k=<k>`](https://codetables.de/QECC.php?q=9&n=13&k=1) last changed `10.06.2024`, all 11 cells directly fetched and verified live on `2026-12-13`). The two upper-bound closures (`[[13, 1, 6]]_3` and `[[20, 10, 5]]_3`) match the live `codetables.de` upper bounds (`6` and `5`, respectively); in addition, `[[20, 10, 6]]_3` is independently excluded by the proven quantum-MDS length bound $n \le q^2 + d - 2 = 13$. None of the 11 parameter sets appear in open-access 2024–2026 ternary quantum code preprints checked (`arXiv:2405.15057`; `arXiv:2412.13613`; `arXiv:2412.13616`; `arXiv:2512.16482`; `arXiv:2607.12242`) or VerifyHash Release #175 (`[[25,5,8]]_3`, `[[31,9,8]]_3`, `[[42,22,7]]_3`, `[[43,22,>=7]]_3`), and no matching parameters were found in web/abstract checks of Z. Li et al. (IEICE E108-A(2), 2025, member-only tables). Notably, `[[43, 23, 7]]_3` strictly strengthens Release #175's lengthening corollary `[[43, 22, >=7]]_3` by $+1$ logical qutrit.

---

## 1. Summary of 8 Direct Explicit `GF(9)` HSO Record Codes

All parameters below are generated directly from [`codes/index.json`](codes/index.json) and certified by both `verify_gf9_hso_codes.py` and the zero-symmetry exact C++20 verifier `verify_dperp_exact.cpp` (confirming $G G^\dagger = 0$, $\operatorname{rank}_{\mathbb{F}_9}(G) = r$, zero codewords of weight $< d$ in $C^{\perp_H}$, and an explicit witness codeword $v^* \in C^{\perp_H} \setminus C$ of exact weight $d$).

| Code ID | Pure Quantum Code | Classical HSO Code | Live `codetables.de` (`QECC.php?q=9`) | New Exact `d` | Algebraic Structure |
| :--- | :--- | :--- | :---: | :---: | :--- |
| `q3_13_1_d6` | `[[13, 1, 6]]_3` | `[13, 6]_9` | [`5..6`](https://codetables.de/QECC.php?q=9&n=13&k=1) | **6** (**UB closure (exact optimum)**) | Bordered 6-quasi-cyclic (m=2, ell=6, b=1, lam=1, border_omega=-1) |
| `q3_20_10_d5` | `[[20, 10, 5]]_3` | `[20, 5]_9` | [`4..5`](https://codetables.de/QECC.php?q=9&n=20&k=10) | **5** (**UB closure (exact optimum)**) | 4-quasi-cyclic (m=5, ell=4, b=0, lam=1) |
| `q3_21_5_d7` | `[[21, 5, 7]]_3` | `[21, 8]_9` | [`6..8`](https://codetables.de/QECC.php?q=9&n=21&k=5) | **7** (+1) | Bordered 4-quasi-cyclic (m=5, ell=4, b=1, lam=1, border_omega=1) |
| `q3_22_6_d7` | `[[22, 6, 7]]_3` | `[22, 8]_9` | [`6..8`](https://codetables.de/QECC.php?q=9&n=22&k=6) | **7** (+1) | Bordered negacyclic 3-quasi-twisted (m=7, ell=3, b=1, lam=-1, border_omega=-1) |
| `q3_28_8_d8` | `[[28, 8, 8]]_3` | `[28, 10]_9` | [`7..10`](https://codetables.de/QECC.php?q=9&n=28&k=8) | **8** (+1) | Negacyclic 2-quasi-twisted (m=14, ell=2, b=0, lam=-1) |
| `q3_31_13_d7` | `[[31, 13, 7]]_3` | `[31, 9]_9` | [`6..9`](https://codetables.de/QECC.php?q=9&n=31&k=13) | **7** (+1) | Bordered 3-quasi-cyclic (m=10, ell=3, b=1, lam=1, border_omega=-1) |
| `q3_35_17_d7` | `[[35, 17, 7]]_3` | `[35, 9]_9` | [`6..9`](https://codetables.de/QECC.php?q=9&n=35&k=17) | **7** (+1) | Bordered 2-quasi-cyclic (m=17, ell=2, b=1, lam=1, border_omega=1) |
| `q3_43_23_d7` | `[[43, 23, 7]]_3` | `[43, 10]_9` | [`6..9`](https://codetables.de/QECC.php?q=9&n=43&k=23) | **7** (+1) | Bordered 3-quasi-cyclic (m=14, ell=3, b=1, lam=1, border_omega=-1) |

---

## 2. Three Single-Step Lengthening Corollaries

By the standard pure-stabilizer lengthening propagation rule (Ketkar et al. 2006, Lemma 69), any pure stabilizer code $[[n, k, d]]_q$ with $k \ge 1$ yields a stabilizer code $[[n + 1, k, \ge d]]_q$. Applying this single-step rule to our direct witnesses raises 3 additional open entries on live `codetables.de` (`QECC.php?q=9`, $q = 3$):

| Corollary Quantum Code | Live `codetables.de` (`QECC.php?q=9`) | New Lower Bound | Derivation |
| :--- | :---: | :---: | :--- |
| `[[22, 5, >=7]]_3` | [`6..8`](https://codetables.de/QECC.php?q=9&n=22&k=5) | **>=7** (+1) | Single-step pure lengthening (Ketkar et al. 2006, Lemma 69) from `[[21,5,7]]_3` |
| `[[23, 6, >=7]]_3` | [`6..8`](https://codetables.de/QECC.php?q=9&n=23&k=6) | **>=7** (+1) | Single-step pure lengthening (Ketkar et al. 2006, Lemma 69) from `[[22,6,7]]_3` |
| `[[29, 8, >=8]]_3` | [`7..10`](https://codetables.de/QECC.php?q=9&n=29&k=8) | **>=8** (+1) | Single-step pure lengthening (Ketkar et al. 2006, Lemma 69) from `[[28,8,8]]_3` |

---

## 3. Algebraic Convention

- **Field representation:** $\mathbb{F}_9 = \mathbb{F}_3[i] / (i^2 + 1)$, with Frobenius conjugation $\overline{a + b i} = (a + b i)^3 = a - b i$.
- **Integer encoding in `codes/*.json`:** Each element $a + b i \in \mathbb{F}_9$ ($a, b \in \{0, 1, 2\}$) is encoded as the integer $x = a + 3b \in \{0, \dots, 8\}$.
- **Hermitian inner product:** $\langle u, v \rangle_H = \sum_{j=0}^{n-1} u_j v_j^3 \in \mathbb{F}_9$. A linear $[n, r]_9$ code $C$ with generator matrix $G$ is Hermitian self-orthogonal iff $G G^\dagger = 0$, where $(G^\dagger)_{j,i} = G_{i,j}^3$.
- **Pure quantum stabilizer code:** Since $C \subseteq C^{\perp_H}$, setting $d = d(C^{\perp_H})$ yields a pure $[[n, n - 2r, d]]_3$ ternary quantum stabilizer code.
- **Constacyclic / bordered invariance:** Each code $C$ is invariant under the monomial Hermitian isometry applying the $\lambda$-constacyclic shift on $\ell$ blocks of length $m$ while scaling the $b \in \{0, 1\}$ border column by $\omega \in \{1, -1\}$ ($n = \ell m + b$, $\lambda \in \{1, -1\} \subset U_4(\mathbb{F}_9)$).

---

## 4. Independent Verification

### A. Zero-Dependency Python Verifier
```bash
python3 verify_gf9_hso_codes.py
```
Verifies $G G^\dagger = 0$, full rank $\operatorname{rank}_{\mathbb{F}_9}(G) = r$, exact constacyclic/bordered shift invariance, exact weight-$d$ witness codewords $v^* \in C^{\perp_H} \setminus C$, pure-Python zero-symmetry exact $d(C^{\perp_H})$ proofs for `[[20, 10, 5]]_3` and `[[13, 1, 6]]_3`, and 3 fail-closed mutation controls.

### B. Zero-Symmetry Exact C++20 Dual-Distance Verifier (`< 4s` for all 8 codes)
```bash
g++ -O3 -std=c++20 -pthread verify_dperp_exact.cpp -o verify_dperp_exact
./verify_dperp_exact
```
Certifies all 8 codes without assuming any automorphism symmetry by exhaustive meet-in-the-middle verification of all dual weights $1 \le w < d$, explicit weight-$d$ witness verification in $C^{\perp_H} \setminus C$, and 2 fail-closed negative mutation controls.

### C. Magma Computer Algebra Verification
```bash
magma verify_magma.m
```

---

## 5. Prior-Art Citations

1. M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, [https://codetables.de/QECC/](https://codetables.de/QECC/) (qutrit $q = 3$ table indexed by stabilizer field size `q=9`: [`Tables_color.php?q=9&n0=1&n1=100&k0=0&k1=100`](https://codetables.de/QECC/Tables_color.php?q=9&n0=1&n1=100&k0=0&k1=100), last change `23.05.2024`; individual cell lookups `https://codetables.de/QECC.php?q=9&n=<n>&k=<k>`, last change `10.06.2024`; all 11 cells directly fetched live `2026-12-13`).
2. A. Ashikhmin and E. Knill, *Nonbinary quantum stabilizer codes*, IEEE Trans. Inform. Theory **47**(7), 3065–3072 (2001).
3. A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary Stabilizer Codes Over Finite Fields*, IEEE Trans. Inform. Theory **52**(11), 4892–4914 (2006).
4. E. M. Rains, *Nonbinary quantum codes*, IEEE Trans. Inform. Theory **45**(6), 1827–1832 (1999).
5. Z. Li, R. Li, C. Guan, L. Lu, H. Song, and Q. Fu, *Ternary Quantum Codes Constructed from a Class of Quasi-Twisted Codes*, IEICE Trans. Fundamentals **E108-A**(2), 117–122 (2025), 2024EAP1055.
6. M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes*, `arXiv:2405.15057` (2024).
7. T. Bag, H. Q. Dinh, and D. Panario, *New Nonbinary Quantum Codes from Quasi-Twisted Codes with Scalar and Matrix Twists*, `arXiv:2412.13613` (2024–2026).
8. T. Bag and D. Panario, *Quantum Codes from Group Codes*, `arXiv:2412.13616` (2024).
9. O. Campion, F. Hernando, and G. McGuire, *New Quantum Stabilizer Codes from generalized Monomial-Cartesian Codes constructed using two different generalized Reed-Solomon codes*, `arXiv:2512.16482` (2025).
10. L. Lu, R. Yang, Y. Liu, Q. Fu, and G. Guo, *Hermitian Hulls of Cyclic Codes and Exact Dual Distances of Extended Linear Codes*, `arXiv:2607.12242` (2026).
11. M. F. Ezerman, S. Ling, B. Özkaya, and P. Solé, *Good Stabilizer Codes from Quasi-Cyclic Codes over $\mathbb{F}_4$ and $\mathbb{F}_9$*, `arXiv:1906.04964` (2019).
12. C. Guan, R. Li, L. Lu, Y. Liu, and H. Song, *On construction of quantum codes with dual-containing quasi-cyclic codes*, `arXiv:2210.08716` (2022).
13. P. Seneviratne, H. Cuff, A. Koletsos, K. Seekamp, and A. Thananopavarn, *New Qutrit Codes from Pure and Bordered Multidimensional Circulant Construction*, `arXiv:2312.12288` (2023).
14. K. Abdukhalikov and G. K. Verma, *Quasi-twisted codes and their connection with additive constacyclic codes over finite fields*, `arXiv:2603.06309` (2026).
15. J. Lv, R. Li, and Y. Yao, *Extended quasi-cyclic constructions of quantum codes and entanglement-assisted quantum codes*, `arXiv:2009.02543` (2020).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-13T22:05:09Z`
- **Strongest Prior Published Record Checked:** Markus Grassl, codetables.de quantum code tables (q=9 pages, headed [[n,k]]_3), fetched live 2026-12-13: lower..upper bounds [[13,1]] 5..6, [[20,10]] 4..5, [[21,5]] 6..8, [[22,5]] 6..8, [[22,6]] 6..8, [[23,6]] 6..8, [[28,8]] 7..10, [[29,8]] 7..10, [[31,13]] 6..9, [[35,17]] 6..9, [[43,23]] 6..9. Every claimed d exceeds the listed lower bound by exactly 1, and the two claimed closures equal the listed upper bounds. No public source found that states any of the 11 parameter sets or a dominating code. Caveat: the codetables footer is dated 10.06.2024, and two 2026 journal papers claiming new record ternary codes (Zhang-Li-Xing, IJTP 65:84; QIP 25:14) could not be read, so their parameters are unverified in either direction.
- **Live External Sources Checked:**
  - https://codetables.de/QECC.php?q=9&n=13&k=1 (plus the 10 other per-cell pages for (20,10),(21,5),(22,6),(28,8),(31,13),(35,17),(43,23),(22,5),(23,6),(29,8); all 11 fetched live 2026-12-13, bounds match README exactly: 5..6, 4..5, 6..8, 6..8, 7..10, 6..9, 6..9, 6..9, 6..8, 6..8, 7..10; footer 'Last change: 10.06.2024')
  - https://arxiv.org/pdf/1906.04964 (Ezerman-Ling-Ozkaya-Sole, Good Stabilizer Codes from Quasi-Cyclic Codes over F4 and F9) - search hit, cited in README
  - https://arxiv.org/pdf/2405.15057 (Ezerman-Grassl-Ling-Ozbudak-Ozkaya, nearly self-orthogonal QT codes) - search hit, cited in README
  - https://arxiv.org/pdf/2412.13613 (Bag-Dinh-Panario, QT codes with scalar and matrix twists) - search hit, cited in README
  - https://arxiv.org/pdf/2009.02543 (Lv-Li-Yao, extended QC quantum codes) - search hit, cited in README
  - https://arxiv.org/pdf/2312.12288 (Seneviratne et al., qutrit MDC codes; lengths 51-57 only) - search hit, cited in README
  - https://www.jstage.jst.go.jp/article/transfun/E108.A/2/E108.A_2024EAP1055/_article (Z. Li et al., IEICE E108-A(2) 2025, 16 new ternary codes; tables not readable) - cited in README
  - https://link.springer.com/article/10.1007/s10773-026-06280-x (Zhang, Li, Xing, Some New Ternary Quantum Stabilizer Codes From Classical Quasi-twisted Codes, Int J Theor Phys 65:84, 9 Mar 2026; abstract claims six record-breaking ternary codes; login-walled, parameters NOT readable; NOT cited in README)
<!-- VERIFYHASH_PRIOR_ART_END -->

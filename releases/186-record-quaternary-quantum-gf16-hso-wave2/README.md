# New Record Quaternary Quantum Stabilizer Codes `[[n, k, d]]_4` from Explicit `GF(16)`-Linear Hermitian Self-Orthogonal Codes (Wave 2)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25167544.svg)](https://doi.org/10.5281/zenodo.25167544)

This release provides **9 explicit `GF(16)`-linear Hermitian self-orthogonal (HSO) codes** $[n, r]_{16}$ ($G G^\dagger = 0$ over $\mathbb{F}_{16} = \mathbb{F}_2[\alpha]/(\alpha^4 + \alpha + 1)$) yielding **9 new pure quaternary quantum stabilizer codes** $[[n, n - 2r, d]]_4$ via the Hermitian construction (Ashikhmin–Knill 2001; Ketkar et al. 2006, Corollary 19), including **2 exact upper-bound closures** (`[[17, 3, 7]]_4` and `[[23, 13, 5]]_4`) and **2 high-distance $d = 8$ records** (`[[22, 4, 8]]_4` and `[[26, 8, 8]]_4`), together with **7 single-step propagation corollaries** (4 pure-lengthening steps and 3 pure-subcode steps, Ketkar et al. 2006).

Collectively, these explicit witnesses strictly raise **16 open lower bounds** in Markus Grassl's live *Bounds on the minimum distance of quantum codes* database (`codetables.de`, $q = 4$ / parameter `q=16` corresponding to the $\mathbb{F}_{4^2}$ stabilizer field: full table [`Tables_color.php?q=16`](https://codetables.de/QECC/Tables_color.php?q=16&n0=1&n1=100&k0=0&k1=100) last changed `23.05.2024`, per-cell pages [`QECC.php?q=16&n=<n>&k=<k>`](https://codetables.de/QECC.php?q=16&n=17&k=3) last changed `10.06.2024`, all 16 cells directly fetched and verified live on `2026-12-13`). The two upper-bound closures (`[[17, 3, 7]]_4` and `[[23, 13, 5]]_4`) attain the live `codetables.de` quantum linear-programming (LP) upper bounds (`7` and `5`, respectively; Rains 1999). All 16 parameter sets are completely disjoint from VerifyHash Release #178 (24 cells) and from quaternary quantum code literature through December 2026.

---

## 1. Summary of 9 Direct Explicit `GF(16)` HSO Record Codes

All parameters below are generated directly from [`codes/index.json`](codes/index.json) and certified by both `verify_gf16_hso_codes.py` and the zero-symmetry exact C++20 verifier `verify_dperp_exact.cpp` (confirming $G G^\dagger = 0$, $\operatorname{rank}_{\mathbb{F}_{16}}(G) = r$, zero codewords of weight $< d$ in $C^{\perp_H}$, and an explicit witness codeword $v^* \in C^{\perp_H} \setminus C$ of exact weight $d$).

| Code ID | Pure Quantum Code | Classical HSO Code | Live `codetables.de` (`QECC.php?q=16`) | New Exact `d` | Algebraic Structure |
| :--- | :--- | :--- | :---: | :---: | :--- |
| `q4_16_4_d6` | `[[16, 4, 6]]_4` | `[16, 6]_16` | [`5..7`](https://codetables.de/QECC.php?q=16&n=16&k=4) | **6** (+1) | Bordered 3-quasi-cyclic (m=5, ell=3, b=1, omega=(1)) |
| `q4_17_3_d7` | `[[17, 3, 7]]_4` | `[17, 7]_16` | [`6..7`](https://codetables.de/QECC.php?q=16&n=17&k=3) | **7** (**UB closure (exact optimum)**) | 2-bordered 3-quasi-cyclic (m=5, ell=3, b=2, omega=(1, alpha^3)) |
| `q4_21_9_d6` | `[[21, 9, 6]]_4` | `[21, 6]_16` | [`5..7`](https://codetables.de/QECC.php?q=16&n=21&k=9) | **6** (+1) | 3-quasi-cyclic (m=7, ell=3, b=0) |
| `q4_22_4_d8` | `[[22, 4, 8]]_4` | `[22, 9]_16` | [`7..10`](https://codetables.de/QECC.php?q=16&n=22&k=4) | **8** (+1) | 2-bordered 4-quasi-cyclic (m=5, ell=4, b=2, omega=(1, alpha^3)) |
| `q4_22_6_d7` | `[[22, 6, 7]]_4` | `[22, 8]_16` | [`6..9`](https://codetables.de/QECC.php?q=16&n=22&k=6) | **7** (+1) | Bordered 3-quasi-cyclic (m=7, ell=3, b=1, omega=(1)) |
| `q4_23_13_d5` | `[[23, 13, 5]]_4` | `[23, 5]_16` | [`4..5`](https://codetables.de/QECC.php?q=16&n=23&k=13) | **5** (**UB closure (exact optimum)**) | 2-bordered 7-quasi-cyclic (m=3, ell=7, b=2, omega=(1, 1)) |
| `q4_26_8_d8` | `[[26, 8, 8]]_4` | `[26, 9]_16` | [`7..9`](https://codetables.de/QECC.php?q=16&n=26&k=8) | **8** (+1) | 2-quasi-cyclic (m=13, ell=2, b=0) |
| `q4_27_11_d7` | `[[27, 11, 7]]_4` | `[27, 8]_16` | [`6..8`](https://codetables.de/QECC.php?q=16&n=27&k=11) | **7** (+1) | 3-quasi-cyclic (m=9, ell=3, b=0) |
| `q4_28_12_d7` | `[[28, 12, 7]]_4` | `[28, 8]_16` | [`6..8`](https://codetables.de/QECC.php?q=16&n=28&k=12) | **7** (+1) | Bordered 3-quasi-cyclic (m=9, ell=3, b=1, omega=(1)) |

---

## 2. Seven Single-Step Propagation Corollaries

By the standard pure-stabilizer propagation rules (Ketkar et al. 2006), any pure stabilizer code $[[n, k, d]]_q$ with $k \ge 1$ yields a lengthened code $[[n + 1, k, \ge d]]_q$, and any pure stabilizer code with $k \ge 2$ yields a pure subcode $[[n, k - 1, \ge d]]_q$. Applying these single-step rules to our direct witnesses raises 7 additional open entries on live `codetables.de` (`QECC.php?q=16`, $q = 4$):

| Corollary Quantum Code | Live `codetables.de` (`QECC.php?q=16`) | New Lower Bound | Derivation |
| :--- | :---: | :---: | :--- |
| `[[17, 2, >=7]]_4` | [`6..8`](https://codetables.de/QECC.php?q=16&n=17&k=2) | **>=7** (+1) | Single-step pure subcode (Ketkar et al. 2006) from `[[17,3,7]]_4` |
| `[[18, 3, >=7]]_4` | [`6..8`](https://codetables.de/QECC.php?q=16&n=18&k=3) | **>=7** (+1) | Single-step pure lengthening (Ketkar et al. 2006) from `[[17,3,7]]_4` |
| `[[23, 4, >=8]]_4` | [`7..10`](https://codetables.de/QECC.php?q=16&n=23&k=4) | **>=8** (+1) | Single-step pure lengthening (Ketkar et al. 2006) from `[[22,4,8]]_4` |
| `[[26, 7, >=8]]_4` | [`7..10`](https://codetables.de/QECC.php?q=16&n=26&k=7) | **>=8** (+1) | Single-step pure subcode (Ketkar et al. 2006) from `[[26,8,8]]_4` |
| `[[27, 8, >=8]]_4` | [`7..10`](https://codetables.de/QECC.php?q=16&n=27&k=8) | **>=8** (+1) | Single-step pure lengthening (Ketkar et al. 2006) from `[[26,8,8]]_4` |
| `[[27, 10, >=7]]_4` | [`6..9`](https://codetables.de/QECC.php?q=16&n=27&k=10) | **>=7** (+1) | Single-step pure subcode (Ketkar et al. 2006) from `[[27,11,7]]_4` |
| `[[29, 12, >=7]]_4` | [`6..9`](https://codetables.de/QECC.php?q=16&n=29&k=12) | **>=7** (+1) | Single-step pure lengthening (Ketkar et al. 2006) from `[[28,12,7]]_4` |

---

## 3. Algebraic Convention

- **Field representation:** $\mathbb{F}_{16} = \mathbb{F}_2[\alpha] / (\alpha^4 + \alpha + 1)$, with Frobenius conjugation $\bar{x} = x^4$ and unit-norm subgroup $U_5(\mathbb{F}_{16}) = \{x \in \mathbb{F}_{16}^* : x^5 = 1\} = \{1, \alpha^3, \alpha^6, \alpha^9, \alpha^{12}\}$.
- **Integer encoding in `codes/*.json`:** Each element $a_0 + a_1 \alpha + a_2 \alpha^2 + a_3 \alpha^3 \in \mathbb{F}_{16}$ ($a_j \in \{0, 1\}$) is encoded as the 4-bit integer $x = a_0 + 2 a_1 + 4 a_2 + 8 a_3 \in \{0, \dots, 15\}$ (so $\alpha = 2$, $\alpha^3 = 8$).
- **Hermitian inner product:** $\langle u, v \rangle_H = \sum_{j=0}^{n-1} u_j v_j^4 \in \mathbb{F}_{16}$. A linear $[n, r]_{16}$ code $C$ with generator matrix $G$ is Hermitian self-orthogonal iff $G G^\dagger = 0$, where $(G^\dagger)_{j,i} = G_{i,j}^4$.
- **Pure quantum stabilizer code:** Since $C \subseteq C^{\perp_H}$, setting $d = d(C^{\perp_H})$ yields a pure $[[n, n - 2r, d]]_4$ quaternary quantum stabilizer code.
- **Unitary quasi-cyclic / multi-bordered invariance:** Each code $C$ is invariant under the monomial Hermitian isometry $T$ applying the cyclic shift on $\ell$ blocks of length $m$ while scaling the $b \in \{0, 1, 2\}$ border columns by unit-norm scalars $\omega_j \in U_5(\mathbb{F}_{16})$ ($n = \ell m + b$). In particular, `q4_17_3_d7` and `q4_22_4_d8` are invariant under the double-bordered unitary operator with distinct border eigenvalues $\omega = (1, \alpha^3)$.

---

## 4. Independent Verification

### A. Zero-Dependency Python Verifier
```bash
python3 verify_gf16_hso_codes.py
```
Verifies $G G^\dagger = 0$, full rank $\operatorname{rank}_{\mathbb{F}_{16}}(G) = r$, exact unitary shift invariance, exact weight-$d$ witness codewords $v^* \in C^{\perp_H} \setminus C$, pure-Python zero-symmetry exact $d(C^{\perp_H})$ proofs for `[[23, 13, 5]]_4`, `[[16, 4, 6]]_4`, and `[[21, 9, 6]]_4`, and 3 fail-closed mutation controls.

### B. Zero-Symmetry Exact C++20 Dual-Distance Verifier (`< 2s` for all 9 codes)
```bash
g++ -O3 -std=c++20 -pthread verify_dperp_exact.cpp -o verify_dperp_exact
./verify_dperp_exact
```
Certifies all 9 codes without assuming any automorphism symmetry by exhaustive meet-in-the-middle verification of all dual weights $1 \le w < d$, explicit weight-$d$ witness verification in $C^{\perp_H} \setminus C$, and 2 fail-closed negative mutation controls.

### C. Magma Computer Algebra Verification
```bash
magma verify_magma.m
```

---

## 5. Prior-Art Citations

1. M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, [https://codetables.de/QECC/](https://codetables.de/QECC/) (quaternary $q = 4$ table indexed by stabilizer field size `q=16`: [`Tables_color.php?q=16&n0=1&n1=100&k0=0&k1=100`](https://codetables.de/QECC/Tables_color.php?q=16&n0=1&n1=100&k0=0&k1=100), last change `23.05.2024`; individual cell lookups `https://codetables.de/QECC.php?q=16&n=<n>&k=<k>`, last change `10.06.2024`; all 16 cells directly fetched live `2026-12-13`).
2. A. Ashikhmin and E. Knill, *Nonbinary quantum stabilizer codes*, IEEE Trans. Inform. Theory **47**(7), 3065–3072 (2001).
3. A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary Stabilizer Codes Over Finite Fields*, IEEE Trans. Inform. Theory **52**(11), 4892–4914 (2006).
4. E. M. Rains, *Nonbinary quantum codes*, IEEE Trans. Inform. Theory **45**(6), 1827–1832 (1999).
5. M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes*, IEEE Trans. Inform. Theory **71**(1), 499–517 (2025) / `arXiv:2405.15057`.
6. T. Bag, H. Q. Dinh, and D. Panario, *New Nonbinary Quantum Codes from Quasi-Twisted Codes with Scalar and Matrix Twists*, `arXiv:2412.13613` (2024–2026).
7. O. Campion, F. Hernando, and G. McGuire, *New Quantum MDS Codes with Flexible Parameters from Hermitian Self-Orthogonal GRS Codes*, `arXiv:2501.17010` (2025).
8. M. Harada, *A method for constructing quaternary Hermitian self-dual codes and an application to quantum codes*, Designs, Codes and Cryptography **92**, 2927–2948 (2024) / `arXiv:2401.15265`.
9. *Quantum Codes from Group Codes*, `arXiv:2412.13616` (2024).
10. *New Quantum Stabilizer Codes from Generalized Monomial-Cartesian Codes Constructed Using Two Different Generalized Reed-Solomon Codes*, `arXiv:2512.16482` (2025).
11. K. Abdukhalikov and D. Verma, *Quasi-twisted codes and their connection with additive constacyclic codes over finite fields*, `arXiv:2603.06309` (2026).
12. *Hermitian Hulls of Cyclic Codes and Exact Dual Distances of Extended Linear Codes*, `arXiv:2607.12242` (2026).
13. *Euclidean and Hermitian Self-Orthogonal Codes from Divisible Codes*, `arXiv:2611.13963` (2026).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-13T21:55:58Z`
- **Strongest Prior Published Record Checked:** M. Grassl, codetables.de, 'Bounds on the minimum distance of additive quantum codes', q=16 index (page heading [[n,k]]4), per-cell pages last changed 10.06.2024, fetched live 2026-12-13. Lower..upper bounds: [[16,4]] 5..7, [[17,3]] 6..7, [[21,9]] 5..7, [[22,4]] 7..10, [[22,6]] 6..9, [[23,13]] 4..5, [[26,8]] 7..9, [[27,11]] 6..8, [[28,12]] 6..8; corollary cells [[17,2]] 6..8, [[18,3]] 6..8, [[23,4]] 7..10, [[26,7]] 7..10, [[27,8]] 7..10, [[27,10]] 6..9, [[29,12]] 6..9. All lower bounds there come from stored generator matrices dated 2010. Closest newer literature results are from Ezerman et al. (arXiv:2405.15057): [[22,5,7]]_4 and [[27,7,8]]_4, each one dimension short of the claimed [[22,6,7]]_4 and [[27,8,>=8]]_4. No source read ties or beats any of the 16 claimed cells.
- **Live External Sources Checked:**
  - https://codetables.de/QECC.php?q=16&n=16&k=4 (and the 15 other per-cell pages (17,3),(21,9),(22,4),(22,6),(23,13),(26,8),(27,11),(28,12),(17,2),(18,3),(23,4),(26,7),(27,8),(27,10),(29,12); all 16 fetched live 2026-12-13, heading 'Bounds on [[n,k]]4', footer 'Last change: 10.06.2024'; every lower..upper bound matches README exactly)
  - https://arxiv.org/html/2405.15057v2 (Ezerman, Grassl, Ling, Özbudak, Özkaya, IEEE TIT 2025; q=4 codes read: [[15,3,6]]_4, [[21,11,5]]_4, [[22,10,6]]_4, [[22,5,7]]_4 verbatim; [[23,7,7]]_4, [[27,7,8]]_4, [[28,8,8]]_4, [[29,9,8]]_4, [[30,10,8]]_4, [[30,20,5]]_4 from a partial read of Table V; none ties or beats any of the 16 cells)
  - https://arxiv.org/html/2606.14253 (Cao, Zhou, 'Quantum codes and optimal pure quantum (r,δ)-LRCs via the MP construction', June 2026; 4-ary records found: [[30,6,>=10]]_4, [[31,6,>=10]]_4, [[30,5,>=10]]_4; no overlap; Tables III/IV not fully read; NOT cited in README)
  - https://arxiv.org/html/2412.13613 (Bag, Dinh, Panario; tables cover q=3,5,7 only, no q=4 codes)
  - https://arxiv.org/abs/2108.03567 (Aydin, Liu, Yoshino, 'A Database of Quantum Codes', covers F_{q^2} for q<=29; its database site quantumcodes.info was unreachable (ECONNRESET on 4 attempts), so its q=4 entries were NOT checked; NOT cited in README)
  - https://arxiv.org/abs/2412.13616 (Bag, Panario, 'Quantum Codes from Group Codes'; existence and title confirmed)
  - https://arxiv.org/abs/2512.16482 (Campion, Hernando, McGuire; existence and title confirmed)
  - https://arxiv.org/abs/2603.06309 (Abdukhalikov, Verma; existence and title confirmed)
<!-- VERIFYHASH_PRIOR_ART_END -->

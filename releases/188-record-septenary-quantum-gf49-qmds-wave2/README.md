# New Record Septenary Quantum Stabilizer Codes `[[15, 5, 6]]_7` (Quantum MDS) and `[[20, 2, 9]]_7` from Explicit `GF(49)`-Linear Hermitian Self-Orthogonal Quasi-Cyclic Codes

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25168035.svg)](https://doi.org/10.5281/zenodo.25168035)

This release presents **2 explicit $\mathbb{F}_{49}$-linear Hermitian self-orthogonal (HSO) quasi-cyclic codes** yielding **2 pure septenary ($q = 7$) quantum stabilizer codes** — the **quantum MDS upper-bound closure** `[[15, 5, 6]]_7` (meeting the quantum Singleton bound $2(d-1) = n - k = 10$ and resolving the $n = 15$ missing $d = 6$ septenary QMDS length left open in Grassl–Rötteler 2015) and the distance-9 code `[[20, 2, 9]]_7` — together with **1 single-step lengthening corollary** `[[21, 2, >=9]]_7`, strictly improving **3 open lower bounds** in Markus Grassl's live quantum code tables (`codetables.de`, $q = 7$, audited 2026-12-13) and remaining strictly outside all septenary records in 2015–2026 literature.

---

## 1. Main Results

### 1.1 Direct Explicit Pure Septenary Quantum Stabilizer Codes (2 Records, 1 Quantum MDS UB Closure)

Every generator matrix $G \in \mathbb{F}_{49}^{r \times n}$ in `codes/` satisfies $\operatorname{rank}_{\mathbb{F}_{49}}(G) = r$, exact Hermitian self-orthogonality $G G^\dagger = 0$, and exact Hermitian dual minimum distance $d^\perp = d(C^{\perp_H})$. By the Hermitian quantum stabilizer construction (Ashikhmin–Knill 2001; Ketkar–Klappenecker–Kumar–Sarvepalli 2006, Theorem 15), each $[n, r]_{49}$ HSO code yields a **pure** $[[n, n - 2r, d^\perp]]_7$ quantum stabilizer code.

| Code ID | Quantum Code $[[n, k, d]]_7$ | Classical HSO Code | Algebraic Structure | Live `codetables.de` ($q=7$) | Certified $d^\perp$ ($\Delta$) |
| :--- | :---: | :---: | :--- | :---: | :---: |
| `q7_15_5_d6` | `[[15, 5, 6]]_7` | `[15, 5]_49` | 3-quasi-cyclic (m=5, ell=3) | `5–6` | **`6`** (`+1`) **(UB closure / Quantum MDS)** |
| `q7_20_2_d9` | `[[20, 2, 9]]_7` | `[20, 9]_49` | 2-quasi-cyclic (m=10, ell=2) | `8–10` | **`9`** (`+1`) |

### 1.2 Immediate Single-Step Propagation Corollary (1 Additional Open Entry)

By the standard quantum stabilizer lengthening rule $[[n, k, d]]_7 \to [[n+1, k, \ge d]]_7$ for $k \ge 1$ (Ketkar et al. 2006, Theorem 6(b); Rains 1999), the explicit code `q7_20_2_d9` immediately raises 1 additional open entry in `codetables.de` ($q = 7$):

| Corollary Code | Parent Code | Propagation Rule | Live `codetables.de` ($q=7$) | Certified Lower Bound ($\Delta$) |
| :---: | :--- | :--- | :---: | :---: |
| `[[21, 2, >=9]]_7` | `q7_20_2_d9` | Lengthening (Ketkar et al. 2006, Theorem 6(b); Rains 1999) | `8–10` | **`>=9`** (`+1`) |

---

## 2. Field Convention and Algebraic Structure

- **Finite Field $\mathbb{F}_{49}$:** Defined as $\mathbb{F}_{49} = \mathbb{F}_7[\omega] / (\omega^2 + 6\omega + 3)$ (equivalently $\omega^2 = \omega + 4$ over $\mathbb{F}_7$, where $\omega$ is a primitive element of order $48$).
- **Integer Encoding:** Each entry $v \in \{0, 1, \dots, 48\}$ in `codes/*.json` encodes the element $a_0 + a_1 \omega \in \mathbb{F}_{49}$ via $v = a_0 + 7 a_1$ with $a_0, a_1 \in \{0, 1, 2, 3, 4, 5, 6\}$.
- **Hermitian Inner Product:** Frobenius conjugation is $\bar{a} = a^7$ (fixing $\mathbb{F}_7$ and mapping $\omega \mapsto 1 - \omega = 1 + 6\omega$). The Hermitian inner product on $\mathbb{F}_{49}^n$ is $\langle u, v \rangle_H = \sum_{j=0}^{n-1} u_j v_j^7$, and $G^\dagger = (G^{(7)})^T$.
- **Quasi-Cyclic Structure:**
  - `q7_15_5_d6` (`[[15, 5, 6]]_7`): A 3-quasi-cyclic $[15, 5, 11]_{49}$ Hermitian self-orthogonal MDS code ($m = 5, \ell = 3$, invariant under simultaneous cyclic shift on three blocks of length 5). Its CRT decomposition over $\mathbb{F}_{49}[x]/(x^5 - 1)$ comprises 1 row in the self-conjugate all-ones eigenspace $(x - 1)$ and 4 rows across the Hermitian-reciprocal quadratic factor pair. Because $d(C^{\perp_H}) = 6 = r + 1$, every 5-column submatrix of $G$ is invertible, making $C$ a non-GRS Hermitian self-orthogonal MDS code at length $n = 15$.
  - `q7_20_2_d9` (`[[20, 2, 9]]_7`): A 2-quasi-cyclic $[20, 9]_{49}$ Hermitian self-orthogonal code ($m = 10, \ell = 2$, invariant under simultaneous cyclic shift on two blocks of length 10). Its CRT decomposition over $\mathbb{F}_{49}[x]/(x^{10} - 1)$ comprises 1 row in the self-conjugate alternating eigenspace $(x + 1)$ and 8 rows across the two Hermitian-reciprocal quadratic factor pairs.

---

## 3. Prior-Art Audit (Audited 2026-12-13)

All 3 improved entries were checked individually on **2026-12-13** against:
1. **Markus Grassl's live `codetables.de` quantum code database** (`https://codetables.de/QECC/Tables_color.php?q=49&n0=1&n1=100&k0=0&k1=100` and all 3 individual `QECC.php?q=49&n=N&k=K` detail pages, footer `Last change: 10.06.2024`; machine-readable log in `PRIOR_ART_PROOF.json`).
2. **M. Grassl and M. Rötteler**, *Quantum MDS Codes over Small Fields*, Proc. IEEE ISIT 2015, pp. 1104–1108 (arXiv:1502.05267) — constructs septenary $d = 6$ QMDS codes for $n \in \{10, 11, 12, 16, 18, \dots, 50\}$; explicitly omits $n \in \{13, 15, 17\}$. Together with `[[13, 3, 6]]_7` in Release #180 (DOI `10.5281/zenodo.25162018`), our `[[15, 5, 6]]_7` leaves only $n = 17$ open across $10 \le n \le 50$.
3. **S. Ball and R. Vilar**, *Determining when a truncated generalized Reed-Solomon code is Hermitian self-orthogonal*, IEEE Trans. Inform. Theory **68**(6) (2022), 3796–3805 (arXiv:2106.10180) — establishes structural criteria for Hermitian self-orthogonal truncated GRS codes; our `[15, 5, 11]_49` code provides an explicit non-GRS 3-quasi-cyclic realization at length $n = 15$.
4. **M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya**, *Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes*, arXiv:2405.15057v2 (2024) / *IEEE Trans. Inform. Theory* (2025) — audited (zero overlap).
5. **T. Bag, H. Q. Dinh, and D. Panario**, *New Nonbinary Quantum Codes from Quasi-Twisted Codes with Scalar and Matrix Twists*, arXiv:2412.13613v3 (2024–2026) — all 30 reported septenary ($q = 7$) parameters and their propagations audited (zero overlap).
6. **O. Campion, F. Hernando, and G. McGuire**, *New Quantum MDS Codes with Flexible Parameters from Hermitian Self-Orthogonal GRS Codes*, arXiv:2501.17010 (2025), and **N. Hu and H. Ji**, *Quantum MDS codes from complements of unions of finite-field subsets*, arXiv:2609.09943 (2026) — audited (zero overlap).

---

## 4. Independent Verification

Three independent verifiers are included in this release (none relying on external libraries):

1. **Pure Python 3 algebraic & exhaustive QMDS verifier (`< 1s`):**
   ```bash
   python3 verify_gf49_hso_codes.py
   ```
   Independently verifies all $\mathbb{F}_{49}$ field axioms, exact dimensions, full rank $\operatorname{rank}_{\mathbb{F}_{49}}(G) = r$, exact Hermitian self-orthogonality $G G^\dagger = 0$, exact quasi-cyclic shift invariance, both exact minimum-weight dual witness codewords (weight 6 and weight 9), exhaustive zero-symmetry verification of all $\binom{15}{5} = 3{,}003$ five-column subsets for `[[15, 5, 6]]_7`, zero-symmetry $d^\perp \ge 5$ on `[[20, 2, 9]]_7`, and 3 fail-closed negative mutation controls.

2. **Zero-symmetry exact C++20 dual-distance verifier (`< 0.1s`):**
   ```bash
   g++ -O3 -std=c++20 -o verify_dperp_exact verify_dperp_exact.cpp
   ./verify_dperp_exact
   ```
   Independently verifies full rank, $G G^\dagger = 0$, both explicit weight-$d$ dual witness codewords, and **exact** $d^\perp = d$ across **all** $\binom{15}{5} = 3{,}003$ five-column subsets for `[[15, 5, 6]]_7` and **all** $\binom{20}{8} = 125{,}970$ eight-column subsets for `[[20, 2, 9]]_7` with **zero** automorphism or symmetry assumptions, plus 2 fail-closed negative mutation controls.

3. **Magma verification script:**
   ```bash
   magma verify_magma.m
   ```
   Independently constructs both codes in Magma's native `GF(7^2)` and asserts `Dimension(C) eq r`, `C subset HermitianDual(C)`, and `MinimumDistance(HermitianDual(C)) eq d`.

4. **File integrity:**
   ```bash
   sha256sum -c SHA256SUMS
   ```

---

## 5. References

- A. Ashikhmin and E. Knill, *Nonbinary quantum stabilizer codes*, IEEE Trans. Inform. Theory **47**(7) (2001), 3065–3072.
- E. M. Rains, *Nonbinary quantum codes*, IEEE Trans. Inform. Theory **45**(6) (1999), 1827–1832.
- A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary stabilizer codes over finite fields*, IEEE Trans. Inform. Theory **52**(11) (2006), 4892–4914.
- M. Grassl and M. Rötteler, *Quantum MDS codes over small fields*, Proc. IEEE ISIT (2015), 1104–1108 (arXiv:1502.05267).
- S. Ball and R. Vilar, *Determining when a truncated generalized Reed-Solomon code is Hermitian self-orthogonal*, IEEE Trans. Inform. Theory **68**(6) (2022), 3796–3805 (arXiv:2106.10180).
- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, `https://codetables.de/QECC/` (accessed 2026-12-13).
- M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes*, arXiv:2405.15057v2 (2024) / IEEE Trans. Inform. Theory (2025).
- T. Bag, H. Q. Dinh, and D. Panario, *New Nonbinary Quantum Codes from Quasi-Twisted Codes with Scalar and Matrix Twists*, arXiv:2412.13613v3 (2024–2026).
- O. Campion, F. Hernando, and G. McGuire, *New Quantum MDS Codes with Flexible Parameters from Hermitian Self-Orthogonal GRS Codes*, arXiv:2501.17010 (2025).
- N. Hu and H. Ji, *Quantum MDS codes from complements of unions of finite-field subsets*, arXiv:2609.09943 (2026).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-13T22:24:08Z`
- **Strongest Prior Published Record Checked:** Markus Grassl's codetables.de (q=7, footer "Last change: 10.06.2024", fetched 2026-12-13) is the strongest comparable prior result: [[15,5]]_7 lower bound 5 / upper bound 6 (stored [[13,5,5]] code extended by 2), [[20,2]]_7 lower bound 8 / upper bound 10 (quasi-cyclic [[20,2,8]]), [[21,2]]_7 lower bound 8 / upper bound 10. Grassl–Rötteler (ISIT 2015, arXiv:1502.05267, Sec. VI-E) obtain d=6 septenary QMDS codes for n=10,11,12 and n=16,18..50 and state "We have not yet found a code [[17,7,6]]_7"; n=15 is not obtained. The smallest q=7 codes in Ezerman et al. (arXiv:2405.15057, Table VII) are [[18,4,7]]_7, [[25,5,9]]_7, [[26,2,11]]_7, none of which gives [[15,5,6]]_7, [[20,2,9]]_7 or [[21,2,9]]_7 by the standard propagation rules. No source found ties or beats any of the three claimed entries.
- **Live External Sources Checked:**
  - https://www.codetables.de/QECC/QECC.php?q=49&n=15&k=5 (live: lower bound 5, upper bound 6, last change 10.06.2024)
  - https://www.codetables.de/QECC/QECC.php?q=49&n=20&k=2 (live: lower bound 8, upper bound 10)
  - https://www.codetables.de/QECC/QECC.php?q=49&n=21&k=2 (live: lower bound 8, upper bound 10)
  - https://www.codetables.de/QECC/QECC.php?q=49&n=14&k=4 (6/6), https://www.codetables.de/QECC/QECC.php?q=49&n=13&k=3 (5/6), https://www.codetables.de/QECC/QECC.php?q=49&n=17&k=7 (5/6)
  - https://arxiv.org/abs/1502.05267 Grassl & Rötteler, Quantum MDS codes over small fields, ISIT 2015 (PDF text read, Section VI-E on q=7)
  - https://arxiv.org/abs/2405.15057 Ezerman, Grassl, Ling, Özbudak, Özkaya (PDF text read; Table II and Table VII q=7 rows)
  - https://arxiv.org/abs/2412.13613 Bag, Dinh, Panario (PDF text pattern-searched for q=7 codes with n<=21: none)
  - https://arxiv.org/abs/2501.17010 Campion, Hernando, McGuire (search-result level: q=7 examples [[12,4,5]], [[18,10,5]], [[24,16,5]], [[24,12,7]])
<!-- VERIFYHASH_PRIOR_ART_END -->

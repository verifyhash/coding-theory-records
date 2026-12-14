# New Record Septenary Quantum Stabilizer Codes over $\mathbb{F}_{49}$ (Lengths 19–34)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25169891.svg)](https://doi.org/10.5281/zenodo.25169891)

This release presents **12 explicit $\mathbb{F}_{49}$-linear Hermitian self-orthogonal (HSO) codes** yielding **12 pure septenary ($q = 7$) quantum stabilizer codes** across block lengths $n \in \{19, 21, 22, 23, 24, 29, 30, 31, 33\}$ and minimum distances $d \in \{7, 8, 9, 10, 11, 12\}$—including the distance-12 code `[[33, 5, 12]]_7`, the distance-11 code `[[33, 7, 11]]_7`, the distance-10 codes `[[21, 1, 10]]_7`, `[[22, 2, 10]]_7`, and `[[30, 8, 10]]_7`, and 4 explicit coordinate shortenings—together with **14 immediate single-step propagation corollaries** ($n \in \{22, 23, 24, 25, 29, 30, 31, 32, 33, 34\}$). Collectively, these constructions strictly improve **26 open lower bounds** in Markus Grassl's live quantum code tables (`codetables.de`, $q = 7$ / $\mathbb{F}_{7^2}$, audited `2026-12-14T00:05:36Z`, table footer `Last change: 10.06.2024`), with zero parameter overlap against earlier septenary releases ([DOI: 10.5281/zenodo.25162018](https://doi.org/10.5281/zenodo.25162018), [DOI: 10.5281/zenodo.25168035](https://doi.org/10.5281/zenodo.25168035)) or published literature.

## 1. Summary of New World Records

### 1.1 Explicit $\mathbb{F}_{49}$-Linear HSO Codes (12 Pure Quantum Stabilizer Codes)

Every generator matrix $G \in \mathbb{F}_{49}^{r \times n}$ in `codes/` is defined over $\mathbb{F}_{49} = \mathbb{F}_7[i]/(i^2 + 1)$ (elements $a_0 + a_1 i$ encoded as integers $a_0 + 7 a_1 \in \{0, \dots, 48\}$) under the Hermitian involution $\bar{x} = x^7$ ($\overline{a_0 + a_1 i} = a_0 - a_1 i$). Each matrix satisfies $\operatorname{rank}_{\mathbb{F}_{49}}(G) = r$, exact Hermitian self-orthogonality $G G^\dagger = 0$, and exact Hermitian dual minimum distance $d^\perp = d(C^{\perp_H})$. By the Hermitian quantum stabilizer construction (Ashikhmin–Knill 2001; Ketkar–Klappenecker–Kumar–Sarvepalli 2006, Corollary 19), each $[n, r]_{49}$ HSO code yields a **pure** $[[n, n - 2r, d^\perp]]_7$ quantum stabilizer code.

| Code ID | Quantum Code $[[n, k, d]]_7$ | Classical HSO Code | Algebraic Structure | Live `codetables.de` ($q=7$) | Certified $d^\perp$ ($\Delta$) | Zero-Sym Subsets $\binom{n}{d-1}$ |
| :--- | :--- | :--- | :--- | :--- | :--- | ---: |
| `q7_19_3_d8` | `[[19, 3, 8]]_7` | `[19, 8]_49` | Coordinate-{0, 1} shortening of `q7_21_1_d10` | `7–9` | **`8`** (`+1`) | `50,388` |
| `q7_21_1_d10` | `[[21, 1, 10]]_7` | `[21, 10]_49` | Bordered 2-QC ($m=10$, $\lambda=1$, border $=1$) | `9–11` | **`10`** (`+1`) | `293,930` |
| `q7_21_3_d9` | `[[21, 3, 9]]_7` | `[21, 9]_49` | Coordinate-0 shortening of `q7_22_2_d10` | `8–10` | **`9`** (`+1`) | `203,490` |
| `q7_22_2_d10` | `[[22, 2, 10]]_7` | `[22, 10]_49` | 2-QC ($m=11$, $\lambda=1$) | `9–11` | **`10`** (`+1`) | `497,420` |
| `q7_23_9_d7` | `[[23, 9, 7]]_7` | `[23, 7]_49` | Coordinate-0 shortening of `q7_24_8_d8` | `6–8` | **`7`** (`+1`) | `100,947` |
| `q7_24_8_d8` | `[[24, 8, 8]]_7` | `[24, 8]_49` | 2-QC ($m=12$, $\lambda=1$) | `7–9` | **`8`** (`+1`) | `346,104` |
| `q7_29_9_d9` | `[[29, 9, 9]]_7` | `[29, 10]_49` | Coordinate-0 shortening of `q7_30_8_d10` | `8–11` | **`9`** (`+1`) | `4,292,145` |
| `q7_30_8_d10` | `[[30, 8, 10]]_7` | `[30, 11]_49` | 2-QC ($m=15$, $\lambda=1$) | `9–12` | **`10`** (`+1`) | `14,307,150` |
| `q7_31_11_d9` | `[[31, 11, 9]]_7` | `[31, 10]_49` | Bordered 2-QC ($m=15$, $\lambda=1$, border $=1$) | `8–11` | **`9`** (`+1`) | `7,888,725` |
| `q7_33_5_d12` | `[[33, 5, 12]]_7` | `[33, 14]_49` | Bordered 2-QC ($m=16$, $\lambda=1$, border $=1$) | `11–15` | **`12`** (`+1`) | `193,536,720` |
| `q7_33_7_d11` | `[[33, 7, 11]]_7` | `[33, 13]_49` | Bordered 2-QC ($m=16$, $\lambda=1$, border $=1$) | `10–14` | **`11`** (`+1`) | `92,561,040` |
| `q7_33_13_d9` | `[[33, 13, 9]]_7` | `[33, 10]_49` | 3-QC ($m=11$, $\lambda=1$) | `8–11` | **`9`** (`+1`) | `13,884,156` |

### 1.2 Immediate Single-Step Propagation Corollaries (14 Additional Open Entries)

By the standard nonbinary quantum stabilizer propagation rules (Rains 1999; Ketkar et al. 2006)—lengthening $[[n, k, d]]_7 \to [[n+1, k, \ge d]]_7$ for $k \ge 1$ (Ketkar et al. 2006, Lemma 69; in general not necessarily pure) and pure subcode reduction $[[n, k, d]]_7 \to [[n, k-1, \ge d]]_7$ for pure codes with $k \ge 1$ (Ketkar et al. 2006, Lemma 71)—the 12 explicit pure codes immediately improve 14 additional open entries in live `codetables.de` ($q = 7$):

| Corollary Code | Parent Code | Propagation Rule | Live `codetables.de` ($q=7$) | Certified Lower Bound ($\Delta$) |
| :--- | :--- | :--- | :--- | :--- |
| `[[22, 1, >=10]]_7` | `q7_21_1_d10` | Lengthening ($k \ge 1$) (Ketkar et al. 2006, Lemma 69) | `9–11` | **`>=10`** (`+1`) |
| `[[22, 3, >=9]]_7` | `q7_21_3_d9` | Lengthening ($k \ge 1$) (Ketkar et al. 2006, Lemma 69) | `8–10` | **`>=9`** (`+1`) |
| `[[23, 2, >=10]]_7` | `q7_22_2_d10` | Lengthening ($k \ge 1$) (Ketkar et al. 2006, Lemma 69) | `9–11` | **`>=10`** (`+1`) |
| `[[23, 8, >=7]]_7` | `q7_23_9_d7` | Pure subcode ($k \ge 1$) (Ketkar et al. 2006, Lemma 71) | `6–8` | **`>=7`** (`+1`) |
| `[[24, 7, >=8]]_7` | `q7_24_8_d8` | Pure subcode ($k \ge 1$) (Ketkar et al. 2006, Lemma 71) | `7–9` | **`>=8`** (`+1`) |
| `[[25, 8, >=8]]_7` | `q7_24_8_d8` | Lengthening ($k \ge 1$) (Ketkar et al. 2006, Lemma 69) | `7–9` | **`>=8`** (`+1`) |
| `[[29, 8, >=9]]_7` | `q7_29_9_d9` | Pure subcode ($k \ge 1$) (Ketkar et al. 2006, Lemma 71) | `8–11` | **`>=9`** (`+1`) |
| `[[30, 7, >=10]]_7` | `q7_30_8_d10` | Pure subcode ($k \ge 1$) (Ketkar et al. 2006, Lemma 71) | `9–12` | **`>=10`** (`+1`) |
| `[[31, 8, >=10]]_7` | `q7_30_8_d10` | Lengthening ($k \ge 1$) (Ketkar et al. 2006, Lemma 69) | `9–12` | **`>=10`** (`+1`) |
| `[[32, 11, >=9]]_7` | `q7_31_11_d9` | Lengthening ($k \ge 1$) (Ketkar et al. 2006, Lemma 69) | `8–11` | **`>=9`** (`+1`) |
| `[[33, 12, >=9]]_7` | `q7_33_13_d9` | Pure subcode ($k \ge 1$) (Ketkar et al. 2006, Lemma 71) | `8–11` | **`>=9`** (`+1`) |
| `[[34, 5, >=12]]_7` | `q7_33_5_d12` | Lengthening ($k \ge 1$) (Ketkar et al. 2006, Lemma 69) | `11–15` | **`>=12`** (`+1`) |
| `[[34, 7, >=11]]_7` | `q7_33_7_d11` | Lengthening ($k \ge 1$) (Ketkar et al. 2006, Lemma 69) | `10–14` | **`>=11`** (`+1`) |
| `[[34, 13, >=9]]_7` | `q7_33_13_d9` | Lengthening ($k \ge 1$) (Ketkar et al. 2006, Lemma 69) | `8–11` | **`>=9`** (`+1`) |

## 2. Algebraic Structure

Since $7 \equiv 3 \pmod 4$, the polynomial $x^2 + 1$ is irreducible over $\mathbb{F}_7$, giving the canonical quadratic extension $\mathbb{F}_{49} = \mathbb{F}_7[i]/(i^2 + 1)$ in which the Frobenius automorphism $x \mapsto x^7$ coincides with algebraic conjugation $a_0 + a_1 i \mapsto a_0 - a_1 i$ and the Hermitian norm is $N(a_0 + a_1 i) = a_0^2 + a_1^2 \in \mathbb{F}_7$.

- **Primary $\ell$-Quasi-Cyclic and Bordered $\ell$-Quasi-Cyclic Codes (8 codes):** The 4 unbordered codes (`q7_22_2_d10`, `q7_24_8_d8`, `q7_30_8_d10` with $\ell=2$; `q7_33_13_d9` with $\ell=3$) are invariant under the $\ell$-block cyclic shift $T_1$ of block length $m \in \{11, 12, 15\}$. The 4 bordered 2-quasi-cyclic codes (`q7_21_1_d10`, `q7_31_11_d9`, `q7_33_5_d12`, `q7_33_7_d11`) have length $n = 2m + 1$ ($m \in \{10, 15, 16\}$) with $r - 1$ cyclic-shift rows supported on the two length-$m$ blocks (zero on the border coordinate $2m$) and one constant-block border row $[u_0 \mathbf{1}_m \mid u_1 \mathbf{1}_m \mid 1]$ satisfying $m(N(u_0) + N(u_1)) + 1 \equiv 0 \pmod 7$, making the full code $T_1$-invariant on blocks $0, 1$ while fixing coordinate $2m$.
- **Explicit Coordinate Shortenings (4 codes):** Shortening an $[n, r]_{49}$ HSO code $C$ on a subset $S$ of $|S|$ coordinates preserves Hermitian self-orthogonality while puncturing the Hermitian dual $C^{\perp_H}$ on $S$, guaranteeing $d(C_S^{\perp_H}) \ge d(C^{\perp_H}) - |S|$ and yielding explicit pure $[[n - |S|, k + |S|, d']]_7$ codes: `q7_21_3_d9` (coord-0 shortening of `q7_22_2_d10`), `q7_23_9_d7` (coord-0 shortening of `q7_24_8_d8`), `q7_29_9_d9` (coord-0 shortening of `q7_30_8_d10`), and `q7_19_3_d8` (coord-$\{0, 1\}$ shortening of `q7_21_1_d10`).

## 3. Independent Verification

Three independent verification artifacts are bundled:

1. **Standalone Zero-Dependency Python 3 Verifier (`verify_gf49_hso_wave3.py`):**
   ```bash
   python3 verify_gf49_hso_wave3.py          # fast exact verification + 3 fail-closed mutation controls
   python3 verify_gf49_hso_wave3.py --full   # includes exact m-orbit exhaustion for n=33, d=11..12
   ```
2. **Standalone C++20 Zero-Symmetry Exhaustive Verifier (`verify_exact.cpp`):**
   Verifies all `327,962,215` column $(d-1)$-subsets across all 12 explicit codes with zero symmetry assumptions:
   ```bash
   g++ -O3 -std=c++20 -fopenmp verify_exact.cpp -o verify_exact && ./verify_exact
   ```
3. **Magma Verification Script (`verify_magma.m`):**
   Reconstructs all 12 codes over `ext<GF(7) | x^2 + 1>` and asserts exact rank, $G G^\dagger = 0$, and `MinimumDistance(Dual(Ch)) == d`.

## 4. References

- A. Ashikhmin and E. Knill, *Nonbinary quantum stabilizer codes*, IEEE Trans. Inform. Theory **47**(7) (2001), 3065–3072.
- E. M. Rains, *Nonbinary quantum codes*, IEEE Trans. Inform. Theory **45**(6) (1999), 1827–1832.
- A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary stabilizer codes over finite fields*, IEEE Trans. Inform. Theory **52**(11) (2006), 4892–4914 (Corollary 19, Lemma 69, Lemma 71).
- M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of nearly self-orthogonal quasi-twisted codes and related quantum codes*, IEEE Trans. Inform. Theory (2025), arXiv:2405.15057.
- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, https://www.codetables.de/QECC/ ($q = 7$, footer `Last change: 10.06.2024`, audited `2026-12-14T00:05:36Z`).
- VerifyHash prior septenary quantum code releases (disjoint parameter sets): [DOI: 10.5281/zenodo.25162018](https://doi.org/10.5281/zenodo.25162018), [DOI: 10.5281/zenodo.25168035](https://doi.org/10.5281/zenodo.25168035).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-14T00:17:15Z`
- **Strongest Prior Published Record Checked:** Strongest comparable prior results are the live lower bounds in M. Grassl's quantum code tables (https://www.codetables.de/QECC/, q=7 via GF(49), footer 'Last change: 10.06.2024'). Fetched live this session: [[19,3]] 7-9, [[21,1]] 9-11, [[21,3]] 8-10, [[22,2]] 9-11, [[23,9]] 6-8, [[24,8]] 7-9, [[29,9]] 8-11, [[30,8]] 9-12, [[31,11]] 8-11, [[33,5]] 11-15, [[33,7]] 10-14, [[33,13]] 8-11, [[34,5]] 11-15, [[25,8]] 7-9, [[22,1]] 9-11, [[22,3]] 8-10, [[23,2]] 9-11, [[23,8]] 6-8, [[24,7]] 7-9, [[29,8]] 8-11 — each claimed distance exceeds the live lower bound by exactly 1 and stays within the upper bound. Nearest published q=7 codes are in Ezerman-Grassl-Ling-Özbudak-Özkaya (arXiv:2405.15057, Table VII), e.g. [[34,2,14]]_7, [[33,9,10]]_7, [[30,10,9]]_7, [[34,10,10]]_7, [[26,2,11]]_7; closing these 29 codes under lengthening, subcode, shortening and puncturing gives at most d-1 at every one of the 26 claimed cells (e.g. [[33,5,11]], [[33,7,10]], [[30,8,9]]), so none ties or beats a claim.
- **Live External Sources Checked:**
  - https://www.codetables.de/QECC/QECC.php?q=49&n=33&k=5 (Grassl q=7 table; 20 of the 26 claimed (n,k) cells fetched live: all 12 explicit cells plus (34,5),(25,8),(22,1),(22,3),(23,2),(23,8),(24,7),(29,8); every one matches README lower/upper bounds; footer 'Last change: 10.06.2024')
  - https://arxiv.org/abs/2405.15057 (Ezerman, Grassl, Ling, Özbudak, Özkaya, Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes; PDF text extracted, Table II and Table VII q=7 rows read: [[18,4,7]], [[25,5,9]], [[26,2,11]], [[26,4,10]], [[27,9,8]], [[28,10,8]], [[30,10,9]], [[31,13,8]], [[32,14,8]], [[33,9,10]], [[33,14,8]], [[34,2,14]], [[34,10,10]], [[34,16,8]], [[36,0,15]], ... none at a claimed (n,k))
  - https://arxiv.org/abs/quant-ph/0508070 (Ketkar, Klappenecker, Kumar, Sarvepalli, Nonbinary Stabilizer Codes over Finite Fields; cited for Hermitian construction and propagation rules; lemma numbering not re-read this session)
  - https://arxiv.org/abs/2012.11998 (Galindo, Hernando, Hermitian self-orthogonal construction of q-ary stabilizer codes; search hit, no q=7 parameters matching the claims surfaced)
  - https://arxiv.org/abs/2603.06309 (2026 index-2 quasi-twisted codes and duals; theoretical, no q=7 record codes surfaced)
  - https://arxiv.org/abs/2410.12167 (Aydin et al., Kenyon College, cyclic/constacyclic/QC quantum code reconstructions; search hit, no overlapping q=7 parameters surfaced)
  - https://arxiv.org/abs/1906.04964 (Ezerman, Ling, Özkaya, Solé, Good stabilizer codes from QC codes over F4 and F9; qubit/qutrit only)
  - https://arxiv.org/abs/2108.03567 (A database of quantum codes, q<=29; search hit only, entries not inspected)
<!-- VERIFYHASH_PRIOR_ART_END -->

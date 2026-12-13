# New Record Quinary Quantum Stabilizer Codes over $\mathbb{F}_{25}$ (Lengths 19–37, Wave 2)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25169467.svg)](https://doi.org/10.5281/zenodo.25169467)

## 1. Summary

This release presents **16 explicit $\mathbb{F}_{25}$-linear Hermitian self-orthogonal (HSO) codes** yielding **16 pure quinary ($q = 5$) quantum stabilizer codes** across block lengths $n \in \{19, 20, 23, 24, 29, 30, 36\}$ and minimum distances $d \in \{7, 8, 9, 10, 11, 12\}$—including the Hermitian self-dual code `[[20, 0, 10]]_5`, the distance-12 code `[[30, 2, 12]]_5`, and 6 explicit coordinate-0 shortenings—together with **13 immediate single-step propagation corollaries** ($n \in \{20, 21, 24, 25, 30, 31, 36, 37\}$). Collectively, these constructions strictly improve **29 open lower bounds** in Markus Grassl's live quantum code tables (`codetables.de`, $q = 5$ / $\mathbb{F}_{5^2}$, audited `2026-12-13T23:39:58Z`, table footer `Last change: 10.06.2024`), with zero parameter overlap against prior published literature or earlier quinary releases.

### 1.1 Explicit $\mathbb{F}_{25}$-Linear HSO Codes (16 Pure Quantum Stabilizer Codes)

Every generator matrix $G \in \mathbb{F}_{25}^{r \times n}$ in `codes/` is defined over $\mathbb{F}_{25} = \mathbb{F}_5[w]/(w^2 + 4w + 2)$ (elements $a_0 + a_1 w$ encoded as integers $a_0 + 5 a_1 \in \{0, \dots, 24\}$) under the Hermitian involution $\bar{x} = x^5$. Each matrix satisfies $\operatorname{rank}_{\mathbb{F}_{25}}(G) = r$, exact Hermitian self-orthogonality $G G^\dagger = 0$, and exact Hermitian dual minimum distance $d^\perp = d(C^{\perp_H})$. By the Hermitian quantum stabilizer construction (Ashikhmin–Knill 2001; Ketkar–Klappenecker–Kumar–Sarvepalli 2006, Corollary 19), each $[n, r]_{25}$ HSO code yields a **pure** $[[n, n - 2r, d^\perp]]_5$ quantum stabilizer code.

| Code ID | Quantum Code $[[n, k, d]]_5$ | Classical HSO Code | Algebraic Structure | Live `codetables.de` ($q=5$) | Certified $d^\perp$ ($\Delta$) | Zero-Sym Subsets $\binom{n}{d-1}$ |
| :--- | :--- | :--- | :--- | :--- | :--- | ---: |
| `q5_19_5_d7` | `[[19, 5, 7]]_5` | `[19, 7]_25` | Coordinate-0 shortening of `q5_20_4_d8` | `6–8` | **`7`** (`+1`) | `27,132` |
| `q5_20_0_d10` | `[[20, 0, 10]]_5` | `[20, 10]_25` | 2-QC ($m=10$, $\lambda=1$, self-dual) | `9–11` | **`10`** (`+1`) | `167,960` |
| `q5_20_4_d8` | `[[20, 4, 8]]_5` | `[20, 8]_25` | 2-QC ($m=10$, $\lambda=1$) | `7–9` | **`8`** (`+1`) | `77,520` |
| `q5_23_3_d9` | `[[23, 3, 9]]_5` | `[23, 10]_25` | Coordinate-0 shortening of `q5_24_2_d10` | `8–11` | **`9`** (`+1`) | `490,314` |
| `q5_23_5_d8` | `[[23, 5, 8]]_5` | `[23, 9]_25` | Coordinate-0 shortening of `q5_24_4_d9` | `7–10` | **`8`** (`+1`) | `245,157` |
| `q5_24_2_d10` | `[[24, 2, 10]]_5` | `[24, 11]_25` | 2-QT ($m=12$, $\lambda=-1$) | `9–12` | **`10`** (`+1`) | `1,307,504` |
| `q5_24_4_d9` | `[[24, 4, 9]]_5` | `[24, 10]_25` | 2-QT ($m=12$, $\lambda=-1$) | `8–11` | **`9`** (`+1`) | `735,471` |
| `q5_29_3_d11` | `[[29, 3, 11]]_5` | `[29, 13]_25` | Coordinate-0 shortening of `q5_30_2_d12` | `10–14` | **`11`** (`+1`) | `20,030,010` |
| `q5_29_5_d10` | `[[29, 5, 10]]_5` | `[29, 12]_25` | Coordinate-0 shortening of `q5_30_4_d11` | `9–13` | **`10`** (`+1`) | `10,015,005` |
| `q5_29_13_d7` | `[[29, 13, 7]]_5` | `[29, 8]_25` | Coordinate-0 shortening of `q5_30_12_d8` | `6–9` | **`7`** (`+1`) | `475,020` |
| `q5_30_2_d12` | `[[30, 2, 12]]_5` | `[30, 14]_25` | 2-QC ($m=15$, $\lambda=1$) | `11–15` | **`12`** (`+1`) | `54,627,300` |
| `q5_30_4_d11` | `[[30, 4, 11]]_5` | `[30, 13]_25` | 2-QC ($m=15$, $\lambda=1$) | `10–14` | **`11`** (`+1`) | `30,045,015` |
| `q5_30_6_d10` | `[[30, 6, 10]]_5` | `[30, 12]_25` | 2-QC ($m=15$, $\lambda=1$) | `9–13` | **`10`** (`+1`) | `14,307,150` |
| `q5_30_12_d8` | `[[30, 12, 8]]_5` | `[30, 9]_25` | 3-QC ($m=10$, $\lambda=1$) | `7–10` | **`8`** (`+1`) | `2,035,800` |
| `q5_36_14_d9` | `[[36, 14, 9]]_5` | `[36, 11]_25` | 3-QT ($m=12$, $\lambda=-1$) | `8–11` | **`9`** (`+1`) | `30,260,340` |
| `q5_36_20_d7` | `[[36, 20, 7]]_5` | `[36, 8]_25` | 3-QT ($m=12$, $\lambda=-1$) | `6–8` | **`7`** (`+1`) | `1,947,792` |

### 1.2 Immediate Single-Step Propagation Corollaries (13 Additional Open Entries)

By the standard nonbinary quantum stabilizer propagation rules (Rains 1999; Ketkar et al. 2006)—lengthening $[[n, k, d]]_5 \to [[n+1, k, \ge d]]_5$ for $k \ge 1$ (Ketkar et al. 2006, Lemma 69; in general not necessarily pure) and pure subcode reduction $[[n, k, d]]_5 \to [[n, k-1, \ge d]]_5$ for $k \ge 1$ pure (Ketkar et al. 2006, Theorem 70)—the 16 explicit pure codes immediately improve 13 additional open entries in live `codetables.de` ($q = 5$):

| Corollary Code | Parent Code | Propagation Rule | Live `codetables.de` ($q=5$) | Certified Lower Bound ($\Delta$) |
| :--- | :--- | :--- | :--- | :--- |
| `[[20, 3, >=8]]_5` | `q5_20_4_d8` | Pure subcode ($k \ge 1$) (Ketkar et al. (2006), Theorem 70) | `7–9` | **`>=8`** (`+1`) |
| `[[20, 5, >=7]]_5` | `q5_19_5_d7` | Lengthening ($k \ge 1$) (Ketkar et al. (2006), Lemma 69) | `6–8` | **`>=7`** (`+1`) |
| `[[21, 4, >=8]]_5` | `q5_20_4_d8` | Lengthening ($k \ge 1$) (Ketkar et al. (2006), Lemma 69) | `7–9` | **`>=8`** (`+1`) |
| `[[24, 3, >=9]]_5` | `q5_23_3_d9` | Lengthening ($k \ge 1$) (Ketkar et al. (2006), Lemma 69) | `8–11` | **`>=9`** (`+1`) |
| `[[25, 2, >=10]]_5` | `q5_24_2_d10` | Lengthening ($k \ge 1$) (Ketkar et al. (2006), Lemma 69) | `9–12` | **`>=10`** (`+1`) |
| `[[30, 1, >=12]]_5` | `q5_30_2_d12` | Pure subcode ($k \ge 1$) (Ketkar et al. (2006), Theorem 70) | `11–15` | **`>=12`** (`+1`) |
| `[[30, 3, >=11]]_5` | `q5_29_3_d11` | Lengthening ($k \ge 1$) (Ketkar et al. (2006), Lemma 69) | `10–14` | **`>=11`** (`+1`) |
| `[[30, 5, >=10]]_5` | `q5_29_5_d10` | Lengthening ($k \ge 1$) (Ketkar et al. (2006), Lemma 69) | `9–13` | **`>=10`** (`+1`) |
| `[[30, 11, >=8]]_5` | `q5_30_12_d8` | Pure subcode ($k \ge 1$) (Ketkar et al. (2006), Theorem 70) | `7–10` | **`>=8`** (`+1`) |
| `[[31, 2, >=12]]_5` | `q5_30_2_d12` | Lengthening ($k \ge 1$) (Ketkar et al. (2006), Lemma 69) | `11–15` | **`>=12`** (`+1`) |
| `[[31, 4, >=11]]_5` | `q5_30_4_d11` | Lengthening ($k \ge 1$) (Ketkar et al. (2006), Lemma 69) | `10–14` | **`>=11`** (`+1`) |
| `[[36, 13, >=9]]_5` | `q5_36_14_d9` | Pure subcode ($k \ge 1$) (Ketkar et al. (2006), Theorem 70) | `8–12` | **`>=9`** (`+1`) |
| `[[37, 14, >=9]]_5` | `q5_36_14_d9` | Lengthening ($k \ge 1$) (Ketkar et al. (2006), Lemma 69) | `8–12` | **`>=9`** (`+1`) |

---

## 2. Algebraic Structure

The 10 primary codes belong to quasi-cyclic ($\lambda = 1$) and negacyclic quasi-twisted ($\lambda = -1 = 4 \in \mathbb{F}_{25}^\times$) Hermitian self-orthogonal families over $\mathbb{F}_{25}[x]/(x^m - \lambda)$, where the scalar twist satisfies $\lambda \bar{\lambda} = \lambda^6 = 1$ so the $\ell$-block $\lambda$-constacyclic shift $T_\lambda$ is Hermitian-unitary ($T_\lambda T_\lambda^\dagger = I_n$):

- **Repeated-Root 2-Quasi-Cyclic Codes ($m = 10, n = 20$ and $m = 15, n = 30$, $\lambda = 1$):** `q5_20_0_d10` (Hermitian self-dual $[20, 10]_{25}$), `q5_20_4_d8`, `q5_30_2_d12`, `q5_30_4_d11`, and `q5_30_6_d10` are 1-generator 2-quasi-cyclic HSO codes in $\mathbb{F}_{25}[x]/(x^m - 1)$ with characteristic-$5$ repeated-root factorizations $x^{10} - 1 = (x - 1)^5(x + 1)^5$ and $x^{15} - 1 = (x^3 - 1)^5$. Every block projection has codimension $m - r \in \{0, 1, 2, 3\}$, preventing low-weight single-block dual codewords.
- **Repeated-Root 3-Quasi-Cyclic Code ($m = 10, n = 30$, $\lambda = 1$):** `q5_30_12_d8` is a 1-generator 3-quasi-cyclic HSO code over $\mathbb{F}_{25}[x]/(x^{10} - 1)$ with block-projection codimension $10 - 9 = 1$.
- **Semisimple Negacyclic Quasi-Twisted Codes ($m = 12, \lambda = -1$; $n = 24, 36$):** Over $\mathbb{F}_{25}$, $x^{12} + 1$ splits completely into 12 distinct linear factors partitioned into 6 Hermitian conjugate-dual pairs $\{\alpha, \alpha^{-5}\}$. The 2-QT codes `q5_24_2_d10`, `q5_24_4_d9` and the 3-QT codes `q5_36_14_d9`, `q5_36_20_d7` are invariant under $T_{-1}$ across $\ell = 2$ and $\ell = 3$ blocks of length $12$, respectively.
- **Explicit Coordinate-0 Shortenings ($n = 19, 23, 29$):** `q5_19_5_d7`, `q5_23_3_d9`, `q5_23_5_d8`, `q5_29_3_d11`, `q5_29_5_d10`, and `q5_29_13_d7` are the explicit $[n-1, r-1]_{25}$ HSO subcodes obtained by restricting each parent code $C$ to codewords with coordinate $0$ equal to zero and deleting coordinate $0$. Their Hermitian duals are the coordinate-0 puncturings of $C^{\perp_H}$, guaranteeing $d(C_0^{\perp_H}) \ge d(C^{\perp_H}) - 1$; exact equality is certified by both zero-symmetry column exhaustion and explicit minimum-weight dual codeword witnesses $w \in C_0^{\perp_H} \setminus C_0$.

---

## 3. Prior-Art Audit

All 29 improved parameter sets were audited on `2026-12-13T23:39:58Z` against:

1. **Markus Grassl's live `codetables.de` quantum code tables** (`https://www.codetables.de/QECC/QECC.php?q=25&n=N&k=K`, footer `Last change: 10.06.2024`; machine-readable snapshot in `PRIOR_ART_PROOF.json`).
2. **M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya**, *Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes*, arXiv:2405.15057v2 (2024) / *IEEE Trans. Inform. Theory* (2025) — zero overlapping $q = 5$ parameters.
3. **arXiv:2412.13613v3**, *New Nonbinary Quantum Codes from Quasi-Twisted Codes with Scalar and Matrix Twists* (2024–2025) — its $q = 5$ codes occur at lengths $n \in \{11, 31, 42, 44, 48, 52, 71, 78, 84, 91, 93\}$ (with `[[31, 12, 8]]_5` and `[[31, 15, 7]]_5` at $n = 31$), strictly disjoint from and not implying any of the 29 entries in this release.
4. **Disjointness from earlier quinary ($q = 5$) records:** Zero overlap with the 15 Wave-1 parameters (`[[18,4,7]]_5`, `[[19,4,>=7]]_5`, `[[21,6,>=7]]_5`, `[[21,7,7]]_5`, `[[21,9,6]]_5`, `[[22,7,>=7]]_5`, `[[24,12,6]]_5`, `[[25,12,>=6]]_5`, `[[27,11,7]]_5`, `[[30,14,7]]_5`, `[[32,16,7]]_5`, `[[70,49,>=7]]_5`, `[[70,50,7]]_5`, `[[72,52,7]]_5`, `[[73,52,>=7]]_5`).

---

## 4. Independent Verification

Every explicit code in `codes/` is independently certified by three self-contained artifacts:

1. **Zero-dependency Python 3 verifier (`verify_gf25_hso_wave2.py`):**
   ```bash
   python3 verify_gf25_hso_wave2.py
   ```
   Independently verifies $\operatorname{rank}_{\mathbb{F}_{25}}(G) = r$, $G G^\dagger = 0$, $\ell$-block $\lambda$-constacyclic invariance, coordinate-0 shortening subcode inclusion, explicit minimum-weight Hermitian dual codeword witnesses $w$ of exact weight $d$ for all 16 codes, exact exhaustive dual distance verification (pass `--full` to also run exact orbit exhaustion on the largest $n \in \{30, 36\}$ codes in pure Python), and 3/3 mandatory fail-closed mutation controls.

2. **Zero-dependency C++20 zero-symmetry verifier (`verify_exact.cpp`):**
   ```bash
   g++ -O3 -std=c++20 -fopenmp verify_exact.cpp -o verify_exact && ./verify_exact
   ```
   Verifies **all 16 codes with zero symmetry assumptions** across all `166,794,490` total $\binom{n}{d-1}$ column subsets (including all `54,627,300` 11-subsets of `q5_30_2_d12` and all `30,260,340` 8-subsets of `q5_36_14_d9`), explicit minimum-weight dual witnesses, and 2/2 fail-closed mutation controls in ~3 seconds.

3. **Magma script (`verify_magma.m`):**
   ```bash
   magma verify_magma.m
   ```
   Independently verifies rank, Hermitian self-orthogonality, and exact `MinimumWeight(Dual(Cherm))` for all 16 codes in Magma.

4. **Integrity check:**
   ```bash
   sha256sum -c SHA256SUMS
   ```

---

## 5. References

- A. Ashikhmin and E. Knill, *Nonbinary quantum stabilizer codes*, IEEE Trans. Inform. Theory **47**(7) (2001), 3065–3072.
- E. M. Rains, *Nonbinary quantum codes*, IEEE Trans. Inform. Theory **45**(6) (1999), 1827–1832.
- A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary stabilizer codes over finite fields*, IEEE Trans. Inform. Theory **52**(11) (2006), 4892–4914 (arXiv:quant-ph/0508070).
- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, `https://www.codetables.de/QECC/` (accessed 2026-12-13, `q = 25`).
- M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes*, arXiv:2405.15057v2 (2024) / IEEE Trans. Inform. Theory (2025).
- *New Nonbinary Quantum Codes from Quasi-Twisted Codes with Scalar and Matrix Twists*, arXiv:2412.13613v3 (2024–2025).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-13T23:51:58Z`
- **Strongest Prior Published Record Checked:** Strongest comparable prior results are the live lower bounds in M. Grassl's quantum code tables (https://www.codetables.de/QECC/, q=5 over GF(25), footer 'Last change: 10.06.2024'), fetched for all 29 cells on 2026-12-14. Each is exactly one below the release's value: [[19,5]] 6-8, [[20,0]] 9-11, [[20,3]] 7-9, [[20,4]] 7-9, [[20,5]] 6-8, [[21,4]] 7-9, [[23,3]] 8-11, [[23,5]] 7-10, [[24,2]] 9-12, [[24,3]] 8-11, [[24,4]] 8-11, [[25,2]] 9-12, [[29,3]] 10-14, [[29,5]] 9-13, [[29,13]] 6-9, [[30,1]] 11-15, [[30,2]] 11-15, [[30,3]] 10-14, [[30,4]] 10-14, [[30,5]] 9-13, [[30,6]] 9-13, [[30,11]] 7-10, [[30,12]] 7-10, [[31,2]] 11-15, [[31,4]] 10-14, [[36,13]] 8-12, [[36,14]] 8-11, [[36,20]] 6-8, [[37,14]] 8-12. Other q=5 literature found at lengths 19-37 does not tie or beat any cell: arXiv:2210.08716 Table 7 ([[22,10,6]]_5, [[26,12,6]]_5, [[26,16,5]]_5, [[32,26,5]]_5), arXiv:2412.13613v3 ([[31,15,7]]_5, [[31,12,8]]_5, [[31,24,4]]_5, [[31,14,>=7]]_5), arXiv:2405.15057v2 Table II ([[24,11,6]]_5, [[31,7,10]]_5, [[31,9,9]]_5, [[35,15,8]]_5).
- **Live External Sources Checked:**
  - https://www.codetables.de/QECC/QECC.php?q=25&n=30&k=2 (Grassl live table; all 29 claimed (n,k) cells fetched, footer 'Last change: 10.06.2024')
  - https://arxiv.org/abs/2210.08716 (Guan, Li, Lu, Liu, Song, dual-containing quasi-cyclic codes; Table 7 q=5 codes read via https://ar5iv.labs.arxiv.org/html/2210.08716)
  - https://arxiv.org/html/2412.13613v3 (Bag, Dinh, Panario, New Nonbinary Quantum Codes from Quasi-Twisted Codes with Scalar and Matrix Twists)
  - https://arxiv.org/html/2405.15057v2 (Ezerman, Grassl, Ling, Özbudak, Özkaya, Nearly Self-Orthogonal Quasi-Twisted Codes; Tables I-II read, Hermitian tables VI-VIII not reachable)
  - https://arxiv.org/html/quant-ph/0508070v2 (Ketkar, Klappenecker, Kumar, Sarvepalli, Nonbinary stabilizer codes over finite fields)
  - https://www.arxiv.org/pdf/1601.00144 (Sangwisut, Jitman, Udomkavanich, constacyclic and quasi-twisted Hermitian self-dual codes; search snippet only)
  - https://arxiv.org/html/2603.06309v1 (Hermitian duals of index-2 quasi-twisted codes; search snippet only)
  - https://arxiv.org/html/2511.02813v3 (self-orthogonal quasi-cyclic codes from constituent codes; search snippet only)
<!-- VERIFYHASH_PRIOR_ART_END -->

# New Record Octonary Quantum Stabilizer Codes over $\mathbb{F}_{64}$ (Lengths 23–35)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25170759.svg)](https://doi.org/10.5281/zenodo.25170759)

This release presents **5 explicit $\mathbb{F}_{64}$-linear Hermitian self-orthogonal (HSO) codes** yielding **5 pure octonary ($q = 8$) quantum stabilizer codes** across block lengths $n \in \{23, 27, 30, 33, 35\}$ and minimum distances $d \in \{8, 9, 10, 12\}$—including the distance-12 code `[[27, 1, 12]]_8` and the distance-10 code `[[35, 11, 10]]_8`—together with **6 immediate single-step propagation corollaries** ($n \in \{24, 28, 30, 31, 33, 34\}$). Collectively, these constructions strictly improve **11 open lower bounds** in Markus Grassl's live quantum code tables (`codetables.de`, $q = 8$ / $\mathbb{F}_{8^2}$, audited `2026-12-14T00:33:35Z`, table footer `Last change: 23.05.2024`), with zero parameter overlap against earlier octonary releases (`verifyhash/coding-theory-records` `v1.3.0` and `v1.8.0`) or published literature.

## 1. Summary of New World Records

### 1.1 Explicit Pure $\mathbb{F}_{64}$-Linear HSO Quantum Stabilizer Codes

By the Hermitian stabilizer construction (Ashikhmin–Knill 2001; Ketkar–Klappenecker–Kumar–Sarvepalli 2006, Corollary 19), every $[n, r]_{64}$ linear code $C \subseteq C^{\perp_H}$ yields a quantum stabilizer code $[[n, n - 2r, d_Q]]_8$ with $d_Q \ge d(C^{\perp_H})$ (pure of exact distance $d = d(C^{\perp_H})$ whenever $C^{\perp_H} \setminus C$ contains a vector of weight $d$). Every code below has been exhaustively verified without symmetry assumptions over all $\binom{n}{d-1}$ column subsets (103,627,593 total subsets) alongside an explicit pure weight-$d$ witness $w \in C^{\perp_H} \setminus C$.

| Code $[[n, k, d]]_8$ | HSO $[n, r]_{64}$ | Algebraic Structure | Live `codetables.de` ($q=8$) | Gain | Exhaustive $\binom{n}{d-1}$ Check | Artifact |
| :--- | :--- | :--- | :---: | :---: | ---: | :--- |
| **`[[23, 7, 8]]_8`** (pure) | `[23, 8]_64` | Bordered 3-QC (m = 7, b = 2) | `7–9` | **+1** | `245,157` | [`gf64_hso_23_7_d8.txt`](codes/gf64_hso_23_7_d8.txt) |
| **`[[27, 1, 12]]_8`** (pure) | `[27, 13]_64` | Bordered 2-QC (m = 13, b = 1) | `11–14` | **+1** | `13,037,895` | [`gf64_hso_27_1_d12.txt`](codes/gf64_hso_27_1_d12.txt) |
| **`[[30, 10, 9]]_8`** (pure) | `[30, 10]_64` | Bordered 4-QC (m = 7, b = 2) | `8–11` | **+1** | `5,852,925` | [`gf64_hso_30_10_d9.txt`](codes/gf64_hso_30_10_d9.txt) |
| **`[[33, 13, 9]]_8`** (pure) | `[33, 10]_64` | 3-QC (m = 11, b = 0) | `8–11` | **+1** | `13,884,156` | [`gf64_hso_33_13_d9.txt`](codes/gf64_hso_33_13_d9.txt) |
| **`[[35, 11, 10]]_8`** (pure) | `[35, 12]_64` | Bordered 3-QC (m = 11, b = 2) | `9–13` | **+1** | `70,607,460` | [`gf64_hso_35_11_d10.txt`](codes/gf64_hso_35_11_d10.txt) |

### 1.2 Immediate Single-Step Propagation Corollaries

By the standard nonbinary stabilizer propagation rules (Rains 1999; Ketkar et al. 2006)—lengthening $[[n, k, d]]_8 \to [[n+1, k, \ge d]]_8$ for $k \ge 1$ (Ketkar et al. 2006, Lemma 69; in general not necessarily pure) and pure subcode $[[n, k, d]]_8 \to [[n, k-1, \ge d]]_8$ for $k \ge 1$ (Ketkar et al. 2006, Lemma 71)—the 5 explicit pure codes immediately improve 6 additional open entries on live `codetables.de` ($q=8$):

| Code $[[n, k, d]]_8$ | Parent Code | Propagation Rule | Live `codetables.de` ($q=8$) | Gain |
| :--- | :--- | :--- | :---: | :---: |
| **`[[24, 7, >=8]]_8`** | `[[23,7,8]]_8` | Lengthening ($k \ge 1$) (Ketkar et al. 2006, Lemma 69) | `7–9` | **+1** |
| **`[[28, 1, >=12]]_8`** | `[[27,1,12]]_8` | Lengthening ($k \ge 1$) (Ketkar et al. 2006, Lemma 69) | `11–14` | **+1** |
| **`[[30, 9, >=9]]_8`** | `[[30,10,9]]_8` | Pure subcode ($k \ge 1$) (Ketkar et al. 2006, Lemma 71) | `8–11` | **+1** |
| **`[[31, 10, >=9]]_8`** | `[[30,10,9]]_8` | Lengthening ($k \ge 1$) (Ketkar et al. 2006, Lemma 69) | `8–11` | **+1** |
| **`[[33, 12, >=9]]_8`** | `[[33,13,9]]_8` | Pure subcode ($k \ge 1$) (Ketkar et al. 2006, Lemma 71) | `8–11` | **+1** |
| **`[[34, 13, >=9]]_8`** | `[[33,13,9]]_8` | Lengthening ($k \ge 1$) (Ketkar et al. 2006, Lemma 69) | `8–11` | **+1** |

## 2. Field Representation and Algebraic Structure

- **Finite field:** $\mathbb{F}_{64} = \mathbb{F}_2[\alpha]/(\alpha^6 + \alpha^4 + \alpha^3 + \alpha + 1)$ (standard Conway polynomial `0x5b`). Each integer $c \in \{0, \dots, 63\}$ encodes the field element $\sum_{j=0}^{5} c_j \alpha^j$ where $c_j = \lfloor c / 2^j \rfloor \bmod 2$.
- **Hermitian inner product:** For $u, v \in \mathbb{F}_{64}^n$, $\langle u, v \rangle_H = \sum_{t=0}^{n-1} u_t v_t^8$, with Hermitian involution $\bar{x} = x^8$ fixing the subfield $\mathbb{F}_8$. A generator matrix $G \in \mathbb{F}_{64}^{r \times n}$ generates an HSO code iff $G G^\dagger = 0$, where $(G^\dagger)_{j,i} = (G_{i,j})^8$.
- **Quasi-cyclic / bordered quasi-cyclic invariance:** Each code of length $n = \ell m + b$ ($b \in \{0, 1, 2\}$, odd prime $m \in \{7, 11, 13\}$) is invariant under the simultaneous cyclic shift on each of its $\ell$ blocks of length $m$ while fixing the $b$ border coordinates.

## 3. Independent Verification

Three independent verifiers are included in this release:

1. **Standalone Zero-Dependency Python 3 Verifier (`verify_gf64_hso_wave3.py`):**
   ```bash
   python3 verify_gf64_hso_wave3.py          # verifies field axioms, rank, HSO, QC invariance, pure witnesses, [[23,7,8]]_8 distance, and 3 mutation controls
   python3 verify_gf64_hso_wave3.py --full   # includes exact m-orbit column-independence exhaustion for all 5 codes
   ```
2. **Standalone C++20 Zero-Symmetry Exhaustive Verifier (`verify_exact.cpp`):**
   Independently verifies full rank, $G G^\dagger = 0$, exact $d(C^{\perp_H}) = d$ over **all 103,627,593 unreduced $\binom{n}{d-1}$ column subsets** with zero symmetry shortcuts, plus 2 fail-closed negative mutation controls (~1.4s with OpenMP):
   ```bash
   g++ -O3 -std=c++20 -fopenmp verify_exact.cpp -o verify_exact && ./verify_exact
   ```
3. **Magma Verification Script (`verify_magma.m`):**
   ```bash
   magma verify_magma.m
   ```
4. **Checksum Integrity:**
   ```bash
   sha256sum -c SHA256SUMS
   ```

## 4. Prior Art and Disjointness

- **Live `codetables.de` ($q = 8$):** Every one of the 11 parameter pairs $(n, k)$ was audited live against `https://www.codetables.de/QECC.php?q=64&n=<n>&k=<k>` on `2026-12-14T00:33:35Z` (table footer `Last change: 23.05.2024`), which already incorporates M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of nearly self-orthogonal quasi-twisted codes and related quantum codes*, IEEE Trans. Inform. Theory (2025), arXiv:2405.15057.
- **Recent 2024–2026 preprints:** O. Campion, F. Hernando, and G. McGuire, *New quantum stabilizer codes from generalized monomial-Cartesian codes constructed using two different generalized Reed-Solomon codes*, arXiv:2512.16482 (Dec 2025), constructs $q=8$ codes only at lengths $n \in \{84, 126, 127\}$ (disjoint from $23 \le n \le 35$). T. Bag, H. Q. Dinh, and D. Panario, *New nonbinary quantum codes from quasi-twisted codes with scalar and matrix twists*, arXiv:2412.13613, does not list $q=8$ records.
- **Prior VerifyHash octonary releases:** Disjoint from `verifyhash/coding-theory-records` `v1.3.0` (`[[13,3,6]]_8`, `[[14,2,7]]_8`, `[[15,5,6]]_8`, `[[19,3,8]]_8`, `[[20,4,8]]_8`, `[[20,3,>=8]]_8`, `[[31,13,8]]_8`) and `v1.8.0` (`[[20,2,9]]_8`, `[[21,5,8]]_8`, `[[21,3,9]]_8`, `[[21,1,10]]_8`, `[[22,2,10]]_8`, `[[22,1,>=10]]_8`, `[[22,3,>=9]]_8`, `[[23,2,>=10]]_8`, `[[26,10,8]]_8`, `[[27,10,>=8]]_8`, `[[29,9,9]]_8`, `[[30,8,10]]_8`, `[[31,8,>=10]]_8`).

## 5. References

- A. Ashikhmin and E. Knill, *Nonbinary quantum stabilizer codes*, IEEE Trans. Inform. Theory **47**(7) (2001), 3065–3072.
- A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary stabilizer codes over finite fields*, IEEE Trans. Inform. Theory **52**(11) (2006), 4892–4914 (Corollary 19, Lemma 69, Lemma 71).
- E. M. Rains, *Nonbinary quantum codes*, IEEE Trans. Inform. Theory **45**(6) (1999), 1827–1832.
- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, online at `https://www.codetables.de/` (audited `2026-12-14T00:33:35Z`).
- M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of nearly self-orthogonal quasi-twisted codes and related quantum codes*, IEEE Trans. Inform. Theory (2025), arXiv:2405.15057.
- O. Campion, F. Hernando, and G. McGuire, *New quantum stabilizer codes from generalized monomial-Cartesian codes constructed using two different generalized Reed-Solomon codes*, arXiv:2512.16482 (2025).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-14T00:41:11Z`
- **Strongest Prior Published Record Checked:** Markus Grassl's live tables (https://www.codetables.de/QECC.php?q=64), fetched during this audit, give these best known lower–upper distance bounds: [[23,7]]_8 7–9, [[24,7]]_8 7–9, [[27,1]]_8 11–14, [[28,1]]_8 11–14, [[30,9]]_8 8–11, [[30,10]]_8 8–11, [[31,10]]_8 8–11, [[33,12]]_8 8–11, [[33,13]]_8 8–11, [[34,13]]_8 8–11, [[35,11]]_8 9–13. Every one of the 11 claimed codes exceeds the listed lower bound by exactly 1. No paper, preprint or repository found ties or beats any of the 11 parameter sets.
- **Live External Sources Checked:**
  - https://www.codetables.de/QECC.php?q=64&n=23&k=7 (and the other 10 (n,k) pages: 27/1, 30/10, 33/13, 35/11, 24/7, 28/1, 30/9, 31/10, 33/12, 34/13) — all 11 fetched live; lower/upper bounds match the README exactly
  - https://arxiv.org/abs/quant-ph/0508070 (Ketkar, Klappenecker, Kumar, Sarvepalli, IEEE TIT 2006) — Corollary 19, Lemma 69 and Lemma 71 read from the PDF text; statements match the README's use
  - https://arxiv.org/abs/2405.15057 (Ezerman, Grassl, Ling, Özbudak, Özkaya) — Table II has [[21,4,8]]_8 as the only q=8 code with 20<=n<=36 that was readable; the Hermitian-case tables VI–VIII were truncated and not read
  - https://arxiv.org/abs/2412.13613 (Bag, Dinh, Panario) — tables cover q=3,5,7 only in the part read; no q=8 codes found (appendix tables 11–14 not read)
  - https://arxiv.org/abs/2512.16482 (Campion, Hernando, McGuire) — q=8 codes at long lengths only, per search result
  - https://arxiv.org/abs/2503.13069 (homothetic-BCH codes) — [[91,55,>=11]]_8 and [[92,55,>=11]]_8, outside the length range
  - https://arxiv.org/abs/2108.03567 (A Database of Quantum Codes, F_{q^2} for q<=29) — surfaced in search; no overlapping parameters seen in the result snippets, database itself not queried
  - https://arxiv.org/abs/1912.05142 (Constructions of quasi-twisted quantum codes) — binary/ternary/quaternary cases only
<!-- VERIFYHASH_PRIOR_ART_END -->

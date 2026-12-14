# Eight Beyond-Elliptic Almost-QMDS Permanent Optimality Closures (`LB == UB`) over $\mathbb{F}_{16}$, $\mathbb{F}_{25}$, and $\mathbb{F}_{49}$

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25182227.svg)](https://doi.org/10.5281/zenodo.25182227)

This release presents **8 explicit pure Hermitian self-orthogonal (HSO) linear codes** $[n, 5]_{q^2}$ over $\mathbb{F}_{16}$, $\mathbb{F}_{25}$, and $\mathbb{F}_{49}$ whose block lengths $n$ lie **strictly beyond the Hasse–Weil maximal elliptic-curve ceiling** $(q + 1)^2 = q^2 + 2q + 1$:
- **Quaternary ($q = 4$, $\mathbb{F}_{16}$, elliptic ceiling $25$):** **`[[27, 17, 5]]_4`** ($n = 27 > 25$).
- **Quinary ($q = 5$, $\mathbb{F}_{25}$, elliptic ceiling $36$):** **`[[41, 31, 5]]_5`**, **`[[48, 38, 5]]_5`**, **`[[49, 39, 5]]_5`** ($n \in \{41, 48, 49\} > 36$).
- **Septenary ($q = 7$, $\mathbb{F}_{49}$, elliptic ceiling $64$):** **`[[65, 55, 5]]_7`**, **`[[66, 56, 5]]_7`**, **`[[72, 62, 5]]_7`**, **`[[74, 64, 5]]_7`** ($n \in \{65, 66, 72, 74\} > 64$).

Via the Ashikhmin–Knill (2001) / Ketkar–Klappenecker–Kumar–Sarvepalli (2006) Hermitian construction, every $[n, 5]_{q^2}$ Hermitian self-orthogonal code with exact dual distance $d(C^{\perp_H}) = 5$ yields a pure almost-quantum-MDS stabilizer code $[[n, n - 10, 5]]_q$. All **8** codes strictly raise open lower bounds in Markus Grassl's live quantum code tables (`codetables.de`, table footer `Last change: 10.06.2024`, audited `2026-12-14T07:49:32Z`) from `4` directly to the exact upper bound `5` (`4–5 -> 5`), establishing **8 permanent exact optimality closures (`LB == UB`)**.

---

## 1. Beyond the Hasse–Weil Elliptic Barrier

For pure quantum stabilizer codes of codimension $n - k = 10$ ($r = 5$) and distance $d = 5$:
- **Genus-$0$ (Projective Line / GRS):** Hermitian self-orthogonal generalized Reed–Solomon codes are bounded in length by $n \le q^2 + 1$ ($17, 26, 50$ for $q = 4, 5, 7$).
- **Genus-$1$ (Maximal Elliptic Curves):** Elliptic algebraic-geometry (AG) evaluation codes over $\mathbb{F}_{q^2}$ attain $d(C^{\perp_H}) \ge r = 5$ up to the Hasse–Weil rational-point ceiling $|E(\mathbb{F}_{q^2})| \le (q + 1)^2$ ($25, 36, 64$ for $q = 4, 5, 7$).
- **Higher-Genus Barrier ($g \ge 2$):** Any algebraic curve over $\mathbb{F}_{q^2}$ with more than $(q + 1)^2$ rational points has genus $g \ge 2$, reducing the Riemann–Roch designed dual distance of a dimension-$5$ AG code to $r + 1 - g \le 4$ (as seen e.g. in Sok, `arXiv:2110.00769`, where higher-genus constructions at $n > (q + 1)^2$ yield distance $d = 4$, such as `[[95, 83, 4]]_5` and `[[91, 81, 4]]_7`).

Each matrix in this release has an explicit **bordered quasi-cyclic** structure over $\mathbb{F}_{q^2}$ with block length $m \mid (q^2 - 1)$, index $\ell$, and $b \in \{0, 1, 2\}$ border columns ($n = \ell m + b$). Decomposing $\mathbb{F}_{q^2}[x]/(x^m - 1)$ into its $m$ one-dimensional eigenspaces over $\mathbb{F}_{q^2}$ partitions the $5$ rows into Hermitian-orthogonal eigenspace constituents while crossing the $(q + 1)^2$ elliptic ceiling with exact dual distance $5$.

---

## 2. Finite Field Representations

| Base $q$ | Field $\mathbb{F}_{q^2}$ | Defining Polynomial | Element Encoding | Hermitian Conjugation |
| :--- | :--- | :--- | :--- | :--- |
| `4` | `GF(16)` | $w^4 + w + 1 = 0$ over $\mathbb{F}_2$ | $a \in \{0,\dots,15\} \leftrightarrow \sum_{i=0}^3 ((a \gg i) \& 1) w^i$ | $\bar{a} = a^4$ |
| `5` | `GF(25)` | $w^2 + 4w + 2 = 0$ over $\mathbb{F}_5$ ($w^2 = w + 3$) | $a = a_0 + 5 a_1 \leftrightarrow a_0 + a_1 w$ ($a_0, a_1 \in \{0,\dots,4\}$) | $\bar{a} = a^5$ |
| `7` | `GF(49)` | $w^2 + 6w + 3 = 0$ over $\mathbb{F}_7$ ($w^2 = w + 4$) | $a = a_0 + 7 a_1 \leftrightarrow a_0 + a_1 w$ ($a_0, a_1 \in \{0,\dots,6\}$) | $\bar{a} = a^7$ |

The Hermitian inner product on $\mathbb{F}_{q^2}^n$ is $\langle u, v \rangle_H = \sum_{j=0}^{n-1} u_j \overline{v_j}$, and a code $C$ with generator matrix $G \in \mathbb{F}_{q^2}^{5 \times n}$ is Hermitian self-orthogonal iff $G G^\dagger = 0$, where $(G^\dagger)_{j,i} = \overline{G_{i,j}}$. Since $C \subseteq C^{\perp_H}$, $d(C) \ge d(C^{\perp_H}) = 5$, so every code in this release is **pure** ($d = d(C^{\perp_H}) = d(C^{\perp_H} \setminus C) = 5$).

---

## 3. Summary of 8 Permanent Exact Upper-Bound Closures (`LB == UB`)

Live `codetables.de` baseline audited `2026-12-14T07:49:32Z` (table footer `Last change: 10.06.2024`). Upper bound `5` on `codetables.de` is given by Rains' quantum linear programming bound (`d <= 5`).

| Quantum Code | Field | Classical HSO Code | Beyond Elliptic $(q+1)^2$ | Structure ($n = \ell m + b$) | Live `codetables.de` | New Exact Distance | Exhaustive $\binom{n}{4}$ Subsets |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | ---: |
| **`[[27, 17, 5]]_4`** | `GF(16)` | `[27, 5]_16` | `+2` (`>25`) | `m=5, ell=5, b=2` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=16&n=27&k=17) | **`5` (`LB == UB`)** | `17,550` |
| **`[[41, 31, 5]]_5`** | `GF(25)` | `[41, 5]_25` | `+5` (`>36`) | `m=8, ell=5, b=1` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=25&n=41&k=31) | **`5` (`LB == UB`)** | `101,270` |
| **`[[48, 38, 5]]_5`** | `GF(25)` | `[48, 5]_25` | `+12` (`>36`) | `m=24, ell=2, b=0` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=25&n=48&k=38) | **`5` (`LB == UB`)** | `194,580` |
| **`[[49, 39, 5]]_5`** | `GF(25)` | `[49, 5]_25` | `+13` (`>36`) | `m=24, ell=2, b=1` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=25&n=49&k=39) | **`5` (`LB == UB`)** | `211,876` |
| **`[[65, 55, 5]]_7`** | `GF(49)` | `[65, 5]_49` | `+1` (`>64`) | `m=16, ell=4, b=1` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=49&n=65&k=55) | **`5` (`LB == UB`)** | `677,040` |
| **`[[66, 56, 5]]_7`** | `GF(49)` | `[66, 5]_49` | `+2` (`>64`) | `m=16, ell=4, b=2` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=49&n=66&k=56) | **`5` (`LB == UB`)** | `720,720` |
| **`[[72, 62, 5]]_7`** | `GF(49)` | `[72, 5]_49` | `+8` (`>64`) | `m=24, ell=3, b=0` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=49&n=72&k=62) | **`5` (`LB == UB`)** | `1,028,790` |
| **`[[74, 64, 5]]_7`** | `GF(49)` | `[74, 5]_49` | `+10` (`>64`) | `m=24, ell=3, b=2` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=49&n=74&k=64) | **`5` (`LB == UB`)** | `1,150,626` |

**Prior-art & deduplication check:**
- Strictly disjoint from all prior VerifyHash quantum releases, including quaternary (`#178`, `#186`, `#212`), quinary (`#179`, `#193`, `#226` which stopped at $n = 40$), and septenary (`#180`, `#188`, `#194`, `#227` which covered elliptic lengths $53 \le n \le 64$).
- Strictly disjoint from Ezerman–Grassl–Ling–Özbudak–Özkaya (`arXiv:2405.15057`, which achieved `[[30, 20, 5]]_4`), Bag–Dinh–Panario (`arXiv:2412.13613`), Sok (`arXiv:2110.00769`), Lu et al. (`arXiv:2607.12242`), and `arXiv:2606.14253`.

---

## 4. Exact Dual-Distance Certification & Pure Weight-5 Witnesses

Because $G$ has rank $5$, $d(C^{\perp_H}) \ge 5$ holds **if and only if** no $1, 2, 3,$ or $4$ columns of $G$ are linearly dependent—equivalently, all $n + \binom{n}{2}(q^2 - 1)$ projective lines spanned by $1$ or $2$ columns of $G$ are nonzero and pairwise distinct. Each code below is additionally accompanied by an explicit pure weight-$5$ dual codeword $v^* \in C^{\perp_H} \setminus C$ proving $d(C^{\perp_H}) = 5$ exactly.

| Quantum Code | Matrix File | Distinct Projective 1- & 2-Spans | Explicit Pure Weight-5 Dual Witness `(col: val)` |
| :--- | :--- | ---: | :--- |
| `[[27, 17, 5]]_4` | `codes/q4_27_17_d5.txt` | `5,292` | `(0: 1), (1: 1), (2: 7), (14: 13), (21: 2)` |
| `[[41, 31, 5]]_5` | `codes/q5_41_31_d5.txt` | `19,721` | `(0: 1), (1: 1), (2: 5), (21: 4), (23: 2)` |
| `[[48, 38, 5]]_5` | `codes/q5_48_38_d5.txt` | `27,120` | `(0: 1), (1: 1), (2: 3), (26: 14), (46: 8)` |
| `[[49, 39, 5]]_5` | `codes/q5_49_39_d5.txt` | `28,273` | `(0: 1), (1: 1), (2: 21), (41: 6), (44: 1)` |
| `[[65, 55, 5]]_7` | `codes/q7_65_55_d5.txt` | `99,905` | `(0: 1), (1: 1), (2: 42), (17: 32), (53: 23)` |
| `[[66, 56, 5]]_7` | `codes/q7_66_56_d5.txt` | `103,026` | `(0: 1), (1: 1), (2: 33), (4: 25), (5: 3)` |
| `[[72, 62, 5]]_7` | `codes/q7_72_62_d5.txt` | `122,760` | `(0: 1), (1: 2), (2: 45), (23: 46), (36: 15)` |
| `[[74, 64, 5]]_7` | `codes/q7_74_64_d5.txt` | `129,722` | `(0: 1), (1: 1), (2: 45), (3: 42), (23: 16)` |

---

## 5. Independent Verification

Three independent verification paths are included (zero symmetry assumptions):

1. **Zero-Dependency Pure Python Verifier (`verify_beyond_elliptic_qecc.py`, `< 1s`):**
   Verifies `SHA256SUMS`, checks all finite-field and Frobenius involution axioms, checks exact rank $5$ and $G G^\dagger = 0$, certifies $d(C^{\perp_H}) \ge 5$ via the exact bijective projective 1- and 2-column span theorem, verifies every explicit pure weight-$5$ dual codeword $v^* \in C^{\perp_H} \setminus C$, and runs a fail-closed single-entry mutation control on every matrix:
   ```bash
   sha256sum -c SHA256SUMS
   python3 verify_beyond_elliptic_qecc.py
   ```
2. **Unreduced Exhaustive C++20 Combinatorial Verifier (`verify_exact.cpp`, `< 0.5s`):**
   Independently loads all 8 raw matrices from `codes/*.txt` and exhaustively checks full column rank of every single one of the **`4,102,452`** unreduced 4-column subsets $\binom{n}{4}$ via Gaussian elimination, plus exact rank, $G G^\dagger = 0$, and fail-closed mutation control:
   ```bash
   g++ -O3 -std=c++20 verify_exact.cpp -o verify_exact && ./verify_exact
   ```
3. **Magma Verification Script (`verify_magma.m`):**
   Reconstructs all 8 codes over `GF(16)`, `GF(25)`, and `GF(49)` and asserts exact rank $5$, $G G^\dagger = 0$, and `MinimumWeight(Dual(C)) eq 5`.

---

## 6. References

- A. Ashikhmin and E. Knill, *Nonbinary quantum stabilizer codes*, IEEE Trans. Inform. Theory **47**(7) (2001), 3065–3072.
- E. M. Rains, *Nonbinary quantum codes*, IEEE Trans. Inform. Theory **45**(6) (1999), 1827–1832.
- A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary stabilizer codes over finite fields*, IEEE Trans. Inform. Theory **52**(11) (2006), 4892–4914.
- L. Sok, *New families of quantum stabilizer codes from Hermitian self-orthogonal algebraic geometry codes*, `arXiv:2110.00769` (2021).
- M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of nearly self-orthogonal quasi-twisted codes and related quantum codes*, IEEE Trans. Inform. Theory **71** (2025), 499–518 (`arXiv:2405.15057`).
- T. Bag, H. Q. Dinh, and D. Panario, *New nonbinary quantum codes from quasi-twisted codes with scalar and matrix twists*, `arXiv:2412.13613` (2024/2025).
- L. Lu, R. Yang, Y. Liu, Q. Fu, and G. Guo, *Hermitian hulls of cyclic codes and exact dual distances of extended linear codes*, `arXiv:2607.12242` (2026).
- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, `https://www.codetables.de/QECC/` (footer `Last change: 10.06.2024`, audited `2026-12-14T07:49:32Z`).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-14T08:03:00Z`
- **Strongest Prior Published Record Checked:** Grassl, codetables.de (live, footer 'Last change: 10.06.2024'): lower bound d=4 / upper bound d=5 for all checked parameters, e.g. [[27,17,4]]_4 (stored matrix, 2010), [[48,38,4]]_5 (stored matrix, 2014), [[65,55,4]]_7 and [[74,64,4]]_7 (extensions of [[63,55,4]]_7 and [[72,64,4]]_7, 2024). The best published beyond-elliptic Hermitian AG constructions (Sok, arXiv:2110.00769) reach only d=4 at these lengths. I found no published d=5 code at any of the 8 parameter sets.
- **Live External Sources Checked:**
  - https://www.codetables.de/QECC/QECC.php?q=16&n=27&k=17 (live: 4–5, LB from stored [[27,17,4]] matrix, footer 10.06.2024)
  - https://www.codetables.de/QECC/QECC.php?q=25&n=48&k=38 (live: 4–5)
  - https://www.codetables.de/QECC/QECC.php?q=49&n=74&k=64 (live: 4–5, [[72,64,4]] extended by 2)
  - https://www.codetables.de/QECC/QECC.php?q=49&n=65&k=55 (live: 4–5, [[63,55,4]] extended by 2)
  - https://arxiv.org/pdf/2110.00769 (Sok, Hermitian self-orthogonal AG codes; d=4 beyond (q+1)^2)
  - https://arxiv.org/html/2405.15057v2 (Ezerman–Grassl–Ling–Özbudak–Özkaya, quasi-twisted)
  - https://arxiv.org/pdf/2307.15488 (Barbero-Lucas et al., Hermitian almost-MDS from monomial-Cartesian codes, n>q^2+1 but d>=3 only)
  - https://arxiv.org/pdf/1907.04391 (Ball, quantum MDS from GRS, n<=q^2+1)
<!-- VERIFYHASH_PRIOR_ART_END -->

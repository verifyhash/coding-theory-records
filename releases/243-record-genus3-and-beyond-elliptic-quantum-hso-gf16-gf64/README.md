# Record Quantum Stabilizer Codes over $\mathbb{F}_{16}$, $\mathbb{F}_{25}$, $\mathbb{F}_{49}$, and $\mathbb{F}_{64}$: Maximal Genus-3 Curve Codes at $n = 100$ and 20 Beyond-Elliptic Permanent Optimality Closures (`LB == UB`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25194979.svg)](https://doi.org/10.5281/zenodo.25194979)

This release presents **22 explicit pure Hermitian self-orthogonal (HSO) linear codes** $[n, r]_{q^2}$ across all four quadratic extension fields $\mathbb{F}_{16}$ ($q = 4$), $\mathbb{F}_{25}$ ($q = 5$), $\mathbb{F}_{49}$ ($q = 7$), and $\mathbb{F}_{64}$ ($q = 8$), together with **2 single-step Ketkar–Klappenecker–Kumar–Sarvepalli (2006) Lemma 69 corollaries**, strictly improving **24 open lower bounds** in Markus Grassl's live quantum code tables (`codetables.de`, table footer `Last change: 23.05.2024`, audited `2026-12-14T12:06:31Z`):

1. **Maximal Genus-3 Artin–Schreier Curve $\mathcal{X}_3 : y^4 + y = x^3$ over $\mathbb{F}_{64}$ ($N = 113$ rational points, stepping strictly past the genus-2 ceiling $N_{g=2}(\mathbb{F}_{64}) = 97$):**
   - **`[[100, 82, 7]]_8`** ($r = 9$, $G = 11 P_\infty$, raising `codetables.de` `6–9` to `7`, gain **+1**).
   - **`[[100, 80, 8]]_8`** ($r = 10$, $G = 12 P_\infty$, raising `codetables.de` `6–10` to `8`, gain **+2**).
2. **20 Beyond-Elliptic Almost-QMDS Permanent Exact Optimality Closures (`4–5 -> 5`, `LB == UB`)** via Residue-Scaled Hermitian Self-Orthogonal Lifting ($n > r^2 = 25$), each with block length $n$ strictly exceeding the Hasse–Weil maximal elliptic-curve ceiling $(q + 1)^2$:
   - **Quaternary ($q = 4$, $\mathbb{F}_{16}$, elliptic ceiling $25$):** `3` explicit closures **`[[28, 18, 5]]_4`**, **`[[29, 19, 5]]_4`**, **`[[32, 22, 5]]_4`** + `2` single-step lengthening corollaries **`[[29, 18, >=5]]_4`** and **`[[33, 22, >=5]]_4`**.
   - **Quinary ($q = 5$, $\mathbb{F}_{25}$, elliptic ceiling $36$):** `7` explicit closures **`[[42, 32, 5]]_5`** through **`[[47, 37, 5]]_5`** and **`[[50, 40, 5]]_5`**.
   - **Septenary ($q = 7$, $\mathbb{F}_{49}$, elliptic ceiling $64$):** `5` explicit closures **`[[67, 57, 5]]_7`** through **`[[71, 61, 5]]_7`**.
   - **Octonary ($q = 8$, $\mathbb{F}_{64}$, elliptic ceiling $81$):** `5` explicit closures **`[[82, 72, 5]]_8`** through **`[[86, 76, 5]]_8`**.

Every explicit generator matrix $G \in \mathbb{F}_{q^2}^{r \times n}$ in `codes/` is independently certified to satisfy:
- exact full rank $\operatorname{rank}(G) = r$, zero all-zero columns, and exact Hermitian self-orthogonality $G G^\dagger = 0$;
- exact zero-symmetry combinatorial independence of **all $\binom{n}{d-1}$ unreduced column subsets** (totaling **`17,214,783,739` unreduced subsets** across all `22` codes in `verify_exact.cpp`, plus exact algebraic Riemann–Roch certification for the two genus-3 AG codes and exhaustive $\binom{n}{4}$ certification for all `20` closures in pure Python);
- an explicit pure minimum-weight dual codeword $v^* \in C^{\perp_H} \setminus C$ of weight $d$ proving exactness $d(C^{\perp_H}) = d$ and purity ($d(C^{\perp_H} \setminus C) = d(C^{\perp_H}) = d$);
- rejection under a fail-closed single-entry mutation control.

---

## 1. Algebraic Structure

### 1.1 Residue-Scaled Hermitian Self-Orthogonal Lifting ($n > r^2$)

Let $B \in \mathbb{F}_{q^2}^{r \times n}$ be a full-rank matrix over $\mathbb{F}_{q^2}$ whose dual code $C(B)^\perp$ has minimum distance $d$. For a nowhere-zero scaling vector $v = (v_1, \dots, v_n) \in (\mathbb{F}_{q^2}^*)^n$, the column-scaled matrix $G = B \operatorname{diag}(v)$ preserves linear independence of every column subset identically, so $d(C(G)^{\perp_H}) = d(C(B)^\perp) = d$. Writing $w_j = v_j^{q+1} = \mathrm{N}_{\mathbb{F}_{q^2}/\mathbb{F}_q}(v_j) \in \mathbb{F}_q^*$, the Hermitian self-orthogonality condition $G G^\dagger = 0$ reduces to the homogeneous $\mathbb{F}_q$-linear system:
$$\sum_{j=1}^{n} w_j \, B_{a,j} \, B_{b,j}^q = 0 \qquad (1 \le a, b \le r).$$
Because $B_{a,j} B_{a,j}^q \in \mathbb{F}_q$ gives $r$ diagonal $\mathbb{F}_q$-equations and each pair $a < b$ decomposes over an $\mathbb{F}_q$-basis $\{1, \beta\}$ of $\mathbb{F}_{q^2}$ into two $\mathbb{F}_q$-equations, the total system has at most $r^2$ equations over $\mathbb{F}_q$ in $n$ unknowns. Since the field norm $\mathrm{N}_{\mathbb{F}_{q^2}/\mathbb{F}_q} : \mathbb{F}_{q^2}^* \to \mathbb{F}_q^*$ is surjective, **any nowhere-zero solution $w \in (\mathbb{F}_q^*)^n$ lifts directly to $v \in (\mathbb{F}_{q^2}^*)^n$ with $G G^\dagger = 0$ and zero dual-distance loss.**

### 1.2 Maximal Genus-3 Artin–Schreier Curve $\mathcal{X}_3 : y^4 + y = x^3$ over $\mathbb{F}_{64}$

Over $\mathbb{F}_{64}$ ($q = 8$), the smooth projective curve $\mathcal{X}_3 : y^4 + y = x^3$ has genus $g = (4 - 1)(3 - 1)/2 = 3$, unique place at infinity $P_\infty$ with Weierstrass semigroup $H(P_\infty) = \langle 3, 4 \rangle = \{0, 3, 4, 6, 7, 8, 9, 10, 11, 12, \dots\}$, and $112$ affine $\mathbb{F}_{64}$-rational points plus $P_\infty$, attaining the Hasse–Weil upper bound:
$$|\mathcal{X}_3(\mathbb{F}_{64})| = 64 + 1 + 2 \cdot 3 \cdot 8 = 113.$$
For any subset $D = \{P_1, \dots, P_{100}\} \subset \mathcal{X}_3(\mathbb{F}_{64}) \setminus \{P_\infty\}$ and one-point divisor $G = m P_\infty$ with $m \in \{11, 12\}$:
- $\dim \mathcal{L}(11 P_\infty) = 9$ with monomial basis $\{1, y, x, y^2, xy, x^2, y^3, x y^2, x^2 y\}$ and Goppa dual distance $d(C^{\perp_H}) \ge 11 - (2g - 2) = 7$;
- $\dim \mathcal{L}(12 P_\infty) = 10$ with monomial basis $\mathcal{L}(11 P_\infty) \cup \{x^3\}$ and Goppa dual distance $d(C^{\perp_H}) \ge 12 - (2g - 2) = 8$.

Because $y^4 = x^3 + y$ on $\mathcal{X}_3$, the Hermitian Gram system at $n = 100$ has reduced rank `80/100` for $r = 9$ (nullity `20`) and `93/100` for $r = 10$ (nullity `7`), yielding nowhere-zero weights $w \in (\mathbb{F}_8^*)^{100}$ and explicit pure HSO codes **`[[100, 82, 7]]_8`** and **`[[100, 80, 8]]_8`**.

### 1.3 Beyond-Elliptic Almost-QMDS Permanent Closures ($r = 5$, $d = 5$, `LB == UB`)

For pure quantum stabilizer codes of codimension $n - k = 10$ ($r = 5$), the quantum Singleton bound gives $d \le 6$, and for $n > q^2 + 1$ the live `codetables.de` upper bound is `5` (`4–5` across all `20` parameter pairs in Table 2.2). Algebraic-geometry evaluation codes from maximal elliptic curves attain $d = 5$ only up to the Hasse–Weil ceiling $(q + 1)^2 \in \{25, 36, 64, 81\}$ for $q \in \{4, 5, 7, 8\}$.

Every matrix $G \in \mathbb{F}_{q^2}^{5 \times n}$ in Table 2.2 is an explicit residue-scaled HSO lifting ($n > r^2 = 25$) of a $5 \times n$ matrix $B$ whose columns form a $3$-independent point set in $\mathrm{PG}(4, q^2)$ (every $4$ columns linearly independent), built from multi-block Vandermonde-cyclotomic constituents over $\mathbb{F}_{q^2}^*$ together with projective border columns. This produces **20 permanent `LB == UB` optimality closures** strictly beyond the elliptic ceiling across all four fields.

---

## 2. Finite Field Representations

| Base $q$ | Field $\mathbb{F}_{q^2}$ | Defining Polynomial | Element Encoding | Hermitian Conjugation |
| :--- | :--- | :--- | :--- | :--- |
| `4` | `GF(16)` | $\alpha^4 + \alpha + 1 = 0$ over $\mathbb{F}_2$ | $a \in \{0,\dots,15\} \leftrightarrow \sum_{i=0}^3 ((a \gg i) \& 1)\alpha^i$ | $\bar{a} = a^4$ |
| `5` | `GF(25)` | $\alpha^2 + 3 = 0$ ($\alpha^2 = 2$) over $\mathbb{F}_5$ | $a = a_0 + 5 a_1 \leftrightarrow a_0 + a_1 \alpha$ ($a_0, a_1 \in \{0,\dots,4\}$) | $\bar{a} = a^5$ |
| `7` | `GF(49)` | $\alpha^2 + 4 = 0$ ($\alpha^2 = 3$) over $\mathbb{F}_7$ | $a = a_0 + 7 a_1 \leftrightarrow a_0 + a_1 \alpha$ ($a_0, a_1 \in \{0,\dots,6\}$) | $\bar{a} = a^7$ |
| `8` | `GF(64)` | $\alpha^6 + \alpha + 1 = 0$ over $\mathbb{F}_2$ | $a \in \{0,\dots,63\} \leftrightarrow \sum_{i=0}^5 ((a \gg i) \& 1)\alpha^i$ | $\bar{a} = a^8$ |

---

## 3. Complete Tables of Verified Improvements

All metrics below are generated programmatically from [`codes/index.json`](codes/index.json) and compared against live `codetables.de` bounds (`Last change: 23.05.2024`, audited `2026-12-14T12:06:31Z`), prior literature (Jin–Xing 2012, Jin 2014, Munuera–Tenório–Torres 2016, Sok 2021 `arXiv:2110.00769`, Ezerman–Grassl–Ling–Özbudak–Özkaya `arXiv:2405.15057`, Bag–Dinh–Panario `arXiv:2412.13613`, Wang–Luo 2025 `arXiv:2501.16343`), and all earlier releases in this archive.

### 3.1 Maximal Genus-3 Curve $\mathcal{X}_3 : y^4 + y = x^3$ over $\mathbb{F}_{64}$ ($n = 100$)

| Matrix File | Quantum Code | $r$ | Divisor $G$ | Gram Rank | `codetables.de` Prior | Gain | Unreduced $\binom{n}{d-1}$ Certified |
| :--- | :--- | :---: | :--- | :---: | :---: | :---: | ---: |
| `gf64_g3_100_80_d8.txt` | `[[100, 80, 8]]_8` | `10` | `12*P_inf` | `93/100` | `6–10` | **+2** | `16,007,560,800` |
| `gf64_g3_100_82_d7.txt` | `[[100, 82, 7]]_8` | `9` | `11*P_inf` | `80/100` | `6–9` | **+1** | `1,192,052,400` |

### 3.2 Beyond-Elliptic Almost-QMDS Permanent Optimality Closures ($r = 5$, $d = 5$, `LB == UB`)

| Matrix File | Field | Quantum Code | Gram Rank | `codetables.de` Prior | New Bound | Unreduced $\binom{n}{4}$ Certified |
| :--- | :---: | :--- | :---: | :---: | :---: | ---: |
| `gf16_amds_28_18_d5.txt` | `GF(16)` | `[[28, 18, 5]]_4` | `18/28` | `4–5` | **`5` (`LB == UB`)** | `20,475` |
| `gf16_amds_29_19_d5.txt` | `GF(16)` | `[[29, 19, 5]]_4` | `18/29` | `4–5` | **`5` (`LB == UB`)** | `23,751` |
| `gf16_amds_32_22_d5.txt` | `GF(16)` | `[[32, 22, 5]]_4` | `19/32` | `4–5` | **`5` (`LB == UB`)** | `35,960` |
| `gf25_amds_42_32_d5.txt` | `GF(25)` | `[[42, 32, 5]]_5` | `25/42` | `4–5` | **`5` (`LB == UB`)** | `111,930` |
| `gf25_amds_43_33_d5.txt` | `GF(25)` | `[[43, 33, 5]]_5` | `25/43` | `4–5` | **`5` (`LB == UB`)** | `123,410` |
| `gf25_amds_44_34_d5.txt` | `GF(25)` | `[[44, 34, 5]]_5` | `25/44` | `4–5` | **`5` (`LB == UB`)** | `135,751` |
| `gf25_amds_45_35_d5.txt` | `GF(25)` | `[[45, 35, 5]]_5` | `25/45` | `4–5` | **`5` (`LB == UB`)** | `148,995` |
| `gf25_amds_46_36_d5.txt` | `GF(25)` | `[[46, 36, 5]]_5` | `25/46` | `4–5` | **`5` (`LB == UB`)** | `163,185` |
| `gf25_amds_47_37_d5.txt` | `GF(25)` | `[[47, 37, 5]]_5` | `25/47` | `4–5` | **`5` (`LB == UB`)** | `178,365` |
| `gf25_amds_50_40_d5.txt` | `GF(25)` | `[[50, 40, 5]]_5` | `25/50` | `4–5` | **`5` (`LB == UB`)** | `230,300` |
| `gf49_amds_67_57_d5.txt` | `GF(49)` | `[[67, 57, 5]]_7` | `24/67` | `4–5` | **`5` (`LB == UB`)** | `766,480` |
| `gf49_amds_68_58_d5.txt` | `GF(49)` | `[[68, 58, 5]]_7` | `24/68` | `4–5` | **`5` (`LB == UB`)** | `814,385` |
| `gf49_amds_69_59_d5.txt` | `GF(49)` | `[[69, 59, 5]]_7` | `24/69` | `4–5` | **`5` (`LB == UB`)** | `864,501` |
| `gf49_amds_70_60_d5.txt` | `GF(49)` | `[[70, 60, 5]]_7` | `24/70` | `4–5` | **`5` (`LB == UB`)** | `916,895` |
| `gf49_amds_71_61_d5.txt` | `GF(49)` | `[[71, 61, 5]]_7` | `24/71` | `4–5` | **`5` (`LB == UB`)** | `971,635` |
| `gf64_amds_82_72_d5.txt` | `GF(64)` | `[[82, 72, 5]]_8` | `25/82` | `4–5` | **`5` (`LB == UB`)** | `1,749,060` |
| `gf64_amds_83_73_d5.txt` | `GF(64)` | `[[83, 73, 5]]_8` | `25/83` | `4–5` | **`5` (`LB == UB`)** | `1,837,620` |
| `gf64_amds_84_74_d5.txt` | `GF(64)` | `[[84, 74, 5]]_8` | `25/84` | `4–5` | **`5` (`LB == UB`)** | `1,929,501` |
| `gf64_amds_85_75_d5.txt` | `GF(64)` | `[[85, 75, 5]]_8` | `25/85` | `4–5` | **`5` (`LB == UB`)** | `2,024,785` |
| `gf64_amds_86_76_d5.txt` | `GF(64)` | `[[86, 76, 5]]_8` | `25/86` | `4–5` | **`5` (`LB == UB`)** | `2,123,555` |

### 3.3 Single-Step Ketkar et al. (2006) Lemma 69 Corollaries

| Field | Derived Code | Explicit Parent | Propagation Rule | `codetables.de` Prior | Gain |
| :---: | :--- | :--- | :--- | :---: | :---: |
| `GF(16)` | `[[29, 18, >=5]]_4` | `[[28, 18, 5]]_4` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | `4–6` | **+1** |
| `GF(16)` | `[[33, 22, >=5]]_4` | `[[32, 22, 5]]_4` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | `4–6` | **+1** |

---

## 4. Independent Verification

### 4.1 Zero-Dependency Python 3 Verifier (`< 2s`)

```bash
python3 verify_quantum_hso.py
```

Verifies `SHA256SUMS`, independent field arithmetic for $\mathbb{F}_{16}, \mathbb{F}_{25}, \mathbb{F}_{49}, \mathbb{F}_{64}$, exact rank $r$ and $G G^\dagger = 0$ for all `22` matrices, independent point enumeration and Riemann–Roch reconstruction on $y^4 + y = x^3$ over $\mathbb{F}_{64}$ for both genus-3 codes, zero-symmetry exhaustive $\binom{n}{4}$ independence for all `20` beyond-elliptic closures, exact pure weight-$d$ witnesses $v^* \in C^{\perp_H} \setminus C$, both Ketkar Lemma 69 corollaries, and fail-closed single-entry mutation controls.

### 4.2 Standalone C++20 Exact Zero-Symmetry Combinatorial Verifier (`17,214,783,739` Subsets)

```bash
g++ -O3 -std=c++20 -pthread verify_exact.cpp -o verify_exact
./verify_exact --threads 12 --dir codes
```

Independently loads all `22` raw matrices in `codes/*.txt`, checks rank, HSO, and fail-closed mutation rejection, and exhaustively certifies linear independence of **all `17,214,783,739` unreduced $\binom{n}{d-1}$ column subsets** with zero symmetry reduction (including all `1,192,052,400` 6-subsets for `[[100, 82, 7]]_8` and all `16,007,560,800` 7-subsets for `[[100, 80, 8]]_8`).

### 4.3 Independent Magma Verification

```bash
magma verify_magma.m
```

### 4.4 File Integrity

```bash
sha256sum -c SHA256SUMS
```

---

## 5. References

1. M. Grassl, *Bounds on the Minimum Distance of Linear Codes and Quantum Codes*, `https://www.codetables.de/` (QECC tables for $q \in \{16, 25, 49, 64\}$, footer `Last change: 23.05.2024`, audited `2026-12-14T12:06:31Z`).
2. A. Ashikhmin and E. Knill, *Nonbinary Quantum Stabilizer Codes*, IEEE Transactions on Information Theory, Vol. 47, No. 7, pp. 3065–3072, 2001.
3. A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary Stabilizer Codes Over Finite Fields*, IEEE Transactions on Information Theory, Vol. 52, No. 11, pp. 4892–4914, 2006 (Lemma 69).
4. L. Jin and C. Xing, *Euclidean and Hermitian Self-orthogonal Algebraic Geometry Codes and Their Application to Quantum Codes*, Journal of Algebra, Vol. 366, pp. 139–156, 2012 (`arXiv:1308.3575`).
5. L. Jin, *Quantum Stabilizer Codes from Maximal Curves*, IEEE Transactions on Information Theory, Vol. 60, No. 1, pp. 313–316, 2014 (`arXiv:1311.2705`).
6. C. Munuera, W. Tenório, and F. Torres, *Quantum error-correcting codes from Algebraic Geometry codes of Castle type*, Quantum Information Processing, Vol. 15, pp. 4071–4088, 2016 (`arXiv:1604.07193`).
7. L. Sok, *New families of quantum stabilizer codes from Hermitian self-orthogonal algebraic geometry codes*, `arXiv:2110.00769`, 2021.
8. M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes*, IEEE Transactions on Information Theory, 2025 (`arXiv:2405.15057`).
9. T. Bag, H. Q. Dinh, and D. Panario, *New Nonbinary Quantum Codes from Quasi-Twisted Codes with Scalar and Matrix Twists*, `arXiv:2412.13613`, 2024.
10. P. Wang and J. Luo, *Self-orthogonal and self-dual codes from maximal curves*, `arXiv:2501.16343`, 2025.

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-14T13:38:44Z`
- **Strongest Prior Published Record Checked:** The live codetables.de entries (M. Grassl, https://www.codetables.de) are the strongest prior results. [[100,80]]_8 has bounds 6–10, from a [[94,80,6]] twisted-code construction extended by 6. [[28,18]]_4 has bounds 4–5. [[71,61]]_7 has bounds 4–5, from a [[69,61,4]] code extended by 2. No published paper (Jin 2014, Sok 2021, Wang–Luo 2025, arXiv:2506.00994, quantum caps literature) gives these parameters with a higher distance.
- **Live External Sources Checked:**
  - https://www.codetables.de/QECC/QECC.php?q=64&n=100&k=80 (live: 6–10, [[94,80,6]] extended)
  - https://www.codetables.de/QECC/QECC.php?q=16&n=28&k=18 (live: 4–5)
  - https://www.codetables.de/QECC/QECC.php?q=49&n=71&k=61 (live: 4–5)
  - https://arxiv.org/abs/1311.2705 (Jin, Quantum stabilizer codes from maximal curves)
  - https://arxiv.org/abs/2501.16343 (Wang–Luo, self-orthogonal codes from maximal curves)
  - https://arxiv.org/abs/2506.00994 (generic construction of self-orthogonal AG codes, y^q+y=x^m)
  - https://arxiv.org/abs/2110.00769 (Sok, HSO AG quantum codes)
  - https://arxiv.org/abs/0905.1059 (Bierbrauer et al., quantum caps in PG(4,4))
<!-- VERIFYHASH_PRIOR_ART_END -->

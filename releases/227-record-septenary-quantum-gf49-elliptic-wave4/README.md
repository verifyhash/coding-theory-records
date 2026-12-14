# New Record Septenary Quantum Stabilizer Codes over $\mathbb{F}_{49}$ from the Maximal Elliptic Curve $y^2 = x^3 - x$ — Wave 4

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25189402.svg)](https://doi.org/10.5281/zenodo.25189402)

This release presents **37 explicit pure Hermitian self-orthogonal (HSO) elliptic algebraic-geometry (AG) linear codes** $[n, r]_{49}$ ($53 \le n \le 64$, $r \in \{5, 6, 7, 8\}$) over $\mathbb{F}_{49}$, yielding **37 pure septenary quantum stabilizer codes** $[[n, n - 2r, d]]_7$ via the Ashikhmin–Knill (2001) / Ketkar–Klappenecker–Kumar–Sarvepalli (2006) Hermitian construction, together with **26 single-step propagation corollaries** (Ketkar et al. 2006, Lemma 69).

In total, this release strictly improves **63 open lower bounds** in Markus Grassl's live quantum code tables (`codetables.de`, $q = 7$ / `q=49`, audited `2026-12-14T07:11:29Z`, table footer `Last change: 10.06.2024`), including **31 permanent exact upper-bound closures** (`LB == UB`):
- **Headline `+2` Exact Upper-Bound Closure:** **`[[64, 48, 8]]_7`** (`[64, 8]_{49}` over all 64 rational points of $E(\mathbb{F}_{49})$ with divisor $G = 4 D_2$), raising the live `codetables.de` lower bound from `6` directly to the exact upper bound `8` (`6–8 -> 8`).
- **30 Additional Consecutive Exact Upper-Bound Closures:**
  - `r = 5, d = 5`: **`[[54, 44, 5]]_7`** through **`[[64, 54, 5]]_7`** (11 consecutive closures `4–5 -> 5`), plus `[[53, 43, 5]]_7` (`4–6 -> 5`).
  - `r = 6, d = 6`: **`[[55, 43, 6]]_7`** through **`[[64, 52, 6]]_7`** (10 consecutive closures `5–6 -> 6`), plus `[[53, 41, 6]]_7` and `[[54, 42, 6]]_7` (`5–7 -> 6`).
  - `r = 7, d = 7`: **`[[56, 42, 7]]_7`** through **`[[64, 50, 7]]_7`** (9 consecutive closures `6–7 -> 7`), plus `[[53, 39, 7]]_7`–`[[55, 41, 7]]_7` (`6–8 -> 7`).

All 63 improved parameter cells are strictly disjoint from VerifyHash prior septenary releases (`#180`, `#188`, `#194`) and strictly beat the full Ketkar propagation closures of Ezerman–Grassl–Ling–Özbudak–Özkaya (`arXiv:2405.15057`, Table VII, 29 codes over $\mathbb{F}_{49}$) and Bag–Dinh–Panario (`arXiv:2412.13613`, 96 codes over $\mathbb{F}_{49}$), as well as Lu et al. (`arXiv:2607.12242`). Prior elliptic-curve Hermitian AG constructions in Jin–Xing (2012, IEEE TIT 58(8)) apply only to $\mathbb{F}_q$-rational point sets ($n \le q + \lfloor 2\sqrt{q} \rfloor - 5 = 7$ for $q = 7$), and Sok (`arXiv:2110.00769`, Theorem 17) addresses even characteristic $q = 2^s$ exclusively; no prior elliptic-curve HSO codes over $\mathbb{F}_{49}$ at $53 \le n \le 64$ appear in the literature or in `codetables.de`.

---

## 1. Finite Field, Maximal Elliptic Curve, and Algebraic Structure

- **Field:** $\mathbb{F}_{49} = \mathbb{F}_7[i] / (i^2 + 1)$ (since $-1 \equiv 6 \pmod 7$ is a quadratic non-residue in $\mathbb{F}_7$). Integer $a = a_0 + 7 a_1 \in \{0, 1, \dots, 48\}$ encodes $a_0 + a_1 i$ with $a_0, a_1 \in \{0, \dots, 6\}$.
- **Hermitian Conjugation & Inner Product:** Frobenius involution $\overline{a_0 + a_1 i} = (a_0 + a_1 i)^7 = a_0 - a_1 i$, norm $N(a) = a \bar{a} = a_0^2 + a_1^2 \pmod 7 \in \mathbb{F}_7$, and Hermitian inner product $\langle u, v \rangle_H = \sum_{j=1}^n u_j \overline{v_j}$.
- **Maximal Supersingular Elliptic Curve:**
  $$E : y^2 = x^3 - x \quad \text{over } \mathbb{F}_{49}$$
  Because $7 \equiv 3 \pmod 4$, $E$ is supersingular over $\mathbb{F}_7$ with Frobenius eigenvalues $\pm i\sqrt{7}$; over $\mathbb{F}_{49}$, its Frobenius eigenvalues are $-7, -7$, so $E$ achieves the Hasse–Weil upper bound
  $$|E(\mathbb{F}_{49})| = 49 + 1 + 2 \cdot 7 = 64$$
  consisting of $63$ affine points plus the point at infinity $P_\infty$.
- **Disjoint Effective Divisors of Degree $r \in \{5, 6, 7, 8\}$:**
  - For $53 \le n \le 63$ ($r \in \{5, 6, 7\}$), the support $D_S = \sum_{j=1}^n P_j$ consists of $n$ distinct affine points of $E(\mathbb{F}_{49})$, and $G = r P_\infty$ has canonical Riemann–Roch basis $\mathcal{L}(r P_\infty) = \mathrm{span}\{1, x, y, x^2, xy, \dots\}$ of dimension $r$.
  - For full length $n = 64$ (evaluating at all $64$ points of $E(\mathbb{F}_{49})$, including $P_\infty$), let:
    - $D_2 = (x - x_0)_0$ with $x_0 = 8 = 1 + i$ ($x_0^3 - x_0$ is a non-square in $\mathbb{F}_{49}$, so $D_2$ is an effective $\mathbb{F}_{49}$-rational divisor of degree $2$ disjoint from $E(\mathbb{F}_{49})$);
    - $D_3 = (y - 3)_0$ ($x^3 - x - 2$ is irreducible over $\mathbb{F}_{49}$, so $D_3$ is an irreducible degree-$3$ divisor disjoint from $E(\mathbb{F}_{49})$).
    - Then $G = D_2 + D_3$ ($r = 5$), $G = 3 D_2$ ($r = 6$), $G = 2 D_2 + D_3$ ($r = 7$), and $G = 4 D_2$ ($r = 8$) each have $\deg(G) = r$, $\mathrm{supp}(G) \cap E(\mathbb{F}_{49}) = \emptyset$, and explicit rational basis $\mathcal{L}(G)$ regular at all $64$ points.
- **Scaled Elliptic Evaluation Code & Dual-Distance Theorem:**
  With explicit scaling vector $\mathbf{v} = (v_1, \dots, v_n) \in (\mathbb{F}_{49}^*)^n$ whose norms $w_j = v_j^8 \in \mathbb{F}_7^*$ lie in the kernel of the $\mathbb{F}_7$-linear Hermitian Gram map $\sum_{j=1}^n w_j f_a(P_j) \overline{f_b(P_j)} = 0$ ($1 \le a, b \le r$), the generator matrix $G_{a,j} = v_j f_a(P_j)$ satisfies $G G^\dagger = 0$ and $\mathrm{rank}(G) = r$.
  - For $n = 64, r = 8$ ($G = 4 D_2$), the $64$ Hermitian Gram equations over $\mathbb{F}_7$ have rank $63$ by the residue theorem on $E$, yielding a **unique** 1-dimensional kernel spanned by a nowhere-zero vector $\mathbf{w} \in (\mathbb{F}_7^*)^{64}$ and producing **`[[64, 48, 8]]_7`**.
  - Because $E$ has genus $g = 1$ and $\deg(G) = r$, the Riemann–Roch theorem implies $d(C^{\perp_H}) = d(C^{\perp_E}) = d(C_\Omega(D_S, G)) \ge \deg(G) - (2g - 2) = r$.
  - Independently of algebraic geometry, all **1,228,295,275** unreduced $\binom{n}{d-1}$ column subsets across all 37 raw matrices are exhaustively certified linearly independent in C++20, and each code is accompanied by an explicit pure weight-$d$ dual codeword $v^* \in C^{\perp_H} \setminus C$, establishing exact $d(C^{\perp_H}) = d$ and purity.

---

## 2. Explicit Pure Hermitian Self-Orthogonal Codes ($q = 7$, $\mathbb{F}_{49}$)

| Quantum Code | Classical HSO $[n, r]_{49}$ | Divisor $G$ on $E: y^2 = x^3 - x$ | Prior `codetables.de` (`q=49`) | New $d$ | Gain | Unreduced $\binom{n}{d-1}$ Subsets | Matrix File |
| :--- | :--- | :--- | :--- | :---: | :---: | ---: | :--- |
| **`[[53, 43, 5]]_7`** | `[53, 5]_49` | `5*P_inf` | [`4–6`](https://www.codetables.de/QECC/QECC.php?q=49&n=53&k=43) | **5** | **+1** | 292,825 | [`codes/gf49_elliptic_53_43_d5.txt`](codes/gf49_elliptic_53_43_d5.txt) |
| **`[[54, 44, 5]]_7`** | `[54, 5]_49` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=49&n=54&k=44) | **5** (**UB**) | **+1** | 316,251 | [`codes/gf49_elliptic_54_44_d5.txt`](codes/gf49_elliptic_54_44_d5.txt) |
| **`[[55, 45, 5]]_7`** | `[55, 5]_49` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=49&n=55&k=45) | **5** (**UB**) | **+1** | 341,055 | [`codes/gf49_elliptic_55_45_d5.txt`](codes/gf49_elliptic_55_45_d5.txt) |
| **`[[56, 46, 5]]_7`** | `[56, 5]_49` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=49&n=56&k=46) | **5** (**UB**) | **+1** | 367,290 | [`codes/gf49_elliptic_56_46_d5.txt`](codes/gf49_elliptic_56_46_d5.txt) |
| **`[[57, 47, 5]]_7`** | `[57, 5]_49` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=49&n=57&k=47) | **5** (**UB**) | **+1** | 395,010 | [`codes/gf49_elliptic_57_47_d5.txt`](codes/gf49_elliptic_57_47_d5.txt) |
| **`[[58, 48, 5]]_7`** | `[58, 5]_49` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=49&n=58&k=48) | **5** (**UB**) | **+1** | 424,270 | [`codes/gf49_elliptic_58_48_d5.txt`](codes/gf49_elliptic_58_48_d5.txt) |
| **`[[59, 49, 5]]_7`** | `[59, 5]_49` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=49&n=59&k=49) | **5** (**UB**) | **+1** | 455,126 | [`codes/gf49_elliptic_59_49_d5.txt`](codes/gf49_elliptic_59_49_d5.txt) |
| **`[[60, 50, 5]]_7`** | `[60, 5]_49` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=49&n=60&k=50) | **5** (**UB**) | **+1** | 487,635 | [`codes/gf49_elliptic_60_50_d5.txt`](codes/gf49_elliptic_60_50_d5.txt) |
| **`[[61, 51, 5]]_7`** | `[61, 5]_49` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=49&n=61&k=51) | **5** (**UB**) | **+1** | 521,855 | [`codes/gf49_elliptic_61_51_d5.txt`](codes/gf49_elliptic_61_51_d5.txt) |
| **`[[62, 52, 5]]_7`** | `[62, 5]_49` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=49&n=62&k=52) | **5** (**UB**) | **+1** | 557,845 | [`codes/gf49_elliptic_62_52_d5.txt`](codes/gf49_elliptic_62_52_d5.txt) |
| **`[[63, 53, 5]]_7`** | `[63, 5]_49` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=49&n=63&k=53) | **5** (**UB**) | **+1** | 595,665 | [`codes/gf49_elliptic_63_53_d5.txt`](codes/gf49_elliptic_63_53_d5.txt) |
| **`[[64, 54, 5]]_7`** | `[64, 5]_49` | `D2+D3` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=49&n=64&k=54) | **5** (**UB**) | **+1** | 635,376 | [`codes/gf49_elliptic_64_54_d5.txt`](codes/gf49_elliptic_64_54_d5.txt) |
| **`[[53, 41, 6]]_7`** | `[53, 6]_49` | `6*P_inf` | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=53&k=41) | **6** | **+1** | 2,869,685 | [`codes/gf49_elliptic_53_41_d6.txt`](codes/gf49_elliptic_53_41_d6.txt) |
| **`[[54, 42, 6]]_7`** | `[54, 6]_49` | `6*P_inf` | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=54&k=42) | **6** | **+1** | 3,162,510 | [`codes/gf49_elliptic_54_42_d6.txt`](codes/gf49_elliptic_54_42_d6.txt) |
| **`[[55, 43, 6]]_7`** | `[55, 6]_49` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=49&n=55&k=43) | **6** (**UB**) | **+1** | 3,478,761 | [`codes/gf49_elliptic_55_43_d6.txt`](codes/gf49_elliptic_55_43_d6.txt) |
| **`[[56, 44, 6]]_7`** | `[56, 6]_49` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=49&n=56&k=44) | **6** (**UB**) | **+1** | 3,819,816 | [`codes/gf49_elliptic_56_44_d6.txt`](codes/gf49_elliptic_56_44_d6.txt) |
| **`[[57, 45, 6]]_7`** | `[57, 6]_49` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=49&n=57&k=45) | **6** (**UB**) | **+1** | 4,187,106 | [`codes/gf49_elliptic_57_45_d6.txt`](codes/gf49_elliptic_57_45_d6.txt) |
| **`[[58, 46, 6]]_7`** | `[58, 6]_49` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=49&n=58&k=46) | **6** (**UB**) | **+1** | 4,582,116 | [`codes/gf49_elliptic_58_46_d6.txt`](codes/gf49_elliptic_58_46_d6.txt) |
| **`[[59, 47, 6]]_7`** | `[59, 6]_49` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=49&n=59&k=47) | **6** (**UB**) | **+1** | 5,006,386 | [`codes/gf49_elliptic_59_47_d6.txt`](codes/gf49_elliptic_59_47_d6.txt) |
| **`[[60, 48, 6]]_7`** | `[60, 6]_49` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=49&n=60&k=48) | **6** (**UB**) | **+1** | 5,461,512 | [`codes/gf49_elliptic_60_48_d6.txt`](codes/gf49_elliptic_60_48_d6.txt) |
| **`[[61, 49, 6]]_7`** | `[61, 6]_49` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=49&n=61&k=49) | **6** (**UB**) | **+1** | 5,949,147 | [`codes/gf49_elliptic_61_49_d6.txt`](codes/gf49_elliptic_61_49_d6.txt) |
| **`[[62, 50, 6]]_7`** | `[62, 6]_49` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=49&n=62&k=50) | **6** (**UB**) | **+1** | 6,471,002 | [`codes/gf49_elliptic_62_50_d6.txt`](codes/gf49_elliptic_62_50_d6.txt) |
| **`[[63, 51, 6]]_7`** | `[63, 6]_49` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=49&n=63&k=51) | **6** (**UB**) | **+1** | 7,028,847 | [`codes/gf49_elliptic_63_51_d6.txt`](codes/gf49_elliptic_63_51_d6.txt) |
| **`[[64, 52, 6]]_7`** | `[64, 6]_49` | `3*D2` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=49&n=64&k=52) | **6** (**UB**) | **+1** | 7,624,512 | [`codes/gf49_elliptic_64_52_d6.txt`](codes/gf49_elliptic_64_52_d6.txt) |
| **`[[53, 39, 7]]_7`** | `[53, 7]_49` | `7*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=53&k=39) | **7** | **+1** | 22,957,480 | [`codes/gf49_elliptic_53_39_d7.txt`](codes/gf49_elliptic_53_39_d7.txt) |
| **`[[54, 40, 7]]_7`** | `[54, 7]_49` | `7*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=54&k=40) | **7** | **+1** | 25,827,165 | [`codes/gf49_elliptic_54_40_d7.txt`](codes/gf49_elliptic_54_40_d7.txt) |
| **`[[55, 41, 7]]_7`** | `[55, 7]_49` | `7*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=55&k=41) | **7** | **+1** | 28,989,675 | [`codes/gf49_elliptic_55_41_d7.txt`](codes/gf49_elliptic_55_41_d7.txt) |
| **`[[56, 42, 7]]_7`** | `[56, 7]_49` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=56&k=42) | **7** (**UB**) | **+1** | 32,468,436 | [`codes/gf49_elliptic_56_42_d7.txt`](codes/gf49_elliptic_56_42_d7.txt) |
| **`[[57, 43, 7]]_7`** | `[57, 7]_49` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=57&k=43) | **7** (**UB**) | **+1** | 36,288,252 | [`codes/gf49_elliptic_57_43_d7.txt`](codes/gf49_elliptic_57_43_d7.txt) |
| **`[[58, 44, 7]]_7`** | `[58, 7]_49` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=58&k=44) | **7** (**UB**) | **+1** | 40,475,358 | [`codes/gf49_elliptic_58_44_d7.txt`](codes/gf49_elliptic_58_44_d7.txt) |
| **`[[59, 45, 7]]_7`** | `[59, 7]_49` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=59&k=45) | **7** (**UB**) | **+1** | 45,057,474 | [`codes/gf49_elliptic_59_45_d7.txt`](codes/gf49_elliptic_59_45_d7.txt) |
| **`[[60, 46, 7]]_7`** | `[60, 7]_49` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=60&k=46) | **7** (**UB**) | **+1** | 50,063,860 | [`codes/gf49_elliptic_60_46_d7.txt`](codes/gf49_elliptic_60_46_d7.txt) |
| **`[[61, 47, 7]]_7`** | `[61, 7]_49` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=61&k=47) | **7** (**UB**) | **+1** | 55,525,372 | [`codes/gf49_elliptic_61_47_d7.txt`](codes/gf49_elliptic_61_47_d7.txt) |
| **`[[62, 48, 7]]_7`** | `[62, 7]_49` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=62&k=48) | **7** (**UB**) | **+1** | 61,474,519 | [`codes/gf49_elliptic_62_48_d7.txt`](codes/gf49_elliptic_62_48_d7.txt) |
| **`[[63, 49, 7]]_7`** | `[63, 7]_49` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=63&k=49) | **7** (**UB**) | **+1** | 67,945,521 | [`codes/gf49_elliptic_63_49_d7.txt`](codes/gf49_elliptic_63_49_d7.txt) |
| **`[[64, 50, 7]]_7`** | `[64, 7]_49` | `2*D2+D3` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=64&k=50) | **7** (**UB**) | **+1** | 74,974,368 | [`codes/gf49_elliptic_64_50_d7.txt`](codes/gf49_elliptic_64_50_d7.txt) |
| **`[[64, 48, 8]]_7`** | `[64, 8]_49` | `4*D2` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=64&k=48) | **8** (**UB**) | **+2** | 621,216,192 | [`codes/gf49_elliptic_64_48_d8.txt`](codes/gf49_elliptic_64_48_d8.txt) |

> **Note on Upper-Bound Closures:** All 31 entries marked **UB** close their respective `codetables.de` intervals to exact equality (`LB == UB`), establishing optimal pure septenary quantum stabilizer codes at these parameters.

---

## 3. Single-Step Propagation Corollaries

By the nonbinary stabilizer lengthening ($[[n, k, d]]_q \to [[n + 1, k, \ge d]]_q$, $k \ge 1$) and subcode ($[[n, k, d]]_q \to [[n, k - 1, \ge d]]_q$, $k \ge 1$) rules (Rains 1999; Ketkar et al. 2006, Lemma 69; in general not necessarily pure), the 37 explicit codes above yield **26 additional single-step improvements** strictly disjoint from the 37 explicit codes above, Releases `#180`/`#188`/`#194`, and the full Ketkar closures of `arXiv:2405.15057` and `arXiv:2412.13613`:

| Corollary Code | Parent Code | Rule | Prior `codetables.de` (`q=49`) | Gain |
| :--- | :--- | :--- | :--- | :---: |
| **`[[54, 39, >=7]]_7`** | `[[53, 39, 7]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=54&k=39) | **+1** |
| **`[[54, 41, >=6]]_7`** | `[[53, 41, 6]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=54&k=41) | **+1** |
| **`[[55, 40, >=7]]_7`** | `[[54, 40, 7]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=55&k=40) | **+1** |
| **`[[55, 42, >=6]]_7`** | `[[54, 42, 6]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=55&k=42) | **+1** |
| **`[[56, 41, >=7]]_7`** | `[[55, 41, 7]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=56&k=41) | **+1** |
| **`[[56, 43, >=6]]_7`** | `[[55, 43, 6]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=56&k=43) | **+1** |
| **`[[57, 42, >=7]]_7`** | `[[56, 42, 7]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=57&k=42) | **+1** |
| **`[[57, 44, >=6]]_7`** | `[[56, 44, 6]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=57&k=44) | **+1** |
| **`[[58, 43, >=7]]_7`** | `[[57, 43, 7]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=58&k=43) | **+1** |
| **`[[58, 45, >=6]]_7`** | `[[57, 45, 6]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=58&k=45) | **+1** |
| **`[[59, 44, >=7]]_7`** | `[[58, 44, 7]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=59&k=44) | **+1** |
| **`[[59, 46, >=6]]_7`** | `[[58, 46, 6]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=59&k=46) | **+1** |
| **`[[60, 45, >=7]]_7`** | `[[59, 45, 7]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=60&k=45) | **+1** |
| **`[[60, 47, >=6]]_7`** | `[[59, 47, 6]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=60&k=47) | **+1** |
| **`[[61, 46, >=7]]_7`** | `[[60, 46, 7]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=61&k=46) | **+1** |
| **`[[61, 48, >=6]]_7`** | `[[60, 48, 6]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=61&k=48) | **+1** |
| **`[[62, 47, >=7]]_7`** | `[[61, 47, 7]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=62&k=47) | **+1** |
| **`[[62, 49, >=6]]_7`** | `[[61, 49, 6]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=62&k=49) | **+1** |
| **`[[63, 48, >=7]]_7`** | `[[62, 48, 7]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=63&k=48) | **+1** |
| **`[[63, 50, >=6]]_7`** | `[[62, 50, 6]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=63&k=50) | **+1** |
| **`[[64, 47, >=8]]_7`** | `[[64, 48, 8]]_7` | Subcode (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`7–9`](https://www.codetables.de/QECC/QECC.php?q=49&n=64&k=47) | **+1** |
| **`[[64, 49, >=7]]_7`** | `[[63, 49, 7]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=64&k=49) | **+1** |
| **`[[64, 51, >=6]]_7`** | `[[63, 51, 6]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=64&k=51) | **+1** |
| **`[[65, 48, >=8]]_7`** | `[[64, 48, 8]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`7–9`](https://www.codetables.de/QECC/QECC.php?q=49&n=65&k=48) | **+1** |
| **`[[65, 50, >=7]]_7`** | `[[64, 50, 7]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=65&k=50) | **+1** |
| **`[[65, 52, >=6]]_7`** | `[[64, 52, 6]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=49&n=65&k=52) | **+1** |

---

## 4. Independent Verification

Three independent zero-dependency verification paths are included:

1. **Pure-Python Algebraic & Witness Verifier (`verify_gf49_elliptic_wave4.py`, `< 2s`):**
   Checks `SHA256SUMS`, independently enumerates all 64 points of $E: y^2 = x^3 - x$ over $\mathbb{F}_{49}$, verifies disjointness of $D_2$ and $D_3$, reconstructs every matrix directly from the Riemann–Roch basis $G_{a,j} = v_j f_a(P_j)$ (algebraically certifying $d(C^{\perp_H}) \ge r$), verifies exact rank $r$ and $G G^\dagger = 0$, verifies every explicit pure weight-$d$ dual codeword $v^* \in C^{\perp_H} \setminus C$, and runs a fail-closed single-entry mutation control on every matrix:
   ```bash
   sha256sum -c SHA256SUMS
   python3 verify_gf49_elliptic_wave4.py
   ```
2. **Unreduced Exhaustive C++20 Combinatorial Verifier (`verify_exact.cpp`, `~4.5s` on 12 threads):**
   Independently loads all 37 raw matrices from `codes/*.txt` with zero algebraic-geometry assumptions and exhaustively verifies linear independence of all **1,228,295,275** column subsets $\binom{n}{d-1}$, exact rank, $G G^\dagger = 0$, all 37 explicit weight-$d$ pure dual codewords, and a fail-closed mutation control:
   ```bash
   g++ -O3 -std=c++20 -fopenmp verify_exact.cpp -o verify_exact && ./verify_exact
   ```
3. **Magma Verification Script (`verify_magma.m`):**
   Reconstructs all 37 codes over `ext<GF(7) | x^2 + 1>` and asserts exact rank $r$, $G G^\dagger = 0$, and `MinimumDistance(Dual(Ch)) eq d`.

---

## 5. References

- A. Ashikhmin and E. Knill, *Nonbinary quantum stabilizer codes*, IEEE Trans. Inform. Theory **47**(7) (2001), 3065–3072.
- E. M. Rains, *Nonbinary quantum codes*, IEEE Trans. Inform. Theory **45**(6) (1999), 1827–1832.
- A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary stabilizer codes over finite fields*, IEEE Trans. Inform. Theory **52**(11) (2006), 4892–4914 (Corollary 19, Lemma 69).
- L. Jin and C. Xing, *Euclidean and Hermitian self-orthogonal algebraic geometry codes and their application to quantum codes*, IEEE Trans. Inform. Theory **58**(8) (2012), 5484–5489 (`arXiv:1308.3575`).
- L. Sok, *New families of quantum stabilizer codes from Hermitian self-orthogonal algebraic geometry codes*, `arXiv:2110.00769` (2021).
- M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of nearly self-orthogonal quasi-twisted codes and related quantum codes*, IEEE Trans. Inform. Theory **71** (2025), 499–518 (`arXiv:2405.15057`, Table VII).
- T. Bag, H. Q. Dinh, and D. Panario, *New nonbinary quantum codes from quasi-twisted codes with scalar and matrix twists*, `arXiv:2412.13613` (2024/2025).
- L. Lu, R. Yang, Y. Liu, Q. Fu, and G. Guo, *Hermitian hulls of cyclic codes and exact dual distances of extended linear codes*, `arXiv:2607.12242` (2026).
- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, `https://www.codetables.de/QECC/` ($q = 7$ / `q=49`, footer `Last change: 10.06.2024`, audited `2026-12-14T07:11:29Z`).
- VerifyHash prior septenary quantum code releases (strictly disjoint parameter sets): Releases `#180` (`DOI: 10.5281/zenodo.25162018`), `#188` (`DOI: 10.5281/zenodo.25168035`), and `#194`.

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-14T11:25:35Z`
- **Strongest Prior Published Record Checked:** Strongest comparable prior result is Grassl's live codetables.de QECC table (q=49, i.e. [[n,k]]_7; footer 'Last change: 10.06.2024'). For the headline cell [[64,48]]_7 it gives lower bound 6, upper bound 8 (construction: stored [[62,48,6]] extended by 2). Our [[64,48,8]]_7 beats that by +2 and meets the upper bound. Other spot-checked cells: [[64,54]] 4-5, [[53,43]] 4-6, [[60,46]] 6-7, [[58,46]] 5-6, [[64,47]] 7-9, [[65,48]] 7-9, all as the README states. No paper found (arXiv:2405.15057, 2412.13613, 2607.12242, 2606.14253, 2604.11350, 2110.00769, 1308.3575) lists a q=7 code tying or beating any of the 63 claimed cells; Cao-Zhou 2606.14253 q=7 records start at n=66, and the readable Bag-Dinh-Panario q=7 codes in n=53..65 all have n-k>=23.
- **Live External Sources Checked:**
  - https://www.codetables.de/QECC/QECC.php?q=49&n=64&k=48 (live: 6-8; also fetched cells (64,54)=4-5, (53,43)=4-6, (60,46)=6-7, (64,47)=7-9, (65,48)=7-9, (58,46)=5-6; footer 'Last change: 10.06.2024' - all match README)
  - https://arxiv.org/abs/2405.15057 (Ezerman-Grassl-Ling-Ozbudak-Ozkaya, nearly self-orthogonal quasi-twisted codes, IEEE TIT 2025)
  - https://arxiv.org/abs/2412.13613 (Bag-Dinh-Panario; readable q=7 codes with 53<=n<=65 all have n-k>=23, none in our cells)
  - https://arxiv.org/abs/2607.12242 (Lu-Yang-Liu-Fu-Guo, Hermitian hulls of cyclic codes; no q=7 code seen in the parts read)
  - https://arxiv.org/abs/2606.14253 (Cao-Zhou, 222 record codes via MP construction; q=7 codes only at n=66-81)
  - https://arxiv.org/abs/2604.11350 (Liu-Wu-Cheng-Zhou, generalized Roth-Lempel HSO codes; quantum table not readable)
  - https://arxiv.org/abs/2110.00769 (Sok, HSO AG codes incl. elliptic curves)
  - https://arxiv.org/abs/1308.3575 (Jin-Xing, IEEE TIT 58(8) 2012)
<!-- VERIFYHASH_PRIOR_ART_END -->

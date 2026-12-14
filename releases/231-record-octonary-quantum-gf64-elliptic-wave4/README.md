# New Record Octonary Quantum Stabilizer Codes over $\mathbb{F}_{64}$ from the Maximal Elliptic Curve $y^2 + y = x^3$ — Wave 4

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25182160.svg)](https://doi.org/10.5281/zenodo.25182160)

This release presents **47 explicit pure Hermitian self-orthogonal (HSO) elliptic algebraic-geometry (AG) linear codes** $[n, r]_{64}$ ($68 \le n \le 81$, $r \in \{5, 6, 7, 8, 9\}$) over $\mathbb{F}_{64}$, yielding **47 pure octonary quantum stabilizer codes** $[[n, n - 2r, d]]_8$ via the Ashikhmin–Knill (2001) / Ketkar–Klappenecker–Kumar–Sarvepalli (2006) Hermitian construction, together with **35 single-step propagation corollaries** (Ketkar et al. 2006, Lemma 69).

In total, this release strictly improves **82 open lower bounds** in Markus Grassl's live quantum code tables (`codetables.de`, $q = 8$ / `q=64`, audited `2026-12-14T07:39:47Z`, table footer `Last change: 23.05.2024`), including **37 permanent exact upper-bound closures** (`LB == UB`):
- **Headline `+3` Exact Upper-Bound Closure:** **`[[81, 63, 9]]_8`** (`[81, 9]_{64}` over all 81 rational points of $E(\mathbb{F}_{64})$ with divisor $G = 3 D_2 + D_3$), raising the live `codetables.de` lower bound from `6` directly to the exact upper bound `9` (`6–9 -> 9`).
- **9 Consecutive `+2` Exact Upper-Bound Closures (`r = 8, d = 8`):** **`[[72, 56, 8]]_8`** through **`[[79, 63, 8]]_8`** plus **`[[81, 65, 8]]_8`** (9 exact closures `6–8 -> 8`), alongside `+2` improvements **`[[70, 54, 8]]_8`** and **`[[71, 55, 8]]_8`** (`6–9 -> 8`) and `+1` improvements **`[[68, 52, 8]]_8`** and **`[[69, 53, 8]]_8`** (`7–9 -> 8`).
- **27 Additional `+1` Exact Upper-Bound Closures (`r = 5, 6, 7`):**
  - `r = 7, d = 7`: **`[[71, 57, 7]]_8`** through **`[[78, 64, 7]]_8`** plus **`[[81, 67, 7]]_8`** (9 exact closures `6–7 -> 7`), plus `[[68, 54, 7]]_8`–`[[70, 56, 7]]_8` (`6–8 -> 7`).
  - `r = 6, d = 6`: **`[[70, 58, 6]]_8`** through **`[[77, 65, 6]]_8`** plus **`[[81, 69, 6]]_8`** (9 exact closures `5–6 -> 6`), plus `[[68, 56, 6]]_8` and `[[69, 57, 6]]_8` (`5–7 -> 6`).
  - `r = 5, d = 5`: **`[[69, 59, 5]]_8`** through **`[[76, 66, 5]]_8`** plus **`[[81, 71, 5]]_8`** (9 exact closures `4–5 -> 5`), plus `[[68, 58, 5]]_8` (`4–6 -> 5`).

All 82 improved parameter cells are strictly disjoint from VerifyHash prior octonary releases (`#181`, `#192`, `#195`) and strictly beat the full Ketkar et al. (2006, Lemma 69) propagation closures (lengthening, subcode, and pure shortening) of:
- **Sok (`arXiv:2110.00769`, Construction 2 / Theorem 17):** elliptic-curve HSO codes of affine length $n = q^2 + 2q = 80$ with $G = r P_\infty$ ($1 \le r \le 8$, giving `[[80, 80 - 2r, r]]_8` for $r \le 8$); every parameter in Sok's full closure (including `[[80, 64, 8]]_8`, `[[79, 65, 7]]_8`, `[[78, 66, 6]]_8`, `[[77, 67, 5]]_8`, and their descendants) is explicitly excluded from this release, while full-length $n = 81$ (including `[[81, 63, 9]]_8` at $r = 9 = q + 1$) and all sub-lengths $68 \le n \le 79$ outside that closure are strictly beyond Construction 2 of Sok (2021).
- **Ezerman–Grassl–Ling–Özbudak–Özkaya (`arXiv:2405.15057`, Table VIII, 65 quoct codes over $\mathbb{F}_{64}$)** and **Bag–Dinh–Panario (`arXiv:2412.13613`)**.
- **Jin–Xing (2012, IEEE TIT 58(8)):** elliptic-curve Hermitian AG codes over $\mathbb{F}_q$-rational supports ($n \le q + \lfloor 2\sqrt{q} \rfloor - 5 = 8$ for $q = 8$).

---

## 1. Finite Field, Maximal Elliptic Curve, and Algebraic Structure

- **Field:** $\mathbb{F}_{64} = \mathbb{F}_2[\alpha] / (\alpha^6 + \alpha + 1)$. Integer $a = \sum_{b=0}^{5} a_b 2^b \in \{0, 1, \dots, 63\}$ encodes $\sum_{b=0}^5 a_b \alpha^b$ ($a_b \in \mathbb{F}_2$).
- **Hermitian Conjugation & Inner Product:** Frobenius involution $\bar{a} = a^8$, norm $N(a) = a \bar{a} = a^9 \in \mathbb{F}_8$ (where $\mathbb{F}_8 = \{a \in \mathbb{F}_{64} : a^8 = a\}$), and Hermitian inner product $\langle u, v \rangle_H = \sum_{j=1}^n u_j \overline{v_j}$.
- **Maximal Supersingular Elliptic Curve:**
  $$E : y^2 + y = x^3 \quad \text{over } \mathbb{F}_{64}$$
  Since $m = 6 \equiv 2 \pmod 4$, $E$ achieves the Hasse–Weil upper bound
  $$|E(\mathbb{F}_{64})| = 64 + 1 + 2 \cdot 8 = 81$$
  consisting of $80$ affine points plus the point at infinity $P_\infty$.
- **Disjoint Effective Divisors of Degree $r \in \{5, 6, 7, 8, 9\}$:**
  - For affine lengths $68 \le n \le 79$ ($r \in \{5, 6, 7, 8\}$), the support $D_S = \sum_{j=1}^n P_j$ consists of $n$ distinct affine points of $E(\mathbb{F}_{64})$, and $G = r P_\infty$ has canonical Riemann–Roch basis $\mathcal{L}(r P_\infty) = \mathrm{span}\{1, x, y, x^2, xy, \dots\}$ of dimension $r$.
  - For full length $n = 81$ (evaluating at all $81$ rational points of $E(\mathbb{F}_{64})$, including $P_\infty$), let:
    - $D_2 = (x - x_0)_0$ with $x_0 = 6$ ($\alpha^2 + \alpha$): $\mathrm{Tr}_{\mathbb{F}_{64}/\mathbb{F}_2}(x_0^3) = 1$, so $y^2 + y = x_0^3$ has no roots in $\mathbb{F}_{64}$ and $D_2$ is an effective $\mathbb{F}_{64}$-rational divisor of degree $2$ disjoint from $E(\mathbb{F}_{64})$;
    - $D_3 = (y - c_0)_0$ with $c_0 = 2$ ($\alpha$): $x^3 + (c_0^2 + c_0)$ is irreducible over $\mathbb{F}_{64}$, so $D_3$ is an effective $\mathbb{F}_{64}$-rational divisor of degree $3$ disjoint from $E(\mathbb{F}_{64})$.
    - Then $G = D_2 + D_3$ ($r = 5$), $G = 3 D_2$ ($r = 6$), $G = 2 D_2 + D_3$ ($r = 7$), $G = 4 D_2$ ($r = 8$), and $G = 3 D_2 + D_3$ ($r = 9$) each have $\deg(G) = r$, $\mathrm{supp}(G) \cap E(\mathbb{F}_{64}) = \emptyset$, and explicit rational basis $\mathcal{L}(G)$ regular at all $81$ points.
- **Scaled Elliptic Evaluation Code & Dual-Distance Theorem:**
  With explicit scaling vector $\mathbf{v} = (v_1, \dots, v_n) \in (\mathbb{F}_{64}^*)^n$ whose norms $w_j = v_j^9 \in \mathbb{F}_8^*$ satisfy the $\mathbb{F}_8$-linear Hermitian Gram equations $\sum_{j=1}^n w_j f_a(P_j) \overline{f_b(P_j)} = 0$ ($1 \le a, b \le r$), the generator matrix $G_{a,j} = v_j f_a(P_j)$ satisfies $G G^\dagger = 0$ and $\mathrm{rank}(G) = r$.
  - For $n = 81, r = 9$ ($G = 3 D_2 + D_3$), the $81$ Hermitian Gram equations over $\mathbb{F}_8$ have rank $80$, yielding a **unique** 1-dimensional kernel spanned by a nowhere-zero vector $\mathbf{w} \in (\mathbb{F}_8^*)^{81}$ and producing **`[[81, 63, 9]]_8`** (whose scaling vector $\mathbf{v}$ simultaneously yields the nested sub-divisor codes `[[81, 71, 5]]_8`, `[[81, 69, 6]]_8`, and `[[81, 67, 7]]_8`).
  - Because $E$ has genus $g = 1$ and $\deg(G) = r$, the Riemann–Roch theorem implies $d(C^{\perp_H}) = d(C^{\perp_E}) = d(C_\Omega(D_S, G)) \ge \deg(G) - (2g - 2) = r$.
  - Independently of algebraic geometry, all **59,674,864,833** unreduced $\binom{n}{d-1}$ column subsets across all 47 raw matrices are exhaustively certified linearly independent in C++20, and each code is accompanied by an explicit pure weight-$d$ dual codeword $v^* \in C^{\perp_H} \setminus C$, establishing exact $d(C^{\perp_H}) = d$ and purity.

---

## 2. Explicit Pure Hermitian Self-Orthogonal Codes ($q = 8$, $\mathbb{F}_{64}$)

| Quantum Code | Classical HSO $[n, r]_{64}$ | Divisor $G$ on $E: y^2 + y = x^3$ | Prior `codetables.de` (`q=64`) | New $d$ | Gain | Unreduced $\binom{n}{d-1}$ Subsets | Matrix File |
| :--- | :--- | :--- | :--- | :---: | :---: | ---: | :--- |
| **`[[68, 58, 5]]_8`** | `[68, 5]_64` | `5*P_inf` | [`4–6`](https://www.codetables.de/QECC/QECC.php?q=64&n=68&k=58) | **5** | **+1** | 814,385 | [`codes/gf64_elliptic_68_58_d5.txt`](codes/gf64_elliptic_68_58_d5.txt) |
| **`[[69, 59, 5]]_8`** | `[69, 5]_64` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=64&n=69&k=59) | **5** (**UB**) | **+1** | 864,501 | [`codes/gf64_elliptic_69_59_d5.txt`](codes/gf64_elliptic_69_59_d5.txt) |
| **`[[70, 60, 5]]_8`** | `[70, 5]_64` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=64&n=70&k=60) | **5** (**UB**) | **+1** | 916,895 | [`codes/gf64_elliptic_70_60_d5.txt`](codes/gf64_elliptic_70_60_d5.txt) |
| **`[[71, 61, 5]]_8`** | `[71, 5]_64` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=64&n=71&k=61) | **5** (**UB**) | **+1** | 971,635 | [`codes/gf64_elliptic_71_61_d5.txt`](codes/gf64_elliptic_71_61_d5.txt) |
| **`[[72, 62, 5]]_8`** | `[72, 5]_64` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=64&n=72&k=62) | **5** (**UB**) | **+1** | 1,028,790 | [`codes/gf64_elliptic_72_62_d5.txt`](codes/gf64_elliptic_72_62_d5.txt) |
| **`[[73, 63, 5]]_8`** | `[73, 5]_64` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=64&n=73&k=63) | **5** (**UB**) | **+1** | 1,088,430 | [`codes/gf64_elliptic_73_63_d5.txt`](codes/gf64_elliptic_73_63_d5.txt) |
| **`[[74, 64, 5]]_8`** | `[74, 5]_64` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=64&n=74&k=64) | **5** (**UB**) | **+1** | 1,150,626 | [`codes/gf64_elliptic_74_64_d5.txt`](codes/gf64_elliptic_74_64_d5.txt) |
| **`[[75, 65, 5]]_8`** | `[75, 5]_64` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=64&n=75&k=65) | **5** (**UB**) | **+1** | 1,215,450 | [`codes/gf64_elliptic_75_65_d5.txt`](codes/gf64_elliptic_75_65_d5.txt) |
| **`[[76, 66, 5]]_8`** | `[76, 5]_64` | `5*P_inf` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=64&n=76&k=66) | **5** (**UB**) | **+1** | 1,282,975 | [`codes/gf64_elliptic_76_66_d5.txt`](codes/gf64_elliptic_76_66_d5.txt) |
| **`[[81, 71, 5]]_8`** | `[81, 5]_64` | `D2+D3` | [`4–5`](https://www.codetables.de/QECC/QECC.php?q=64&n=81&k=71) | **5** (**UB**) | **+1** | 1,663,740 | [`codes/gf64_elliptic_81_71_d5.txt`](codes/gf64_elliptic_81_71_d5.txt) |
| **`[[68, 56, 6]]_8`** | `[68, 6]_64` | `6*P_inf` | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=68&k=56) | **6** | **+1** | 10,424,128 | [`codes/gf64_elliptic_68_56_d6.txt`](codes/gf64_elliptic_68_56_d6.txt) |
| **`[[69, 57, 6]]_8`** | `[69, 6]_64` | `6*P_inf` | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=69&k=57) | **6** | **+1** | 11,238,513 | [`codes/gf64_elliptic_69_57_d6.txt`](codes/gf64_elliptic_69_57_d6.txt) |
| **`[[70, 58, 6]]_8`** | `[70, 6]_64` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=64&n=70&k=58) | **6** (**UB**) | **+1** | 12,103,014 | [`codes/gf64_elliptic_70_58_d6.txt`](codes/gf64_elliptic_70_58_d6.txt) |
| **`[[71, 59, 6]]_8`** | `[71, 6]_64` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=64&n=71&k=59) | **6** (**UB**) | **+1** | 13,019,909 | [`codes/gf64_elliptic_71_59_d6.txt`](codes/gf64_elliptic_71_59_d6.txt) |
| **`[[72, 60, 6]]_8`** | `[72, 6]_64` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=64&n=72&k=60) | **6** (**UB**) | **+1** | 13,991,544 | [`codes/gf64_elliptic_72_60_d6.txt`](codes/gf64_elliptic_72_60_d6.txt) |
| **`[[73, 61, 6]]_8`** | `[73, 6]_64` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=64&n=73&k=61) | **6** (**UB**) | **+1** | 15,020,334 | [`codes/gf64_elliptic_73_61_d6.txt`](codes/gf64_elliptic_73_61_d6.txt) |
| **`[[74, 62, 6]]_8`** | `[74, 6]_64` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=64&n=74&k=62) | **6** (**UB**) | **+1** | 16,108,764 | [`codes/gf64_elliptic_74_62_d6.txt`](codes/gf64_elliptic_74_62_d6.txt) |
| **`[[75, 63, 6]]_8`** | `[75, 6]_64` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=64&n=75&k=63) | **6** (**UB**) | **+1** | 17,259,390 | [`codes/gf64_elliptic_75_63_d6.txt`](codes/gf64_elliptic_75_63_d6.txt) |
| **`[[76, 64, 6]]_8`** | `[76, 6]_64` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=64&n=76&k=64) | **6** (**UB**) | **+1** | 18,474,840 | [`codes/gf64_elliptic_76_64_d6.txt`](codes/gf64_elliptic_76_64_d6.txt) |
| **`[[77, 65, 6]]_8`** | `[77, 6]_64` | `6*P_inf` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=64&n=77&k=65) | **6** (**UB**) | **+1** | 19,757,815 | [`codes/gf64_elliptic_77_65_d6.txt`](codes/gf64_elliptic_77_65_d6.txt) |
| **`[[81, 69, 6]]_8`** | `[81, 6]_64` | `3*D2` | [`5–6`](https://www.codetables.de/QECC/QECC.php?q=64&n=81&k=69) | **6** (**UB**) | **+1** | 25,621,596 | [`codes/gf64_elliptic_81_69_d6.txt`](codes/gf64_elliptic_81_69_d6.txt) |
| **`[[68, 54, 7]]_8`** | `[68, 7]_64` | `7*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=68&k=54) | **7** | **+1** | 109,453,344 | [`codes/gf64_elliptic_68_54_d7.txt`](codes/gf64_elliptic_68_54_d7.txt) |
| **`[[69, 55, 7]]_8`** | `[69, 7]_64` | `7*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=69&k=55) | **7** | **+1** | 119,877,472 | [`codes/gf64_elliptic_69_55_d7.txt`](codes/gf64_elliptic_69_55_d7.txt) |
| **`[[70, 56, 7]]_8`** | `[70, 7]_64` | `7*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=70&k=56) | **7** | **+1** | 131,115,985 | [`codes/gf64_elliptic_70_56_d7.txt`](codes/gf64_elliptic_70_56_d7.txt) |
| **`[[71, 57, 7]]_8`** | `[71, 7]_64` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=71&k=57) | **7** (**UB**) | **+1** | 143,218,999 | [`codes/gf64_elliptic_71_57_d7.txt`](codes/gf64_elliptic_71_57_d7.txt) |
| **`[[72, 58, 7]]_8`** | `[72, 7]_64` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=72&k=58) | **7** (**UB**) | **+1** | 156,238,908 | [`codes/gf64_elliptic_72_58_d7.txt`](codes/gf64_elliptic_72_58_d7.txt) |
| **`[[73, 59, 7]]_8`** | `[73, 7]_64` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=73&k=59) | **7** (**UB**) | **+1** | 170,230,452 | [`codes/gf64_elliptic_73_59_d7.txt`](codes/gf64_elliptic_73_59_d7.txt) |
| **`[[74, 60, 7]]_8`** | `[74, 7]_64` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=74&k=60) | **7** (**UB**) | **+1** | 185,250,786 | [`codes/gf64_elliptic_74_60_d7.txt`](codes/gf64_elliptic_74_60_d7.txt) |
| **`[[75, 61, 7]]_8`** | `[75, 7]_64` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=75&k=61) | **7** (**UB**) | **+1** | 201,359,550 | [`codes/gf64_elliptic_75_61_d7.txt`](codes/gf64_elliptic_75_61_d7.txt) |
| **`[[76, 62, 7]]_8`** | `[76, 7]_64` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=76&k=62) | **7** (**UB**) | **+1** | 218,618,940 | [`codes/gf64_elliptic_76_62_d7.txt`](codes/gf64_elliptic_76_62_d7.txt) |
| **`[[77, 63, 7]]_8`** | `[77, 7]_64` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=77&k=63) | **7** (**UB**) | **+1** | 237,093,780 | [`codes/gf64_elliptic_77_63_d7.txt`](codes/gf64_elliptic_77_63_d7.txt) |
| **`[[78, 64, 7]]_8`** | `[78, 7]_64` | `7*P_inf` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=78&k=64) | **7** (**UB**) | **+1** | 256,851,595 | [`codes/gf64_elliptic_78_64_d7.txt`](codes/gf64_elliptic_78_64_d7.txt) |
| **`[[81, 67, 7]]_8`** | `[81, 7]_64` | `2*D2+D3` | [`6–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=81&k=67) | **7** (**UB**) | **+1** | 324,540,216 | [`codes/gf64_elliptic_81_67_d7.txt`](codes/gf64_elliptic_81_67_d7.txt) |
| **`[[68, 52, 8]]_8`** | `[68, 8]_64` | `8*P_inf` | [`7–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=68&k=52) | **8** | **+1** | 969,443,904 | [`codes/gf64_elliptic_68_52_d8.txt`](codes/gf64_elliptic_68_52_d8.txt) |
| **`[[69, 53, 8]]_8`** | `[69, 8]_64` | `8*P_inf` | [`7–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=69&k=53) | **8** | **+1** | 1,078,897,248 | [`codes/gf64_elliptic_69_53_d8.txt`](codes/gf64_elliptic_69_53_d8.txt) |
| **`[[70, 54, 8]]_8`** | `[70, 8]_64` | `8*P_inf` | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=70&k=54) | **8** | **+2** | 1,198,774,720 | [`codes/gf64_elliptic_70_54_d8.txt`](codes/gf64_elliptic_70_54_d8.txt) |
| **`[[71, 55, 8]]_8`** | `[71, 8]_64` | `8*P_inf` | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=71&k=55) | **8** | **+2** | 1,329,890,705 | [`codes/gf64_elliptic_71_55_d8.txt`](codes/gf64_elliptic_71_55_d8.txt) |
| **`[[72, 56, 8]]_8`** | `[72, 8]_64` | `8*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=72&k=56) | **8** (**UB**) | **+2** | 1,473,109,704 | [`codes/gf64_elliptic_72_56_d8.txt`](codes/gf64_elliptic_72_56_d8.txt) |
| **`[[73, 57, 8]]_8`** | `[73, 8]_64` | `8*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=73&k=57) | **8** (**UB**) | **+2** | 1,629,348,612 | [`codes/gf64_elliptic_73_57_d8.txt`](codes/gf64_elliptic_73_57_d8.txt) |
| **`[[74, 58, 8]]_8`** | `[74, 8]_64` | `8*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=74&k=58) | **8** (**UB**) | **+2** | 1,799,579,064 | [`codes/gf64_elliptic_74_58_d8.txt`](codes/gf64_elliptic_74_58_d8.txt) |
| **`[[75, 59, 8]]_8`** | `[75, 8]_64` | `8*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=75&k=59) | **8** (**UB**) | **+2** | 1,984,829,850 | [`codes/gf64_elliptic_75_59_d8.txt`](codes/gf64_elliptic_75_59_d8.txt) |
| **`[[76, 60, 8]]_8`** | `[76, 8]_64` | `8*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=76&k=60) | **8** (**UB**) | **+2** | 2,186,189,400 | [`codes/gf64_elliptic_76_60_d8.txt`](codes/gf64_elliptic_76_60_d8.txt) |
| **`[[77, 61, 8]]_8`** | `[77, 8]_64` | `8*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=77&k=61) | **8** (**UB**) | **+2** | 2,404,808,340 | [`codes/gf64_elliptic_77_61_d8.txt`](codes/gf64_elliptic_77_61_d8.txt) |
| **`[[78, 62, 8]]_8`** | `[78, 8]_64` | `8*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=78&k=62) | **8** (**UB**) | **+2** | 2,641,902,120 | [`codes/gf64_elliptic_78_62_d8.txt`](codes/gf64_elliptic_78_62_d8.txt) |
| **`[[79, 63, 8]]_8`** | `[79, 8]_64` | `8*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=79&k=63) | **8** (**UB**) | **+2** | 2,898,753,715 | [`codes/gf64_elliptic_79_63_d8.txt`](codes/gf64_elliptic_79_63_d8.txt) |
| **`[[81, 65, 8]]_8`** | `[81, 8]_64` | `4*D2` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=81&k=65) | **8** (**UB**) | **+2** | 3,477,216,600 | [`codes/gf64_elliptic_81_65_d8.txt`](codes/gf64_elliptic_81_65_d8.txt) |
| **`[[81, 63, 9]]_8`** | `[81, 9]_64` | `3*D2+D3` | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=81&k=63) | **9** (**UB**) | **+3** | 32,164,253,550 | [`codes/gf64_elliptic_81_63_d9.txt`](codes/gf64_elliptic_81_63_d9.txt) |

> **Note on Upper-Bound Closures:** All 37 entries marked **UB** close their respective `codetables.de` intervals to exact equality (`LB == UB`), establishing optimal pure octonary quantum stabilizer codes at these parameters.

---

## 3. Single-Step Propagation Corollaries

By the nonbinary stabilizer lengthening ($[[n, k, d]]_q \to [[n + 1, k, \ge d]]_q$, $k \ge 1$) and subcode ($[[n, k, d]]_q \to [[n, k - 1, \ge d]]_q$, $k \ge 1$) rules (Rains 1999; Ketkar et al. 2006, Lemma 69; in general not necessarily pure), the 47 explicit codes above yield **35 additional single-step improvements** strictly disjoint from the 47 explicit codes above, Releases `#181`/`#192`/`#195`, and the full Ketkar closures of Sok (`arXiv:2110.00769`), `arXiv:2405.15057`, and `arXiv:2412.13613`:

| Corollary Code | Parent Code | Rule | Prior `codetables.de` (`q=64`) | Gain |
| :--- | :--- | :--- | :--- | :---: |
| **`[[69, 52, >=8]]_8`** | `[[68, 52, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`7–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=69&k=52) | **+1** |
| **`[[69, 54, >=7]]_8`** | `[[68, 54, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=69&k=54) | **+1** |
| **`[[69, 56, >=6]]_8`** | `[[68, 56, 6]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=69&k=56) | **+1** |
| **`[[70, 53, >=8]]_8`** | `[[69, 53, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`7–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=70&k=53) | **+1** |
| **`[[70, 55, >=7]]_8`** | `[[69, 55, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=70&k=55) | **+1** |
| **`[[70, 57, >=6]]_8`** | `[[69, 57, 6]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=70&k=57) | **+1** |
| **`[[71, 54, >=8]]_8`** | `[[70, 54, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=71&k=54) | **+2** |
| **`[[71, 56, >=7]]_8`** | `[[70, 56, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=71&k=56) | **+1** |
| **`[[71, 58, >=6]]_8`** | `[[70, 58, 6]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=71&k=58) | **+1** |
| **`[[72, 55, >=8]]_8`** | `[[71, 55, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=72&k=55) | **+2** |
| **`[[72, 57, >=7]]_8`** | `[[71, 57, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=72&k=57) | **+1** |
| **`[[72, 59, >=6]]_8`** | `[[71, 59, 6]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=72&k=59) | **+1** |
| **`[[73, 56, >=8]]_8`** | `[[72, 56, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=73&k=56) | **+2** |
| **`[[73, 58, >=7]]_8`** | `[[72, 58, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=73&k=58) | **+1** |
| **`[[73, 60, >=6]]_8`** | `[[72, 60, 6]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=73&k=60) | **+1** |
| **`[[74, 57, >=8]]_8`** | `[[73, 57, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`7–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=74&k=57) | **+1** |
| **`[[74, 59, >=7]]_8`** | `[[73, 59, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=74&k=59) | **+1** |
| **`[[74, 61, >=6]]_8`** | `[[73, 61, 6]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=74&k=61) | **+1** |
| **`[[75, 58, >=8]]_8`** | `[[74, 58, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=75&k=58) | **+2** |
| **`[[75, 60, >=7]]_8`** | `[[74, 60, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=75&k=60) | **+1** |
| **`[[75, 62, >=6]]_8`** | `[[74, 62, 6]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=75&k=62) | **+1** |
| **`[[76, 59, >=8]]_8`** | `[[75, 59, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=76&k=59) | **+2** |
| **`[[76, 61, >=7]]_8`** | `[[75, 61, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=76&k=61) | **+1** |
| **`[[76, 63, >=6]]_8`** | `[[75, 63, 6]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=76&k=63) | **+1** |
| **`[[77, 60, >=8]]_8`** | `[[76, 60, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=77&k=60) | **+2** |
| **`[[77, 62, >=7]]_8`** | `[[76, 62, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=77&k=62) | **+1** |
| **`[[77, 64, >=6]]_8`** | `[[76, 64, 6]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=77&k=64) | **+1** |
| **`[[78, 61, >=8]]_8`** | `[[77, 61, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=78&k=61) | **+2** |
| **`[[78, 63, >=7]]_8`** | `[[77, 63, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=78&k=63) | **+1** |
| **`[[79, 62, >=8]]_8`** | `[[78, 62, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=79&k=62) | **+2** |
| **`[[81, 62, >=9]]_8`** | `[[81, 63, 9]]_8` | Subcode (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=81&k=62) | **+3** |
| **`[[82, 63, >=9]]_8`** | `[[81, 63, 9]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=82&k=63) | **+3** |
| **`[[82, 65, >=8]]_8`** | `[[81, 65, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=82&k=65) | **+2** |
| **`[[82, 67, >=7]]_8`** | `[[81, 67, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=82&k=67) | **+1** |
| **`[[82, 69, >=6]]_8`** | `[[81, 69, 6]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=64&n=82&k=69) | **+1** |

---

## 4. Independent Verification

Three independent zero-dependency verification paths are included:

1. **Pure-Python Algebraic & Witness Verifier (`verify_gf64_elliptic_wave4.py`, `< 2s`):**
   Checks `SHA256SUMS`, independently enumerates all 81 points of $E: y^2 + y = x^3$ over $\mathbb{F}_{64}$, verifies disjointness of $D_2$ and $D_3$, reconstructs every matrix directly from the Riemann–Roch basis $G_{a,j} = v_j f_a(P_j)$ (algebraically certifying $d(C^{\perp_H}) \ge r$), verifies exact rank $r$ and $G G^\dagger = 0$, verifies every explicit pure weight-$d$ dual codeword $v^* \in C^{\perp_H} \setminus C$, and runs a fail-closed single-entry mutation control on every matrix:
   ```bash
   sha256sum -c SHA256SUMS
   python3 verify_gf64_elliptic_wave4.py
   ```
2. **Unreduced Exhaustive C++20 Combinatorial Verifier (`verify_exact.cpp`):**
   Independently loads all 47 raw matrices from `codes/*.txt` with zero algebraic-geometry assumptions and exhaustively verifies linear independence of all **59,674,864,833** column subsets $\binom{n}{d-1}$, exact rank, $G G^\dagger = 0$, and fail-closed HSO + linear-dependence mutation controls (supports `--threads N`, `--r R`, and `--shard I/M` for parallel or sharded runs):
   ```bash
   g++ -O3 -std=c++20 -pthread verify_exact.cpp -o verify_exact && ./verify_exact
   ```
3. **Magma Verification Script (`verify_magma.m`):**
   Reconstructs all 47 codes over `ext<GF(2) | x^6 + x + 1>` and asserts exact rank $r$, $G G^\dagger = 0$, and `MinimumDistance(Dual(C)) eq d`.

---

## 5. References

- A. Ashikhmin and E. Knill, *Nonbinary quantum stabilizer codes*, IEEE Trans. Inform. Theory **47**(7) (2001), 3065–3072.
- E. M. Rains, *Nonbinary quantum codes*, IEEE Trans. Inform. Theory **45**(6) (1999), 1827–1832.
- A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary stabilizer codes over finite fields*, IEEE Trans. Inform. Theory **52**(11) (2006), 4892–4914 (Corollary 19, Lemma 69).
- L. Jin and C. Xing, *Euclidean and Hermitian self-orthogonal algebraic geometry codes and their application to quantum codes*, IEEE Trans. Inform. Theory **58**(8) (2012), 5484–5489 (`arXiv:1308.3575`).
- L. Sok, *New families of quantum stabilizer codes from Hermitian self-orthogonal algebraic geometry codes*, `arXiv:2110.00769` (2021).
- M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of nearly self-orthogonal quasi-twisted codes and related quantum codes*, IEEE Trans. Inform. Theory **71** (2025), 499–518 (`arXiv:2405.15057`, Table VIII).
- T. Bag, H. Q. Dinh, and D. Panario, *New nonbinary quantum codes from quasi-twisted codes with scalar and matrix twists*, `arXiv:2412.13613` (2024/2025).
- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, `https://www.codetables.de/QECC/` ($q = 8$ / `q=64`, footer `Last change: 23.05.2024`, audited `2026-12-14T07:39:47Z`).
- VerifyHash prior octonary quantum code releases (strictly disjoint parameter sets): Releases `#181` (`DOI: 10.5281/zenodo.25167344`), `#192` (`DOI: 10.5281/zenodo.25169007`), and `#195` (`DOI: 10.5281/zenodo.25170759`).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-14T08:00:51Z`
- **Strongest Prior Published Record Checked:** The closest prior result is L. Sok, arXiv:2110.00769 (2021), https://arxiv.org/abs/2110.00769. It gives elliptic-curve HSO codes on the 80 affine points of E: y^2+y=x^3 over GF(64), including the Magma-found [80,8,72]_64, which yields [[80,64,8]]_8. The README explicitly cites and excludes that family and its Ketkar closure. codetables.de q=64 (footer 10.06.2024) gives the live lower bounds: [[81,63]] 6–9, [[76,60]] 6–8, [[69,59]] 4–5. These match the README's prior_lo/prior_hi values. No searched paper (eprint, arXiv 2021–2026, IEEE TIT-indexed work) reports [[81,63,9]]_8 or any of the 82 claimed cells at an equal or higher distance.
- **Live External Sources Checked:**
  - https://arxiv.org/abs/2110.00769 (L. Sok, New families of quantum stabilizer codes from HSO AG codes; elliptic [80,8,72]_64 HSO -> [[80,64,8]]_8)
  - https://arxiv.org/abs/2105.00513 (L. Sok, Explicit constructions of optimal linear codes with Hermitian hulls; elliptic/hyperelliptic Hermitian-hull codes, EAQECC [[80,8,71;70]]_8)
  - https://arxiv.org/abs/2501.16343 (Wang-Luo, Self-orthogonal and self-dual codes from maximal curves; only q=8 quantum example [[176,148,>=8]]_8)
  - https://arxiv.org/abs/2506.00994 (Wang-Luo, Generic construction on self-orthogonal AG codes; no elliptic GF(64) HSO codes)
  - https://arxiv.org/abs/1308.3575 (Jin-Xing, Euclidean and Hermitian self-orthogonal AG codes)
  - https://arxiv.org/abs/1311.2705 (L. Jin, Quantum stabilizer codes from maximal curves)
  - https://arxiv.org/abs/2012.11998 (Galindo-Hernando, generalized Hermitian construction)
  - https://arxiv.org/abs/2512.17128 (L. Sok 2025, Hermitian hulls of one-point generalized rational AG codes)
<!-- VERIFYHASH_PRIOR_ART_END -->

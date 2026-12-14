# New Record Septenary ($\mathbb{F}_{49}$) and Octonary ($\mathbb{F}_{64}$) Quantum Stabilizer Codes from Maximal Genus-2 Algebraic Curves

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25189861.svg)](https://doi.org/10.5281/zenodo.25189861)

This release presents **42 explicit pure Hermitian self-orthogonal (HSO) genus-2 algebraic-geometry (AG) linear codes** strictly beyond the genus-1 elliptic Hasse–Weil ceiling ($n > q^2 + 1 + 2q$)—comprising **13 septenary codes** $[n, r]_{49}$ ($67 \le n \le 78$, $r \in \{8, 9\}$) over $\mathbb{F}_{49}$ and **29 octonary codes** $[n, r]_{64}$ ($84 \le n \le 97$, $r \in \{8, 9, 10\}$) over $\mathbb{F}_{64}$—together with **29 single-step propagation corollaries** (Ketkar et al. 2006, Lemma 69).

In total, this release strictly improves **71 open lower bounds** in Markus Grassl's live quantum code tables (`codetables.de`, $q = 7$ / `q=49` and $q = 8$ / `q=64`, audited `2026-12-14T10:44:19Z`, table footer `Last change: 23.05.2024`), including **24 improvements of `+2`** (`13` explicit + `11` single-step corollaries):

- **Headline `+2` Full-Length Unique-Kernel Octonary Code ($N = 97$):** **`[[97, 77, 9]]_8`** (`[97, 10]_{64}` over all $97$ rational points of $X_{64} : y^2 + y = x^5 + x^3 + c x$ with disjoint divisor $G = 3 D_2 + D_5$, $\deg G = 11$), raising `codetables.de` from `7–10` to **`9`** (`+2`) and surpassing Ezerman et al. (IEEE TIT 2025, `arXiv:2405.15057`, `[[97, 77, 7]]_8`) by `+2`. Its single-step subcode gives **`[[97, 76, >=9]]_8`** (`7–11 -> 9`, `+2`).
- **14 Explicit Octonary Codes at $r = 9, d = 8$ ($84 \le n \le 97$):** **`[[84, 66, 8]]_8`** through **`[[97, 79, 8]]_8`**, including **12 explicit `+2` improvements** (`6–9 -> 8`) and **2 explicit `+1` improvements** (`7–9 -> 8`), spanning the entire post-elliptic region $84 \le n \le 97$ to the boundary of `codetables.de` (`q=64`).
- **14 Explicit Octonary Codes at $r = 8, d = 7$ ($84 \le n \le 97$):** **`[[84, 68, 7]]_8`** through **`[[97, 81, 7]]_8`**, all 14 improving `codetables.de` from `6–8` to **`7`** (`+1`).
- **Headline Full-Length Unique-Kernel Septenary Code ($N = 78$):** **`[[78, 60, 8]]_7`** (`[78, 9]_{49}` over all $78$ rational points of $X_{49} : y^2 = x^5 + x$ with disjoint divisor $G = 5 D_2$, $\deg G = 10$), raising `codetables.de` from `7–9` to **`8`** (`+1`), with single-step subcode **`[[78, 59, >=8]]_7`** (`7–10 -> 8`, `+1`) and lengthening **`[[79, 60, >=8]]_7`** (`7–10 -> 8`, `+1`).
- **12 Explicit Septenary Codes at $r = 8, d = 7$ ($67 \le n \le 78$):** **`[[67, 51, 7]]_7`** through **`[[78, 62, 7]]_7`**, all 12 improving `codetables.de` from `6–8` to **`7`** (`+1`).

All 71 parameter cells are strictly disjoint from and strictly beat the full Ketkar et al. (2006, Lemma 69) propagation closures (subcode, lengthening, and pure puncturing) of:
- VerifyHash prior septenary and octonary releases: `#180` (`DOI: 10.5281/zenodo.25162018`), `#181` (`DOI: 10.5281/zenodo.25167344`), `#188` (`DOI: 10.5281/zenodo.25168035`), `#192` (`DOI: 10.5281/zenodo.25169007`), `#194` (`DOI: 10.5281/zenodo.25169891`), `#195` (`DOI: 10.5281/zenodo.25170759`), `#227` (elliptic $\mathbb{F}_{49}$, $n \le 64$; note that lengthening `[[64, 50, 7]]_7` covers `n = 65, 66`, which are explicitly excluded here), `#231` (`DOI: 10.5281/zenodo.25182160`, elliptic $\mathbb{F}_{64}$, $n \le 81$; lengthening `[[81, 65, 8]]_8` and `[[81, 67, 7]]_8` covers `n = 82, 83`, which are explicitly excluded here), and `#232` (`DOI: 10.5281/zenodo.25182227`, almost-MDS $r = 5, d = 5$ closures).
- **Ezerman–Grassl–Ling–Özbudak–Özkaya (IEEE TIT 2025, `arXiv:2405.15057`, Table VIII):** 65 octonary and 29 septenary quasi-twisted Construction-X codes (including `[[97, 77, 7]]_8`, which our `[[97, 77, 9]]_8` beats by `+2`).
- **Bag–Dinh–Panario (`arXiv:2412.13613`):** 30 septenary quasi-twisted codes (all $k \le 45$).
- **Sok (`arXiv:2110.00769`):** elliptic, hyperelliptic, Hermitian, and Artin–Schreier residue HSO codes (bounded by $\deg G \le \lfloor (n + 2g - 1)/(q + 1) \rfloor$, giving $d \le 8$ at $n = 80$ for $q = 8$ and $[[91, 81, 4]]_7$ for $q = 7$).
- **Jin–Xing (2012, IEEE TIT 58(8)), Jin (2014, `arXiv:1311.2705`), and Wang–Luo (`arXiv:2501.16343`, `arXiv:2506.00994`):** maximal-curve AG quantum codes at lengths $n \ge 128$ for $q = 8$ (`[[128, 104, 8]]_8`, `[[176, 148, >=8]]_8`).

---

## 1. Universal Maximal-Curve Hermitian Residue Structure (Genus $g = 2$)

Let $X / \mathbb{F}_{q^2}$ be a smooth projective maximal curve of genus $g \ge 1$, attaining the Hasse–Weil bound $N = |X(\mathbb{F}_{q^2})| = q^2 + 1 + 2 g q$. Then the degree of $D_{\mathrm{all}} + K_X$ (where $D_{\mathrm{all}} = \sum_{P \in X(\mathbb{F}_{q^2})} P$) satisfies the exact algebraic identity:
$$N + (2g - 2) = (q^2 + 1 + 2gq) + (2g - 2) = (q + 1)(q + 2g - 1).$$
On any maximal curve over $\mathbb{F}_{q^2}$, the Frobenius endomorphism acts as $-q$ on $\mathrm{Jac}(X)$, so $(q + 1) E \sim 0$ for every $\mathbb{F}_{q^2}$-rational degree-0 divisor $E$. Consequently, for any effective $\mathbb{F}_q$-rational (Frobenius-invariant) divisor $G$ disjoint from $X(\mathbb{F}_{q^2})$ of degree $\deg(G) = q + 2g - 1$ (Riemann–Roch dimension $r = \deg(G) + 1 - g = q + g$):
1. $(q + 1) G \sim D_{\mathrm{all}} + K_X$, so $\Omega(D_{\mathrm{all}} - (q + 1) G)$ is **1-dimensional**, spanned by a Weil differential $\omega$ with simple poles at all $N$ rational points and $\mathbb{F}_q^*$-valued residues $w_P = \mathrm{Res}_P(\omega) \in \mathbb{F}_q^*$.
2. For every $f, h \in \mathcal{L}(G)$, $(f h^q)\,\omega$ is regular away from $D_{\mathrm{all}}$ with at most simple poles on $D_{\mathrm{all}}$, so the Residue Theorem yields $\sum_{P \in X(\mathbb{F}_{q^2})} w_P f(P) h(P)^q = 0$.
3. Choosing $v_P \in \mathbb{F}_{q^2}^*$ with $N_{\mathbb{F}_{q^2}/\mathbb{F}_q}(v_P) = v_P^{q+1} = w_P$ produces an explicit pure Hermitian self-orthogonal $[N, q + g]_{q^2}$ code $C = C_{\mathcal{L}}(D_{\mathrm{all}}, G, \mathbf{v})$ with Goppa dual distance $d(C^{\perp_H}) \ge \deg(G) - (2g - 2) = q + 1$, giving a pure quantum stabilizer code:
$$\big[\big[\, q^2 + 1 + 2gq,\;\; q^2 + 1 + 2(g - 1)q - 2g,\;\; \ge q + 1 \,\big]\big]_q.$$
For $g = 2$, this yields the unique-kernel full-length family $[[q^2 + 1 + 4q, q^2 + 2q - 3, \ge q + 1]]_q$, whose Hermitian Gram matrix over $\mathbb{F}_q$ has exact rank $N - 1$ (exactly $4$ linear syzygies below $r^2 = (q + 2)^2$):

### Curve A — Septenary Maximal Genus-2 Hyperelliptic Curve over $\mathbb{F}_{49}$ ($q = 7$)
- **Field:** $\mathbb{F}_{49} = \mathbb{F}_7[\alpha]/(\alpha^2 + 4)$ (i.e., $\alpha^2 = 3$). Integer $a = a_0 + 7 a_1 \in \{0, \dots, 48\}$ encodes $a_0 + a_1 \alpha$ ($a_0, a_1 \in \mathbb{F}_7$), with conjugation $\bar{a} = a^7$ and norm $N(a) = a^8 \in \mathbb{F}_7$.
- **Curve:** $X_{49} : y^2 = x^5 + x$ (genus $g = 2$, $77$ affine points plus $P_\infty$, attaining $N = 49 + 1 + 4 \cdot 7 = 78$).
- **Disjoint Divisors for $n = 78$:** $D_2 = (x - x_0)_0$ with $x_0 = 10$ ($3 + \alpha$, where $x_0^5 + x_0$ is non-square in $\mathbb{F}_{49}$) and $D_5 = (y - y_0)_0$ with $y_0 = 2$ (where $x^5 + x = 4$ has no roots in $\mathbb{F}_{49}$). At $G = 5 D_2$ ($\deg G = 10, r = 9$), the Hermitian Gram matrix over $\mathbb{F}_7$ has exact rank $77$, yielding a unique nowhere-zero kernel $\mathbf{w} \in (\mathbb{F}_7^*)^{78}$ and **`[[78, 60, 8]]_7`**.
- **Sub-lengths $67 \le n \le 77$ ($r = 8$):** $G = 9 P_\infty$ with basis $\mathcal{L}(9 P_\infty) = \mathrm{span}\{1, x, x^2, y, x^3, xy, x^4, x^2 y\}$ (`gram_rank = 63`); for $n = 78, r = 8$, $G = 2 D_2 + D_5$ (`gram_rank = 63`).

### Curve B — Octonary Maximal Genus-2 Artin–Schreier Curve over $\mathbb{F}_{64}$ ($q = 8$)
- **Field:** $\mathbb{F}_{64} = \mathbb{F}_2[\alpha]/(\alpha^6 + \alpha + 1)$. Integer $a = \sum_{b=0}^{5} a_b 2^b \in \{0, \dots, 63\}$ encodes $\sum_{b=0}^5 a_b \alpha^b$ ($a_b \in \mathbb{F}_2$), with conjugation $\bar{a} = a^8$ and norm $N(a) = a^9 \in \mathbb{F}_8$.
- **Curve:** $X_{64} : y^2 + y = x^5 + x^3 + c x$ with $c = 15$ ($\alpha^3 + \alpha^2 + \alpha + 1$) (genus $g = 2$, $96$ affine points plus $P_\infty$, attaining $N = 64 + 1 + 4 \cdot 8 = 97$).
- **Disjoint Divisors for $n = 97$:** $D_2 = (x - x_0)_0$ with $x_0 = 2$ ($\alpha$, where $\mathrm{Tr}_{\mathbb{F}_{64}/\mathbb{F}_2}(x_0^5 + x_0^3 + c x_0) = 1$) and $D_5 = (y - y_0)_0$ with $y_0 = 2$ (where $x^5 + x^3 + c x = y_0^2 + y_0$ has no roots in $\mathbb{F}_{64}$). At $G = 3 D_2 + D_5$ ($\deg G = 11, r = 10$), the Hermitian Gram matrix over $\mathbb{F}_8$ has exact rank $96$, yielding a unique nowhere-zero kernel $\mathbf{w} \in (\mathbb{F}_8^*)^{97}$ and **`[[97, 77, 9]]_8`** (whose scaling vector $\mathbf{v}$ simultaneously yields the nested sub-divisor code **`[[97, 81, 7]]_8`** at $G = 2 D_2 + D_5$). At $n = 97, r = 9$, $G = 5 D_2$ (`gram_rank = 80`) gives **`[[97, 79, 8]]_8`**.
- **Sub-lengths $84 \le n \le 96$ ($r \in \{8, 9\}$):** $G = 9 P_\infty$ (`r = 8, gram_rank = 63`) and $G = 10 P_\infty$ (`r = 9, gram_rank = 80`).

Independently of algebraic geometry, all **272,267,567,833** unreduced $\binom{n}{d-1}$ column subsets across all 42 raw matrices are exhaustively certified linearly independent in C++20, and every code includes an explicit pure weight-$d$ dual codeword witness $v^* \in C^{\perp_H} \setminus C$, certifying exact $d(C^{\perp_H}) = d$ and purity.

---

## 2. Explicit Pure Genus-2 Septenary Codes ($q = 7$, $\mathbb{F}_{49}$, $X_{49}: y^2 = x^5 + x$)

| Quantum Code | Classical HSO $[n, r]_{49}$ | Divisor $G$ | Prior `codetables.de` (`q=49`) | New $d$ | Gain | Unreduced $\binom{n}{d-1}$ Subsets | Matrix File |
| :--- | :--- | :--- | :--- | :---: | :---: | ---: | :--- |
| **`[[67, 51, 7]]_7`** | `[67, 8]_49` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=67&k=51) | **7** | **+1** | 99,795,696 | [`codes/gf49_g2_67_51_d7.txt`](codes/gf49_g2_67_51_d7.txt) |
| **`[[68, 52, 7]]_7`** | `[68, 8]_49` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=68&k=52) | **7** | **+1** | 109,453,344 | [`codes/gf49_g2_68_52_d7.txt`](codes/gf49_g2_68_52_d7.txt) |
| **`[[69, 53, 7]]_7`** | `[69, 8]_49` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=69&k=53) | **7** | **+1** | 119,877,472 | [`codes/gf49_g2_69_53_d7.txt`](codes/gf49_g2_69_53_d7.txt) |
| **`[[70, 54, 7]]_7`** | `[70, 8]_49` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=70&k=54) | **7** | **+1** | 131,115,985 | [`codes/gf49_g2_70_54_d7.txt`](codes/gf49_g2_70_54_d7.txt) |
| **`[[71, 55, 7]]_7`** | `[71, 8]_49` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=71&k=55) | **7** | **+1** | 143,218,999 | [`codes/gf49_g2_71_55_d7.txt`](codes/gf49_g2_71_55_d7.txt) |
| **`[[72, 56, 7]]_7`** | `[72, 8]_49` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=72&k=56) | **7** | **+1** | 156,238,908 | [`codes/gf49_g2_72_56_d7.txt`](codes/gf49_g2_72_56_d7.txt) |
| **`[[73, 57, 7]]_7`** | `[73, 8]_49` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=73&k=57) | **7** | **+1** | 170,230,452 | [`codes/gf49_g2_73_57_d7.txt`](codes/gf49_g2_73_57_d7.txt) |
| **`[[74, 58, 7]]_7`** | `[74, 8]_49` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=74&k=58) | **7** | **+1** | 185,250,786 | [`codes/gf49_g2_74_58_d7.txt`](codes/gf49_g2_74_58_d7.txt) |
| **`[[75, 59, 7]]_7`** | `[75, 8]_49` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=75&k=59) | **7** | **+1** | 201,359,550 | [`codes/gf49_g2_75_59_d7.txt`](codes/gf49_g2_75_59_d7.txt) |
| **`[[76, 60, 7]]_7`** | `[76, 8]_49` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=76&k=60) | **7** | **+1** | 218,618,940 | [`codes/gf49_g2_76_60_d7.txt`](codes/gf49_g2_76_60_d7.txt) |
| **`[[77, 61, 7]]_7`** | `[77, 8]_49` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=77&k=61) | **7** | **+1** | 237,093,780 | [`codes/gf49_g2_77_61_d7.txt`](codes/gf49_g2_77_61_d7.txt) |
| **`[[78, 62, 7]]_7`** | `[78, 8]_49` | `2*D2+D5` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=49&n=78&k=62) | **7** | **+1** | 256,851,595 | [`codes/gf49_g2_78_62_d7.txt`](codes/gf49_g2_78_62_d7.txt) |
| **`[[78, 60, 8]]_7`** | `[78, 9]_49` | `5*D2` | [`7–9`](https://www.codetables.de/QECC/QECC.php?q=49&n=78&k=60) | **8** | **+1** | 2,641,902,120 | [`codes/gf49_g2_78_60_d8.txt`](codes/gf49_g2_78_60_d8.txt) |

---

## 3. Explicit Pure Genus-2 Octonary Codes ($q = 8$, $\mathbb{F}_{64}$, $X_{64}: y^2 + y = x^5 + x^3 + 15x$)

| Quantum Code | Classical HSO $[n, r]_{64}$ | Divisor $G$ | Prior `codetables.de` (`q=64`) | New $d$ | Gain | Unreduced $\binom{n}{d-1}$ Subsets | Matrix File |
| :--- | :--- | :--- | :--- | :---: | :---: | ---: | :--- |
| **`[[84, 68, 7]]_8`** | `[84, 8]_64` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=84&k=68) | **7** | **+1** | 406,481,544 | [`codes/gf64_g2_84_68_d7.txt`](codes/gf64_g2_84_68_d7.txt) |
| **`[[85, 69, 7]]_8`** | `[85, 8]_64` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=85&k=69) | **7** | **+1** | 437,353,560 | [`codes/gf64_g2_85_69_d7.txt`](codes/gf64_g2_85_69_d7.txt) |
| **`[[86, 70, 7]]_8`** | `[86, 8]_64` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=86&k=70) | **7** | **+1** | 470,155,077 | [`codes/gf64_g2_86_70_d7.txt`](codes/gf64_g2_86_70_d7.txt) |
| **`[[87, 71, 7]]_8`** | `[87, 8]_64` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=87&k=71) | **7** | **+1** | 504,981,379 | [`codes/gf64_g2_87_71_d7.txt`](codes/gf64_g2_87_71_d7.txt) |
| **`[[88, 72, 7]]_8`** | `[88, 8]_64` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=88&k=72) | **7** | **+1** | 541,931,236 | [`codes/gf64_g2_88_72_d7.txt`](codes/gf64_g2_88_72_d7.txt) |
| **`[[89, 73, 7]]_8`** | `[89, 8]_64` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=89&k=73) | **7** | **+1** | 581,106,988 | [`codes/gf64_g2_89_73_d7.txt`](codes/gf64_g2_89_73_d7.txt) |
| **`[[90, 74, 7]]_8`** | `[90, 8]_64` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=90&k=74) | **7** | **+1** | 622,614,630 | [`codes/gf64_g2_90_74_d7.txt`](codes/gf64_g2_90_74_d7.txt) |
| **`[[91, 75, 7]]_8`** | `[91, 8]_64` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=91&k=75) | **7** | **+1** | 666,563,898 | [`codes/gf64_g2_91_75_d7.txt`](codes/gf64_g2_91_75_d7.txt) |
| **`[[92, 76, 7]]_8`** | `[92, 8]_64` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=92&k=76) | **7** | **+1** | 713,068,356 | [`codes/gf64_g2_92_76_d7.txt`](codes/gf64_g2_92_76_d7.txt) |
| **`[[93, 77, 7]]_8`** | `[93, 8]_64` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=93&k=77) | **7** | **+1** | 762,245,484 | [`codes/gf64_g2_93_77_d7.txt`](codes/gf64_g2_93_77_d7.txt) |
| **`[[94, 78, 7]]_8`** | `[94, 8]_64` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=94&k=78) | **7** | **+1** | 814,216,767 | [`codes/gf64_g2_94_78_d7.txt`](codes/gf64_g2_94_78_d7.txt) |
| **`[[95, 79, 7]]_8`** | `[95, 8]_64` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=95&k=79) | **7** | **+1** | 869,107,785 | [`codes/gf64_g2_95_79_d7.txt`](codes/gf64_g2_95_79_d7.txt) |
| **`[[96, 80, 7]]_8`** | `[96, 8]_64` | `9*P_inf` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=96&k=80) | **7** | **+1** | 927,048,304 | [`codes/gf64_g2_96_80_d7.txt`](codes/gf64_g2_96_80_d7.txt) |
| **`[[84, 66, 8]]_8`** | `[84, 9]_64` | `10*P_inf` | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=84&k=66) | **8** | **+2** | 4,529,365,776 | [`codes/gf64_g2_84_66_d8.txt`](codes/gf64_g2_84_66_d8.txt) |
| **`[[85, 67, 8]]_8`** | `[85, 9]_64` | `10*P_inf` | [`7–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=85&k=67) | **8** | **+1** | 4,935,847,320 | [`codes/gf64_g2_85_67_d8.txt`](codes/gf64_g2_85_67_d8.txt) |
| **`[[86, 68, 8]]_8`** | `[86, 9]_64` | `10*P_inf` | [`7–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=86&k=68) | **8** | **+1** | 5,373,200,880 | [`codes/gf64_g2_86_68_d8.txt`](codes/gf64_g2_86_68_d8.txt) |
| **`[[87, 69, 8]]_8`** | `[87, 9]_64` | `10*P_inf` | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=87&k=69) | **8** | **+2** | 5,843,355,957 | [`codes/gf64_g2_87_69_d8.txt`](codes/gf64_g2_87_69_d8.txt) |
| **`[[88, 70, 8]]_8`** | `[88, 9]_64` | `10*P_inf` | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=88&k=70) | **8** | **+2** | 6,348,337,336 | [`codes/gf64_g2_88_70_d8.txt`](codes/gf64_g2_88_70_d8.txt) |
| **`[[89, 71, 8]]_8`** | `[89, 9]_64` | `10*P_inf` | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=89&k=71) | **8** | **+2** | 6,890,268,572 | [`codes/gf64_g2_89_71_d8.txt`](codes/gf64_g2_89_71_d8.txt) |
| **`[[90, 72, 8]]_8`** | `[90, 9]_64` | `10*P_inf` | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=90&k=72) | **8** | **+2** | 7,471,375,560 | [`codes/gf64_g2_90_72_d8.txt`](codes/gf64_g2_90_72_d8.txt) |
| **`[[91, 73, 8]]_8`** | `[91, 9]_64` | `10*P_inf` | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=91&k=73) | **8** | **+2** | 8,093,990,190 | [`codes/gf64_g2_91_73_d8.txt`](codes/gf64_g2_91_73_d8.txt) |
| **`[[92, 74, 8]]_8`** | `[92, 9]_64` | `10*P_inf` | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=92&k=74) | **8** | **+2** | 8,760,554,088 | [`codes/gf64_g2_92_74_d8.txt`](codes/gf64_g2_92_74_d8.txt) |
| **`[[93, 75, 8]]_8`** | `[93, 9]_64` | `10*P_inf` | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=93&k=75) | **8** | **+2** | 9,473,622,444 | [`codes/gf64_g2_93_75_d8.txt`](codes/gf64_g2_93_75_d8.txt) |
| **`[[94, 76, 8]]_8`** | `[94, 9]_64` | `10*P_inf` | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=94&k=76) | **8** | **+2** | 10,235,867,928 | [`codes/gf64_g2_94_76_d8.txt`](codes/gf64_g2_94_76_d8.txt) |
| **`[[95, 77, 8]]_8`** | `[95, 9]_64` | `10*P_inf` | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=95&k=77) | **8** | **+2** | 11,050,084,695 | [`codes/gf64_g2_95_77_d8.txt`](codes/gf64_g2_95_77_d8.txt) |
| **`[[96, 78, 8]]_8`** | `[96, 9]_64` | `10*P_inf` | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=96&k=78) | **8** | **+2** | 11,919,192,480 | [`codes/gf64_g2_96_78_d8.txt`](codes/gf64_g2_96_78_d8.txt) |
| **`[[97, 81, 7]]_8`** | `[97, 8]_64` | `2*D2+D5` | [`6–8`](https://www.codetables.de/QECC/QECC.php?q=64&n=97&k=81) | **7** | **+1** | 988,172,368 | [`codes/gf64_g2_97_81_d7.txt`](codes/gf64_g2_97_81_d7.txt) |
| **`[[97, 79, 8]]_8`** | `[97, 9]_64` | `5*D2` | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=97&k=79) | **8** | **+2** | 12,846,240,784 | [`codes/gf64_g2_97_79_d8.txt`](codes/gf64_g2_97_79_d8.txt) |
| **`[[97, 77, 9]]_8`** | `[97, 10]_64` | `3*D2+D5` | [`7–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=97&k=77) | **9** | **+2** | 144,520,208,820 | [`codes/gf64_g2_97_77_d9.txt`](codes/gf64_g2_97_77_d9.txt) |

---

## 4. Single-Step Propagation Corollaries

By the nonbinary stabilizer lengthening ($[[n, k, d]]_q \to [[n + 1, k, \ge d]]_q$, $k \ge 1$) and subcode ($[[n, k, d]]_q \to [[n, k - 1, \ge d]]_q$, $k \ge 1$) rules (Rains 1999; Ketkar et al. 2006, Lemma 69; in general not necessarily pure), the 42 explicit codes above yield **29 additional single-step improvements** (2 septenary + 27 octonary), strictly disjoint from the explicit codes above and from the full Ketkar closures of all cited prior art:

| Corollary Code | Parent Code | Rule | Prior `codetables.de` | Gain |
| :--- | :--- | :--- | :--- | :---: |
| **`[[78, 59, >=8]]_7`** | `[[78, 60, 8]]_7` | Subcode (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`7–10`](https://www.codetables.de/QECC/QECC.php?q=49&n=78&k=59) | **+1** |
| **`[[79, 60, >=8]]_7`** | `[[78, 60, 8]]_7` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`7–10`](https://www.codetables.de/QECC/QECC.php?q=49&n=79&k=60) | **+1** |
| **`[[85, 66, >=8]]_8`** | `[[84, 66, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`7–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=85&k=66) | **+1** |
| **`[[85, 68, >=7]]_8`** | `[[84, 68, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=85&k=68) | **+1** |
| **`[[86, 67, >=8]]_8`** | `[[85, 67, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`7–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=86&k=67) | **+1** |
| **`[[86, 69, >=7]]_8`** | `[[85, 69, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=86&k=69) | **+1** |
| **`[[87, 68, >=8]]_8`** | `[[86, 68, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`7–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=87&k=68) | **+1** |
| **`[[87, 70, >=7]]_8`** | `[[86, 70, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=87&k=70) | **+1** |
| **`[[88, 69, >=8]]_8`** | `[[87, 69, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=88&k=69) | **+2** |
| **`[[88, 71, >=7]]_8`** | `[[87, 71, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=88&k=71) | **+1** |
| **`[[89, 70, >=8]]_8`** | `[[88, 70, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=89&k=70) | **+2** |
| **`[[89, 72, >=7]]_8`** | `[[88, 72, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=89&k=72) | **+1** |
| **`[[90, 71, >=8]]_8`** | `[[89, 71, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=90&k=71) | **+2** |
| **`[[90, 73, >=7]]_8`** | `[[89, 73, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=90&k=73) | **+1** |
| **`[[91, 72, >=8]]_8`** | `[[90, 72, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=91&k=72) | **+2** |
| **`[[91, 74, >=7]]_8`** | `[[90, 74, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=91&k=74) | **+1** |
| **`[[92, 73, >=8]]_8`** | `[[91, 73, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=92&k=73) | **+2** |
| **`[[92, 75, >=7]]_8`** | `[[91, 75, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=92&k=75) | **+1** |
| **`[[93, 74, >=8]]_8`** | `[[92, 74, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=93&k=74) | **+2** |
| **`[[93, 76, >=7]]_8`** | `[[92, 76, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=93&k=76) | **+1** |
| **`[[94, 75, >=8]]_8`** | `[[93, 75, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=94&k=75) | **+2** |
| **`[[94, 77, >=7]]_8`** | `[[93, 77, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=94&k=77) | **+1** |
| **`[[95, 76, >=8]]_8`** | `[[94, 76, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=95&k=76) | **+2** |
| **`[[95, 78, >=7]]_8`** | `[[94, 78, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=95&k=78) | **+1** |
| **`[[96, 77, >=8]]_8`** | `[[95, 77, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=96&k=77) | **+2** |
| **`[[96, 79, >=7]]_8`** | `[[95, 79, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=96&k=79) | **+1** |
| **`[[97, 76, >=9]]_8`** | `[[97, 77, 9]]_8` | Subcode (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`7–11`](https://www.codetables.de/QECC/QECC.php?q=64&n=97&k=76) | **+2** |
| **`[[97, 78, >=8]]_8`** | `[[96, 78, 8]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–10`](https://www.codetables.de/QECC/QECC.php?q=64&n=97&k=78) | **+2** |
| **`[[97, 80, >=7]]_8`** | `[[96, 80, 7]]_8` | Lengthening (k >= 1) (Ketkar et al. 2006, Lemma 69) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=64&n=97&k=80) | **+1** |

---

## 5. Independent Verification

Three independent zero-dependency verification paths are included:

1. **Pure-Python Algebraic & Witness Verifier (`verify_genus2_gf49_gf64.py`, `< 2s`):**
   Verifies `SHA256SUMS`, independently enumerates all 78 points of $X_{49}$ and all 97 points of $X_{64}$, checks disjointness of $D_2$ and $D_5$, reconstructs all 42 matrices directly from $G_{a,j} = v_j f_a(P_j)$ (algebraically certifying $d(C^{\perp_H}) \ge r - 1$ via Riemann–Roch), verifies exact rank $r$ and $G G^\dagger = 0$, verifies every explicit pure weight-$d$ dual codeword $v^* \in C^{\perp_H} \setminus C$, verifies all 29 Ketkar corollaries, and runs a fail-closed single-entry mutation control on every matrix:
   ```bash
   sha256sum -c SHA256SUMS
   python3 verify_genus2_gf49_gf64.py
   ```
2. **Unreduced Exhaustive C++20 Combinatorial Verifier (`verify_exact.cpp`):**
   Independently loads all 42 raw matrices from `codes/*.txt` with zero algebraic-geometry assumptions and exhaustively verifies linear independence of all **272,267,567,833** column subsets $\binom{n}{d-1}$, exact rank, $G G^\dagger = 0$, explicit weight-$d$ witnesses, and fail-closed HSO + linear-dependence mutation controls:
   ```bash
   g++ -O3 -std=c++20 -pthread verify_exact.cpp -o verify_exact && ./verify_exact
   ```
3. **Magma Verification Script (`verify_magma.m`):**
   Reconstructs all 42 codes over `ext<GF(7) | t7^2 + 4>` and `ext<GF(2) | t2^6 + t2 + 1>` and asserts exact rank $r$, $G G^\dagger = 0$, and `MinimumDistance(Dual(C)) eq d`.

---

## 6. References

- A. Ashikhmin and E. Knill, *Nonbinary quantum stabilizer codes*, IEEE Trans. Inform. Theory **47**(7) (2001), 3065–3072.
- E. M. Rains, *Nonbinary quantum codes*, IEEE Trans. Inform. Theory **45**(6) (1999), 1827–1832.
- A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary stabilizer codes over finite fields*, IEEE Trans. Inform. Theory **52**(11) (2006), 4892–4914 (Corollary 19, Lemma 69).
- H. Stichtenoth, *Algebraic Function Fields and Codes*, 2nd ed., Springer Graduate Texts in Mathematics **254** (2009).
- H.-G. Rück and H. Stichtenoth, *A characterization of Hermitian function fields over finite fields*, J. Reine Angew. Math. **457** (1994), 185–188.
- L. Jin and C. Xing, *Euclidean and Hermitian self-orthogonal algebraic geometry codes and their application to quantum codes*, IEEE Trans. Inform. Theory **58**(8) (2012), 5484–5489 (`arXiv:1308.3575`).
- L. Jin, *Quantum stabilizer codes from maximal curves*, IEEE Trans. Inform. Theory **60**(1) (2014), 313–316 (`arXiv:1311.2705`).
- L. Sok, *New families of quantum stabilizer codes from Hermitian self-orthogonal algebraic geometry codes*, `arXiv:2110.00769` (2021).
- M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of nearly self-orthogonal quasi-twisted codes and related quantum codes*, IEEE Trans. Inform. Theory **71** (2025), 499–518 (`arXiv:2405.15057`, Table VIII).
- T. Bag, H. Q. Dinh, and D. Panario, *New nonbinary quantum codes from quasi-twisted codes with scalar and matrix twists*, `arXiv:2412.13613` (2024/2025).
- X. Wang and G. Luo, *Self-orthogonal and self-dual codes from maximal curves*, `arXiv:2501.16343` (2025); *A generic construction on self-orthogonal algebraic geometric codes and its applications*, `arXiv:2506.00994` (2025).
- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, `https://www.codetables.de/QECC/` ($q = 7$ / `q=49` and $q = 8$ / `q=64`, footer `Last change: 23.05.2024`, audited `2026-12-14T10:44:19Z`).
- VerifyHash prior septenary and octonary quantum releases (strictly disjoint parameter sets): `#180` (`10.5281/zenodo.25162018`), `#181` (`10.5281/zenodo.25167344`), `#188` (`10.5281/zenodo.25168035`), `#192` (`10.5281/zenodo.25169007`), `#194` (`10.5281/zenodo.25169891`), `#195` (`10.5281/zenodo.25170759`), `#227` (elliptic $\mathbb{F}_{49}$), `#231` (`10.5281/zenodo.25182160`), and `#232` (`10.5281/zenodo.25182227`).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-14T11:37:54Z`
- **Strongest Prior Published Record Checked:** codetables.de (Grassl) lower bounds, spot-checked live: [[97,77,7]]_8 from Ezerman–Grassl–Ling–Özbudak–Özkaya (IEEE TIT 2025, arXiv:2405.15057; quasi-twisted code plus Construction X), [[78,60,7]]_7, [[84,66,6]]_8, [[90,74,6]]_8 (quantum twisted codes, extended). The closest AG work is Sok (arXiv:2110.00769), Jin–Xing (2012), Jin (2014) and Wang–Luo (2025). Their AG quantum codes for q=8 sit at other lengths (e.g. [[176,148,>=8]]_8), and I found no published genus-2 maximal-curve HSO codes at these (n,k).
- **Live External Sources Checked:**
  - https://arxiv.org/abs/2110.00769 (Sok, Hermitian self-orthogonal AG codes incl. hyperelliptic/Artin-Schreier)
  - https://arxiv.org/abs/1311.2705 (Jin, Quantum stabilizer codes from maximal curves)
  - https://arxiv.org/abs/1308.3575 (Jin-Xing, Euclidean/Hermitian self-orthogonal AG codes)
  - https://arxiv.org/abs/2501.16343 and https://arxiv.org/abs/2506.00994 (Wang-Luo, [[176,148,>=8]]_8)
  - https://arxiv.org/abs/2405.15057 (Ezerman-Grassl-Ling-Ozbudak-Ozkaya, [[97,77,7]]_8)
  - https://arxiv.org/abs/1305.3941 (quantum codes from superelliptic curves)
  - https://arxiv.org/abs/1604.07193 (Castle-type AG quantum codes)
  - https://arxiv.org/abs/2501.01549 (Goppa codes from maximal curves y^n=x^m+x)
<!-- VERIFYHASH_PRIOR_ART_END -->

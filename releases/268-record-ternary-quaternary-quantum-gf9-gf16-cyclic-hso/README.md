# Record Ternary (GF(9)) and Post-Hermitian Quaternary (GF(16)) Quantum Stabilizer Codes via Hermitian-Scaled $N = Q^2 - Q + 1$ Cyclic Codes

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25213518.svg)](https://doi.org/10.5281/zenodo.25213518)

## Overview

This release presents **73 explicit, Pareto-independent pure Hermitian self-orthogonal (HSO) quantum stabilizer codes**—**4 ternary codes over $\mathbb{F}_9$** ($q = 3$, $n \in [69, 72]$) and **69 post-Hermitian quaternary codes over $\mathbb{F}_{16}$** ($q = 4$, $n \in [65, 100]$, strictly beyond the $\mathbb{F}_{16}$ Hermitian curve ceiling $n = 64$)—together with **69 single-step Ketkar et al. (2006) Lemma 69 pure lengthening corollaries**, yielding **142 strict improvements** to live `codetables.de` quantum stabilizer code bounds (`Last change: 23.05.2024`, live-audited `2026-12-14`).

Among the **73** explicit codes, **34 are permanent exact upper-bound closures (`LB == UB`)**:
- **Ternary $\mathbb{F}_9$ ($q = 3$, $r = 6$, $d = 5$):** **4 permanent UB closures** (`4–5 -> 5`) at $n \in \{69, 70, 71, 72\}$ (`[[69, 57, 5]]_3` through `[[72, 60, 5]]_3`), plus 4 single-step pure lengthenings.
- **Quaternary $\mathbb{F}_{16}$ ($q = 4$, $r = 7$, $d = 6$, post-Hermitian $n = 65..100$):** **36 explicit codes** (`[[65, 51, 6]]_4` through `[[100, 86, 6]]_4`), including **24 permanent UB closures** (`5–6 -> 6`) at $n \in [77, 100]$ and 12 strict improvements (`5–7 -> 6`) at $n \in [65, 76]$.
- **Quaternary $\mathbb{F}_{16}$ ($q = 4$, $r = 6$, $d = 5$, post-Hermitian $n = 66..100$):** **33 explicit codes** (`[[66, 54, 5]]_4` through `[[100, 88, 5]]_4`, excluding $n \in \{67, 91\}$ where live `LB = 5`), including **6 permanent UB closures** (`4–5 -> 5`) at $n \in [95, 100]$ and 27 strict improvements (`4–6 -> 5`) at $n \in [66, 94] \setminus \{67, 91\}$.

Every explicit code is certified with **zero symmetry assumptions** across all **`1,255,355,528`** unreduced $(d-1)$-column subsets in standalone C++20 (`verify_exact.cpp`), independently verified in zero-dependency stdlib Python (`verify_gf9_gf16_hso.py`) with an explicit pure weight-$d$ dual codeword witness $u \in C^{\perp_H} \setminus C$ for all 73 codes, and accompanied by a standalone Magma verification script (`verify_magma.m`).

---

## Algebraic Construction

For a square prime power $Q = q^2$ ($q = 3 \Rightarrow Q = 9$; $q = 4 \Rightarrow Q = 16$), consider the cyclic code of length $N = Q^2 - Q + 1 \mid (Q^3 + 1)$ over $\mathbb{F}_Q$ with defining set $T = C_0 \cup C_1 = \{0, 1, Q, Q-1, -1, -Q, -(Q-1)\} \pmod N$ of cardinality $r = 7$:

1. **Ternary parent ($Q = 9$, $N = 73$):** Over $\mathbb{F}_9 = \mathbb{F}_3[\omega] / (\omega^2 + 2\omega + 2)$ (with $\omega^2 = \omega + 1$, integer encoding $a_0 + 3 a_1$), the degree-7 factor of $x^{73} - 1$ is
   $$g_{73}(x) = x^7 + \omega x^6 + \omega^6 x^5 + \omega^3 x^4 + \omega^7 x^3 + \omega^2 x^2 + \omega^5 x + 2.$$
   Single-coordinate puncturing of the cyclic $[73, 66, 6]_9$ code yields the $[72, 66, 5]_9$ code with $6 \times 72$ parity-check matrix $H_{72}$ and exact dual minimum distance $d(C^\perp(H_{72})) = 5$.

2. **Quaternary parent ($Q = 16$, $N = 241$):** Over $\mathbb{F}_{16} = \mathbb{F}_2[\alpha] / (\alpha^4 + \alpha + 1)$ (4-bit integer encoding $\sum_{i=0}^3 b_i 2^i$), the degree-7 factor of $x^{241} - 1$ corresponding to $T = C_0 \cup C_1$ is
   $$g_{241}(x) = x^7 + (\alpha+1)x^6 + (\alpha^3+\alpha)x^5 + (\alpha^3+\alpha^2)x^4 + (\alpha^3+\alpha^2)x^3 + (\alpha^3+\alpha)x^2 + (\alpha+1)x + 1.$$
   Its $7 \times 241$ parity-check matrix $H_{241}$ has exact dual minimum distance $d(C^\perp(H_{241})) = 6$, and single-coordinate puncturing yields the $6 \times 240$ parity-check matrix $H_{240}$ with $d(C^\perp(H_{240})) = 5$.

3. **Hermitian Scaling Criterion (Ball–Vilar, 2021/2022):** Given any $r \times n$ submatrix $H_S$ of $H_{72}$, $H_{240}$, or $H_{241}$, the $\mathbb{F}_q$-linear Hermitian Gram map $\Phi_{H_S}(w) = H_S \operatorname{diag}(w) H_S^\dagger \in \operatorname{Herm}_r(\mathbb{F}_{q^2})$ satisfies $\dim_{\mathbb{F}_q} \ker(\Phi_{H_S}) \ge n - r^2$. For any scaling vector $w \in \ker(\Phi_{H_S}) \cap (\mathbb{F}_q^*)^n$, choosing norm preimages $v_j \in \mathbb{F}_{q^2}^*$ with $v_j^{q+1} = w_j$ yields an explicit $r \times n$ generator matrix $G = H_S \operatorname{diag}(v)$ satisfying:
   - $G G^\dagger = H_S \operatorname{diag}(w) H_S^\dagger = 0$ (exact Hermitian self-orthogonality, $C \subseteq C^{\perp_H}$),
   - $\operatorname{rank}(G) = r$,
   - $d(C^{\perp_H}) = d(C^\perp(H_S)) \ge d$ (nonzero column scaling preserves column independence).
   By the Hermitian stabilizer construction (Ashikhmin–Knill 2001; Ketkar et al. 2006, Corollary 19), $C$ yields a pure $[[n, n - 2r, d]]_q$ quantum stabilizer code.

---

## Prior-Art Comparison & Deduplication

All 73 explicit codes and 69 single-step Ketkar Lemma 69 corollaries were audited on `2026-12-14` against:
- **Grassl's CodeTables.de (`Last change: 23.05.2024`):**
  - `q = 9` ($[[n, k, d]]_3$): live `[[69,57]]_3` through `[[72,60]]_3` had `LB = 4, UB = 5` (subcodes of `[[n, n-8, 4]]_3`). All 4 are permanently closed to `LB = UB = 5`.
  - `q = 16` ($[[n, k, d]]_4$): live `[[77,63]]_4` through `[[100,86]]_4` had `LB = 5, UB = 6` (derived from a `[[255, 241, 5]]_4` Quantum Twisted code); all 24 are permanently closed to `LB = UB = 6`. Live `[[65,51]]_4` through `[[76,62]]_4` had `LB = 5, UB = 7`; all 12 improve to `d = 6`. Live `[[95,83]]_4` through `[[100,88]]_4` had `LB = 4, UB = 5`; all 6 are permanently closed to `LB = UB = 5`. Live `[[66,54]]_4` through `[[94,82]]_4` (excluding `n = 67, 91` which already had `LB = 5`) had `LB = 4, UB = 6`; all 27 improve to `d = 5`.
- **Recent 2021–2025 literature:** Checked against Sok (`arXiv:2110.00769`), Ball–Vilar (`arXiv:2108.08088`, IEEE TIT 2022, which studies truncated GRS / QMDS codes $n \le q^2 + 1$), Ezerman–Ling–Özkaya–Solé (`arXiv:2405.15057`, whose $[[71, 56, 6]]$ table entry is over $q = 8$, not $q = 3, 4$), Bag–Dinh–Panario (`arXiv:2412.13613`), and Wang–Luo (`arXiv:2501.16343`): **0 overlapping parameters**.
- **Prior VerifyHash QECC releases:** `#175` ($q=3, n \le 43$), `#178` ($q=4, n \le 57$), `#184` ($q=3, n \le 43$), `#212` ($q=3, n \le 35$; $q=4, n \le 31$), and `#232` ($q=4, n = 27$): **0 overlapping parameters**.

| Family | Field | Length Range | Explicit HSO Codes | Permanent UB Closures | Ketkar Lemma 69 Corollaries | Total Live Improvements |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Punctured $N=73$ (`r=6, d=5`) | $\mathbb{F}_9$ ($q=3$) | $n = 69..72$ | 4 | **4** (`4–5 -> 5`) | 4 | 8 |
| Cyclic $N=241$ (`r=7, d=6`) | $\mathbb{F}_{16}$ ($q=4$) | $n = 65..100$ | 36 | **24** (`5–6 -> 6`, $n=77..100$) | 35 | 71 |
| Punctured $N=240$ (`r=6, d=5`) | $\mathbb{F}_{16}$ ($q=4$) | $n = 66..100 \setminus \{67,91\}$ | 33 | **6** (`4–5 -> 5`, $n=95..100$) | 30 | 63 |
| **Total** | $\mathbb{F}_9, \mathbb{F}_{16}$ | $n = 65..100$ | **73** | **34** | **69** | **142** |

---

## Complete Explicit Code Tables

### 1. Ternary $\mathbb{F}_9$ ($q = 3$, $r = 6$, $d = 5$) — 4 Permanent Exact UB Closures

| Quantum Code | Classical HSO | Live CodeTables (`23.05.2024`) | Exhaustive $\binom{n}{d-1}$ Subsets | Matrix File |
| :--- | :---: | :--- | :---: | :--- |
| `[[69, 57, 5]]_3` | `[69, 6]_9` | **4–5 -> 5 (Exact UB Closure)** | `864,501` | `codes/gf9_n69_r6_d5.txt` |
| `[[70, 58, 5]]_3` | `[70, 6]_9` | **4–5 -> 5 (Exact UB Closure)** | `916,895` | `codes/gf9_n70_r6_d5.txt` |
| `[[71, 59, 5]]_3` | `[71, 6]_9` | **4–5 -> 5 (Exact UB Closure)** | `971,635` | `codes/gf9_n71_r6_d5.txt` |
| `[[72, 60, 5]]_3` | `[72, 6]_9` | **4–5 -> 5 (Exact UB Closure)** | `1,028,790` | `codes/gf9_n72_r6_d5.txt` |

### 2. Post-Hermitian Quaternary $\mathbb{F}_{16}$ ($q = 4$, $r = 7$, $d = 6$) — 36 Explicit Codes (24 Permanent UB Closures)

| Quantum Code | Classical HSO | Live CodeTables (`23.05.2024`) | Exhaustive $\binom{n}{d-1}$ Subsets | Matrix File |
| :--- | :---: | :--- | :---: | :--- |
| `[[65, 51, 6]]_4` | `[65, 7]_16` | 5–7 -> **6** (+1) | `8,259,888` | `codes/gf16_n65_r7_d6.txt` |
| `[[66, 52, 6]]_4` | `[66, 7]_16` | 5–7 -> **6** (+1) | `8,936,928` | `codes/gf16_n66_r7_d6.txt` |
| `[[67, 53, 6]]_4` | `[67, 7]_16` | 5–7 -> **6** (+1) | `9,657,648` | `codes/gf16_n67_r7_d6.txt` |
| `[[68, 54, 6]]_4` | `[68, 7]_16` | 5–7 -> **6** (+1) | `10,424,128` | `codes/gf16_n68_r7_d6.txt` |
| `[[69, 55, 6]]_4` | `[69, 7]_16` | 5–7 -> **6** (+1) | `11,238,513` | `codes/gf16_n69_r7_d6.txt` |
| `[[70, 56, 6]]_4` | `[70, 7]_16` | 5–7 -> **6** (+1) | `12,103,014` | `codes/gf16_n70_r7_d6.txt` |
| `[[71, 57, 6]]_4` | `[71, 7]_16` | 5–7 -> **6** (+1) | `13,019,909` | `codes/gf16_n71_r7_d6.txt` |
| `[[72, 58, 6]]_4` | `[72, 7]_16` | 5–7 -> **6** (+1) | `13,991,544` | `codes/gf16_n72_r7_d6.txt` |
| `[[73, 59, 6]]_4` | `[73, 7]_16` | 5–7 -> **6** (+1) | `15,020,334` | `codes/gf16_n73_r7_d6.txt` |
| `[[74, 60, 6]]_4` | `[74, 7]_16` | 5–7 -> **6** (+1) | `16,108,764` | `codes/gf16_n74_r7_d6.txt` |
| `[[75, 61, 6]]_4` | `[75, 7]_16` | 5–7 -> **6** (+1) | `17,259,390` | `codes/gf16_n75_r7_d6.txt` |
| `[[76, 62, 6]]_4` | `[76, 7]_16` | 5–7 -> **6** (+1) | `18,474,840` | `codes/gf16_n76_r7_d6.txt` |
| `[[77, 63, 6]]_4` | `[77, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `19,757,815` | `codes/gf16_n77_r7_d6.txt` |
| `[[78, 64, 6]]_4` | `[78, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `21,111,090` | `codes/gf16_n78_r7_d6.txt` |
| `[[79, 65, 6]]_4` | `[79, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `22,537,515` | `codes/gf16_n79_r7_d6.txt` |
| `[[80, 66, 6]]_4` | `[80, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `24,040,016` | `codes/gf16_n80_r7_d6.txt` |
| `[[81, 67, 6]]_4` | `[81, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `25,621,596` | `codes/gf16_n81_r7_d6.txt` |
| `[[82, 68, 6]]_4` | `[82, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `27,285,336` | `codes/gf16_n82_r7_d6.txt` |
| `[[83, 69, 6]]_4` | `[83, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `29,034,396` | `codes/gf16_n83_r7_d6.txt` |
| `[[84, 70, 6]]_4` | `[84, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `30,872,016` | `codes/gf16_n84_r7_d6.txt` |
| `[[85, 71, 6]]_4` | `[85, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `32,801,517` | `codes/gf16_n85_r7_d6.txt` |
| `[[86, 72, 6]]_4` | `[86, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `34,826,302` | `codes/gf16_n86_r7_d6.txt` |
| `[[87, 73, 6]]_4` | `[87, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `36,949,857` | `codes/gf16_n87_r7_d6.txt` |
| `[[88, 74, 6]]_4` | `[88, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `39,175,752` | `codes/gf16_n88_r7_d6.txt` |
| `[[89, 75, 6]]_4` | `[89, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `41,507,642` | `codes/gf16_n89_r7_d6.txt` |
| `[[90, 76, 6]]_4` | `[90, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `43,949,268` | `codes/gf16_n90_r7_d6.txt` |
| `[[91, 77, 6]]_4` | `[91, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `46,504,458` | `codes/gf16_n91_r7_d6.txt` |
| `[[92, 78, 6]]_4` | `[92, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `49,177,128` | `codes/gf16_n92_r7_d6.txt` |
| `[[93, 79, 6]]_4` | `[93, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `51,971,283` | `codes/gf16_n93_r7_d6.txt` |
| `[[94, 80, 6]]_4` | `[94, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `54,891,018` | `codes/gf16_n94_r7_d6.txt` |
| `[[95, 81, 6]]_4` | `[95, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `57,940,519` | `codes/gf16_n95_r7_d6.txt` |
| `[[96, 82, 6]]_4` | `[96, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `61,124,064` | `codes/gf16_n96_r7_d6.txt` |
| `[[97, 83, 6]]_4` | `[97, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `64,446,024` | `codes/gf16_n97_r7_d6.txt` |
| `[[98, 84, 6]]_4` | `[98, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `67,910,864` | `codes/gf16_n98_r7_d6.txt` |
| `[[99, 85, 6]]_4` | `[99, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `71,523,144` | `codes/gf16_n99_r7_d6.txt` |
| `[[100, 86, 6]]_4` | `[100, 7]_16` | **5–6 -> 6 (Exact UB Closure)** | `75,287,520` | `codes/gf16_n100_r7_d6.txt` |

### 3. Post-Hermitian Quaternary $\mathbb{F}_{16}$ ($q = 4$, $r = 6$, $d = 5$) — 33 Explicit Codes (6 Permanent UB Closures)

| Quantum Code | Classical HSO | Live CodeTables (`23.05.2024`) | Exhaustive $\binom{n}{d-1}$ Subsets | Matrix File |
| :--- | :---: | :--- | :---: | :--- |
| `[[66, 54, 5]]_4` | `[66, 6]_16` | 4–6 -> **5** (+1) | `720,720` | `codes/gf16_n66_r6_d5.txt` |
| `[[68, 56, 5]]_4` | `[68, 6]_16` | 4–6 -> **5** (+1) | `814,385` | `codes/gf16_n68_r6_d5.txt` |
| `[[69, 57, 5]]_4` | `[69, 6]_16` | 4–6 -> **5** (+1) | `864,501` | `codes/gf16_n69_r6_d5.txt` |
| `[[70, 58, 5]]_4` | `[70, 6]_16` | 4–6 -> **5** (+1) | `916,895` | `codes/gf16_n70_r6_d5.txt` |
| `[[71, 59, 5]]_4` | `[71, 6]_16` | 4–6 -> **5** (+1) | `971,635` | `codes/gf16_n71_r6_d5.txt` |
| `[[72, 60, 5]]_4` | `[72, 6]_16` | 4–6 -> **5** (+1) | `1,028,790` | `codes/gf16_n72_r6_d5.txt` |
| `[[73, 61, 5]]_4` | `[73, 6]_16` | 4–6 -> **5** (+1) | `1,088,430` | `codes/gf16_n73_r6_d5.txt` |
| `[[74, 62, 5]]_4` | `[74, 6]_16` | 4–6 -> **5** (+1) | `1,150,626` | `codes/gf16_n74_r6_d5.txt` |
| `[[75, 63, 5]]_4` | `[75, 6]_16` | 4–6 -> **5** (+1) | `1,215,450` | `codes/gf16_n75_r6_d5.txt` |
| `[[76, 64, 5]]_4` | `[76, 6]_16` | 4–6 -> **5** (+1) | `1,282,975` | `codes/gf16_n76_r6_d5.txt` |
| `[[77, 65, 5]]_4` | `[77, 6]_16` | 4–6 -> **5** (+1) | `1,353,275` | `codes/gf16_n77_r6_d5.txt` |
| `[[78, 66, 5]]_4` | `[78, 6]_16` | 4–6 -> **5** (+1) | `1,426,425` | `codes/gf16_n78_r6_d5.txt` |
| `[[79, 67, 5]]_4` | `[79, 6]_16` | 4–6 -> **5** (+1) | `1,502,501` | `codes/gf16_n79_r6_d5.txt` |
| `[[80, 68, 5]]_4` | `[80, 6]_16` | 4–6 -> **5** (+1) | `1,581,580` | `codes/gf16_n80_r6_d5.txt` |
| `[[81, 69, 5]]_4` | `[81, 6]_16` | 4–6 -> **5** (+1) | `1,663,740` | `codes/gf16_n81_r6_d5.txt` |
| `[[82, 70, 5]]_4` | `[82, 6]_16` | 4–6 -> **5** (+1) | `1,749,060` | `codes/gf16_n82_r6_d5.txt` |
| `[[83, 71, 5]]_4` | `[83, 6]_16` | 4–6 -> **5** (+1) | `1,837,620` | `codes/gf16_n83_r6_d5.txt` |
| `[[84, 72, 5]]_4` | `[84, 6]_16` | 4–6 -> **5** (+1) | `1,929,501` | `codes/gf16_n84_r6_d5.txt` |
| `[[85, 73, 5]]_4` | `[85, 6]_16` | 4–6 -> **5** (+1) | `2,024,785` | `codes/gf16_n85_r6_d5.txt` |
| `[[86, 74, 5]]_4` | `[86, 6]_16` | 4–6 -> **5** (+1) | `2,123,555` | `codes/gf16_n86_r6_d5.txt` |
| `[[87, 75, 5]]_4` | `[87, 6]_16` | 4–6 -> **5** (+1) | `2,225,895` | `codes/gf16_n87_r6_d5.txt` |
| `[[88, 76, 5]]_4` | `[88, 6]_16` | 4–6 -> **5** (+1) | `2,331,890` | `codes/gf16_n88_r6_d5.txt` |
| `[[89, 77, 5]]_4` | `[89, 6]_16` | 4–6 -> **5** (+1) | `2,441,626` | `codes/gf16_n89_r6_d5.txt` |
| `[[90, 78, 5]]_4` | `[90, 6]_16` | 4–6 -> **5** (+1) | `2,555,190` | `codes/gf16_n90_r6_d5.txt` |
| `[[92, 80, 5]]_4` | `[92, 6]_16` | 4–6 -> **5** (+1) | `2,794,155` | `codes/gf16_n92_r6_d5.txt` |
| `[[93, 81, 5]]_4` | `[93, 6]_16` | 4–6 -> **5** (+1) | `2,919,735` | `codes/gf16_n93_r6_d5.txt` |
| `[[94, 82, 5]]_4` | `[94, 6]_16` | 4–6 -> **5** (+1) | `3,049,501` | `codes/gf16_n94_r6_d5.txt` |
| `[[95, 83, 5]]_4` | `[95, 6]_16` | **4–5 -> 5 (Exact UB Closure)** | `3,183,545` | `codes/gf16_n95_r6_d5.txt` |
| `[[96, 84, 5]]_4` | `[96, 6]_16` | **4–5 -> 5 (Exact UB Closure)** | `3,321,960` | `codes/gf16_n96_r6_d5.txt` |
| `[[97, 85, 5]]_4` | `[97, 6]_16` | **4–5 -> 5 (Exact UB Closure)** | `3,464,840` | `codes/gf16_n97_r6_d5.txt` |
| `[[98, 86, 5]]_4` | `[98, 6]_16` | **4–5 -> 5 (Exact UB Closure)** | `3,612,280` | `codes/gf16_n98_r6_d5.txt` |
| `[[99, 87, 5]]_4` | `[99, 6]_16` | **4–5 -> 5 (Exact UB Closure)** | `3,764,376` | `codes/gf16_n99_r6_d5.txt` |
| `[[100, 88, 5]]_4` | `[100, 6]_16` | **4–5 -> 5 (Exact UB Closure)** | `3,921,225` | `codes/gf16_n100_r6_d5.txt` |

---

## Single-Step Ketkar et al. (2006) Lemma 69 Corollaries

By Ketkar et al. (IEEE Trans. Inform. Theory 2006, Lemma 69), any pure $[[n, k, d]]_q$ quantum stabilizer code with $k \ge 1$ implies the existence of an $[[n+1, k, \ge d]]_q$ quantum stabilizer code. Applying a single lengthening step strictly to the 73 explicit codes above yields **69** additional strict improvements over live `codetables.de` (all listed explicitly in `codes/index.json`):
- **Ternary ($q = 3$, 4 corollaries):** `[[70, 57, >=5]]_3` (`4–6`), `[[71, 58, >=5]]_3` (`4–6`), `[[72, 59, >=5]]_3` (`4–6`), `[[73, 60, >=5]]_3` (`4–6`).
- **Quaternary ($q = 4$, 65 corollaries):** 35 distance-6 lengthenings `[[66, 51, >=6]]_4` through `[[100, 85, >=6]]_4` (all improving live `LB = 5`), plus 30 distance-5 lengthenings in `n = 69..100` (all improving live `LB = 4`).

---

## Independent Verification

```bash
# 1. Verify file integrity
sha256sum -c SHA256SUMS

# 2. Pure Python 3 verification (zero external dependencies; ~17 seconds)
python3 verify_gf9_gf16_hso.py

# 3. Standalone C++20 zero-symmetry exhaustive subset verification (all 1,255,355,528 unreduced (d-1)-subsets; ~23 seconds)
g++ -O3 -std=c++20 verify_exact.cpp -o verify_exact && ./verify_exact

# 4. Independent Magma verification
magma verify_magma.m
```

---

## References

1. M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, Online at [https://www.codetables.de/](https://www.codetables.de/) (QECC tables `q=9` and `q=16`, last change `2024-05-23`, live-audited `2026-12-14`).
2. A. Ashikhmin and E. Knill, "Nonbinary quantum stabilizer codes," *IEEE Trans. Inform. Theory*, vol. 47, no. 7, pp. 3065–3072, Nov. 2001.
3. A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, "Nonbinary stabilizer codes over finite fields," *IEEE Trans. Inform. Theory*, vol. 52, no. 11, pp. 4892–4914, Nov. 2006.
4. S. Ball and R. Vilar, "The geometry of Hermitian self-orthogonal codes," arXiv:2108.08088 (2021); "Determining when a truncated generalised Reed-Solomon code is Hermitian self-orthogonal," *IEEE Trans. Inform. Theory*, vol. 68, no. 6, pp. 3796–3805, Jun. 2022.
5. L. Sok, "New families of quantum stabilizer codes from Hermitian self-orthogonal algebraic geometry codes," arXiv:2110.00769 (2021).
6. M. F. Ezerman, S. Ling, B. Özkaya, and P. Solé, "Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes," arXiv:2405.15057 (2024).
7. T. Bag, H. Q. Dinh, and D. Panario, "New Nonbinary Quantum Codes from Quasi-Twisted Codes with Scalar and Matrix Twists," arXiv:2412.13613 (2024).
8. P. Wang and J. Luo, "Self-orthogonal and self-dual codes from maximal curves," arXiv:2501.16343 (2025).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-14T22:06:27Z`
- **Strongest Prior Published Record Checked:** The strongest prior results are Grassl's live codetables.de QECC tables (last change 23.05.2024), queried today for all 142 claimed (q,n,k) entries. For q=3 (n=69..72, k=n-12), the tables give LB=4, UB=5. For q=4 they give LB=5, UB=6 or 7 for [[n,n-14]], and LB=4, UB=5 or 6 for [[n,n-12]] (excluding n=67 and n=91, which already have LB=5 via the EzermanGrasslLingOzbudakOzkaya construction). For the Ketkar corollary entries the tables give LB=4 or 5. In every case the release's claimed d is strictly above the live LB and at most the live UB. The literature search found nothing reaching these parameters: the closest is arXiv:2208.06187, which gives [[72,60,>=4]]_3 and [[72,56,>=5]]_3, both weaker than [[72,60,5]]_3.
- **Live External Sources Checked:**
  - https://www.codetables.de/QECC.php?q=16&n=100&k=86 (plus a live query of all 142 claimed (q,n,k) entries for q=9 and q=16)
  - https://arxiv.org/pdf/2208.06187 (trace-depending stabilizer codes: [[72,60,>=4]]_3, [[72,56,>=5]]_3)
  - https://arxiv.org/pdf/2405.15057 (Ezerman-Ling-Ozkaya-Sole, nearly self-orthogonal quasi-twisted codes)
  - https://arxiv.org/abs/quant-ph/0008129 (Thangaraj-McLaughlin, quantum codes from cyclic codes over GF(4^m))
  - https://arxiv.org/pdf/cs/0606106 (self-orthogonality of q-ary images of q^m-ary codes)
  - https://arxiv.org/html/2312.06504v2 (quantum codes from duadic constacyclic codes)
  - https://arxiv.org/pdf/2312.12288 (new qutrit codes from multidimensional circulant construction)
  - https://www.jstage.jst.go.jp/article/transfun/E108.A/2/E108.A_2024EAP1055/_article/-char/en (IEICE 2025 ternary quantum codes from quasi-twisted codes)
<!-- VERIFYHASH_PRIOR_ART_END -->

# 11 New Record Binary Linear Codes over $\mathbb{F}_2$ ($k \in \{17, 18, 22, 23\}$)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25168343.svg)](https://doi.org/10.5281/zenodo.25168343)

Explicit, non-degenerate binary linear codes over $\mathbb{F}_2$ strictly improving **11 open minimum-distance lower bounds** on Markus Grassl's live [`codetables.de`](https://www.codetables.de) (verified live on 2026-12-13), including a **+2 leap** on $[245, 22, 98]_2$ (improving the 2001 bound $96 \to 98$) and improvements across four dimensions $k \in \{17, 18, 22, 23\}$ at lengths $n \in [227, 249]$.

All 11 generator matrices are provided in explicit row-reduced echelon form (`codes/gf2_n*_k*_d*.txt`), algebraically reconstructed from scratch, and verified **100% exhaustively** over all $2^k - 1$ nonzero codewords by both standalone zero-dependency Python 3 (`verify_gf2_wave3.py`) and zero-dependency C++20 (`verify_exact.cpp`), with an independent Magma script (`verify_magma.m`).

---

## Summary of 11 New Lower-Bound Records

| New Binary Code | Live `codetables.de` Bound (Last Modified) | New $d$ | Gain | $A_d$ | $\max w$ | Even | Explicit Matrix |
|---|---|---:|---:|---:|---:|:---:|---|
| `[227, 17, 97]_2` | 96–104 (2001-01-30) | 97 | +1 | 437 | 136 | No | `gf2_n227_k17_d97.txt` |
| `[228, 17, 98]_2` | 97–104 (2019-04-09) | 98 | +1 | 2,380 | 136 | Yes | `gf2_n228_k17_d98.txt` |
| `[228, 18, 97]_2` | 96–103 (2019-04-09) | 97 | +1 | 823 | 136 | No | `gf2_n228_k18_d97.txt` |
| `[229, 18, 98]_2` | 97–104 (2014-03-29) | 98 | +1 | 4,314 | 136 | Yes | `gf2_n229_k18_d98.txt` |
| `[244, 22, 97]_2` | 96–108 (2001-01-30) | 97 | +1 | 588 | 233 | No | `gf2_n244_k22_d97.txt` |
| `[245, 22, 98]_2` | 96–108 (2001-01-30) | **98** | **+2** | 4,640 | 234 | Yes | `gf2_n245_k22_d98.txt` |
| `[246, 22, 98]_2` | 97–108 (2019-04-09) | 98 | +1 | 948 | 234 | No | `gf2_n246_k22_d98.txt` |
| `[248, 22, 99]_2` | 98–110 (2019-04-09) | 99 | +1 | 22 | 236 | No | `gf2_n248_k22_d99.txt` |
| `[249, 22, 100]_2` | 99–111 (2020-10-17) | 100 | +1 | 5,130 | 236 | Yes | `gf2_n249_k22_d100.txt` |
| `[248, 23, 97]_2` | 96–109 (2019-04-09) | 97 | +1 | 303 | 248 | No | `gf2_n248_k23_d97.txt` |
| `[249, 23, 98]_2` | 97–110 (2019-04-09) | 98 | +1 | 1,964 | 248 | Yes | `gf2_n249_k23_d98.txt` |

*All values ($n, k, d, A_d, \max w$, even-weight flag) are computed directly by exhaustive enumeration over all $2^k - 1$ nonzero codewords and match `codes/index.json`.*

### Structural Remarks & Non-Degeneracy
- Every one of the 11 released generator matrices has **full rank $k$** and **zero all-zero columns** (strictly non-degenerate).
- The five even-weight extensions $[228, 17, 98]_2$, $[229, 18, 98]_2$, $[245, 22, 98]_2$, $[249, 22, 100]_2$, and $[249, 23, 98]_2$ are obtained by appending an overall parity-check bit to the preceding odd-distance primary codes.
- Note on $[246, 22, 98]_2$: the lower bound $d_2(246, 22) \ge 98$ also follows directly by appending one zero coordinate to our new $[245, 22, 98]_2$ code; the released matrix `codes/gf2_n246_k22_d98.txt` is an independent **non-degenerate** Construction-X code with full column support and $A_{98} = 948$.

---

## Explicit Algebraic Constructions

All 11 codes arise from three explicit, published classical algebraic parent codes over $\mathbb{F}_2$:

### 1. Shortened & Punctured Doubly-Even Binary Goppa Code ($k \in \{17, 18\}$)
Let $\mathbb{F}_{2^8} = \mathbb{F}_2[x] / (x^8 + x^4 + x^3 + x^2 + 1)$ and let $L = \mathbb{F}_{2^8} \setminus \mathbb{F}_{16}$ ($|L| = 240$), ordered by increasing integer polynomial representation (explicitly listed in `codes/index.json`). The binary Goppa code
$$C_1 = \Gamma\!\left(L,\; g_1(x)\right), \qquad g_1(x) = (x^{16} + x)^6 = x^{96} + x^{66} + x^{36} + x^6,$$
introduced by Carrasquillo-López, Gómez-Flores, Soto, and Piñero (2020, [`arXiv:2010.07278`](https://arxiv.org/abs/2010.07278)), is an 8-divisible $[240, 21, 104]_2$ binary linear code ($A_{104} = 143{,}640$, weights in $\{0, 104, 112, 120, 128, 136, 240\}$).
- **`[227, 17, 97]_2` & `[228, 17, 98]_2`:** Shortening $C_1$ at the 4-coordinate $\mathbb{F}_4$-coset $\{0, 1, 6, 7\}$ yields an 8-divisible $[236, 17, 104]_2$ code; puncturing the 9 coordinates $\{15, 66, 67, 138, 139, 196, 197, 203, 208\}$ gives $[227, 17, 97]_2$ ($A_{97} = 437$), and appending an overall parity-check bit gives $[228, 17, 98]_2$.
- **`[228, 18, 97]_2` & `[229, 18, 98]_2`:** Shortening $C_1$ at $\{0, 1, 2\}$ yields an 8-divisible $[237, 18, 104]_2$ code; puncturing the 9 coordinates $\{56, 86, 87, 95, 99, 149, 195, 202, 233\}$ gives $[228, 18, 97]_2$ ($A_{97} = 823$), and appending an overall parity-check bit gives $[229, 18, 98]_2$.

### 2. Punctured Construction-X Nested Binary Goppa Chain ($k = 22$)
On the same support $L = \mathbb{F}_{2^8} \setminus \mathbb{F}_{16}$, let
$$C_2 = \Gamma\!\left(L,\; g_2(x)\right) = [240, 23, 90]_2, \qquad g_2(x) = x^{72} + x^{52} + x^{42} + x^{32} + x^{22} + x^2$$
(equivalently $\Gamma(L, (x^{16}+x)^5 / (x^6 + x))$), giving the nested Goppa chain $C_1 \subset C_2$ used in Grassl's `codetables.de` Construction-X entry for $[254, 22, 104]_2$ (2020-10-17, building on `arXiv:2010.07278`).

For any $c \in C_2$, the degree-11 Goppa syndrome
$$S_{11}(c) = \sum_{i=0}^{239} c_i \frac{\alpha_i^{11}}{g_1(\alpha_i)}$$
takes values strictly in $\mathbb{F}_4 = \{0, 1, \omega, \omega^2\} \subset \mathbb{F}_{2^8}$ (where $\omega = \alpha^{85} = 214$ satisfies $\omega^2 + \omega + 1 = 0$) with $\ker(S_{11}|_{C_2}) = C_1$. This canonically defines the intermediate 22-dimensional subcodes
$$M_1 = \{c \in C_2 : S_{11}(c) \in \{0, 1\}\}, \qquad M_\omega = \{c \in C_2 : S_{11}(c) \in \{0, \omega\}\},$$
where $M_1 \setminus C_1$ has 408 codewords of minimum weight 90 and $M_\omega \setminus C_1$ has 324 codewords of minimum weight 90 (all coset weights satisfy $w \equiv 2 \pmod{4}$).

Whereas puncturing the 14-bit repetition tail of $[254, 22, 104]_2$ drops minimum distance by 1 per removed bit (yielding Grassl's $[249, 22, 99]_2$), combining a shorter repetition tail $t \in \{11, 12\}$ with puncturing $p_0 \in \{4, 6, 7\}$ coordinates from the 240-coordinate Goppa body preserves $w(c) \ge 104 - p_0$ on $C_1$ while balancing weight loss on the coset:
- **`[244, 22, 97]_2` & `[245, 22, 98]_2` (+2):** Construction X on $C_1 \subset M_1$ with $[11, 1, 11]_2$ repetition tail and body coordinates $\{45, 129, 142, 151, 177, 186, 233\}$ punctured yields $[244, 22, 97]_2$ ($A_{97} = 588$); appending an overall parity-check bit yields $[245, 22, 98]_2$.
- **`[246, 22, 98]_2`:** Construction X on $C_1 \subset M_\omega$ with $[12, 1, 12]_2$ repetition tail and body coordinates $\{28, 49, 102, 159, 189, 200\}$ punctured yields $[246, 22, 98]_2$ ($A_{98} = 948$).
- **`[248, 22, 99]_2` & `[249, 22, 100]_2`:** Construction X on $C_1 \subset M_\omega$ with $[12, 1, 12]_2$ repetition tail and body coordinates $\{95, 105, 130, 131\}$ punctured yields $[248, 22, 99]_2$ ($A_{99} = 22$); appending an overall parity-check bit yields $[249, 22, 100]_2$.

### 3. Punctured 8-Divisible Construction-XX 2-Quasi-Cyclic Code ($k = 23$)
Let $C_{\text{Chen}} = [256, 23, 104]_2$ be Eric Z. Chen's 2006 Construction-XX 2-quasi-cyclic binary linear code (`codetables.de`, last modified `2006-09-15`), built from two $[254, 22, 103]_2$ 2-quasi-cyclic codes over $\mathbb{F}_2[x]/(x^{127} + 1)$ (exact generating polynomials in `codes/index.json`) intersecting in a $[254, 21, 104]_2$ subcode plus 2 Construction-XX extension bits. Exhaustive enumeration confirms $C_{\text{Chen}}$ is **8-divisible** with weight distribution:
$$A_0 = 1,\; A_{104} = 38{,}608,\; A_{112} = 459{,}232,\; A_{120} = 2{,}009{,}648,\; A_{128} = 3{,}373{,}630,\; A_{136} = 2{,}009{,}648,\; A_{144} = 459{,}232,\; A_{152} = 38{,}608,\; A_{256} = 1.$$
- **`[248, 23, 97]_2` & `[249, 23, 98]_2`:** Puncturing $C_{\text{Chen}}$ at the 8 coordinates $\{36, 42, 56, 92, 133, 144, 200, 240\}$ yields $[248, 23, 97]_2$ ($A_{97} = 303$), and appending an overall parity-check bit yields $[249, 23, 98]_2$.

---

## Prior-Art & 2024–2026 Literature Audit

All 11 parameter triples $(n, k, d)$ were verified against live [`codetables.de`](https://www.codetables.de) on **2026-12-13** and cross-checked against recent 2024–2026 binary linear code publications to confirm strict novelty and zero overlap:

| Source | Parameter Scope | Overlap with This Release ($k \in \{17,18,22,23\},\; n \in [227,249]$) |
|---|---|---|
| Live `codetables.de` (Grassl, checked 2026-12-13) | All $n \le 256$ | All 11 lower bounds strictly improved (+1 on 10 entries, +2 on $[245, 22, 98]_2$) |
| Carrasquillo-López et al., *Introducing Three Best Known Goppa Codes*, [`arXiv:2010.07278`](https://arxiv.org/abs/2010.07278) (2020) | Parent $[240, 21, 104]_2$ & $[240, 23, 90]_2$ Goppa codes | Credited algebraic parent of Families 1–2 |
| E. Z. Chen, `codetables.de` Construction-XX 2-QC entry (2006-09-15) | Parent $[256, 23, 104]_2$ 8-divisible code | Credited algebraic parent of Family 3 |
| C. Yu et al., *New record-breaking binary linear codes constructed from group codes*, [`arXiv:2412.15551`](https://arxiv.org/abs/2412.15551) (2024) | Group codes ($k \le 24$ improvements lie at $n \le 111$) | Disjoint (0 overlap) |
| A. Seddas, M. Shashkov, M. Viazovska, E. Abbe, [`arXiv:2609.37056`](https://arxiv.org/abs/2609.37056) (2026) | 22 improved entries at $n \in [171, 201]$ | Disjoint (0 overlap) |
| Y. Li, S. Li, Z. Sun, *Record-Breaking Binary Codes From Kloosterman Sums*, [`arXiv:2612.07669`](https://arxiv.org/abs/2612.07669) (Dec 2026) | 38 improved entries at $k \in \{18, 19\},\; n \in [189, 216]$ | Disjoint (0 overlap) |
| S. Duplichan, [`arXiv:2612.07889`](https://arxiv.org/abs/2612.07889) (Dec 2026) | 666 improved entries at $k \in [36, 147]$ | Disjoint (0 overlap) |
| Prior VerifyHash binary linear code releases (#182, #183) | Strictly $k \in \{19, 20, 21\}$ | Disjoint (0 overlap) |

---

## Independent Verification

### 1. Standalone Zero-Dependency Python 3 Verifier
Reconstructs all three algebraic parent codes from scratch, checks exact RREF identity with every stored file in `codes/`, verifies full rank and non-degeneracy, exhaustively enumerates all $2^k - 1$ nonzero codewords for all 11 codes, and runs 3 fail-closed negative mutation controls:
```bash
python3 verify_gf2_wave3.py
```

### 2. Zero-Dependency C++20 Exhaustive Verifier (< 1s)
```bash
g++ -O3 -std=c++20 verify_exact.cpp -o verify_exact && ./verify_exact
```

### 3. Magma Verification Script
```bash
magma verify_magma.m
```

### 4. Integrity Check
```bash
sha256sum -c SHA256SUMS
```

---

## License

Released under the [MIT License](LICENSE).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-13T22:46:00Z`
- **Strongest Prior Published Record Checked:** Live codetables.de (Grassl), fetched 2026-12-13, is the strongest comparable prior result. Its lower bounds (with last-modified dates) are: [227,17] 96 (2001-01-30); [228,17] 97 (2019-04-09); [228,18] 96 (2019-04-09); [229,18] 97 (2014-03-29); [244,22] 96 (2001-01-30); [245,22] 96 (2001-01-30); [246,22] 97 (2019-04-09); [248,22] 98 (2019-04-09); [249,22] 99 (2020-10-17, punctured Construction-X [254,22,104] from Goppa [240,21,104] inside [240,23,90]); [248,23] 96 (2019-04-09); [249,23] 97 (2019-04-09). All 11 match the README table exactly, including upper bounds. No other source reaches these parameters: arXiv:2609.37056 covers n in [171,201] with k in {20,21,22}; arXiv:2612.07669 covers k in {18,19} with n in [189,216]; arXiv:2612.07889 covers k in [36,147]; arXiv:2412.15551 covers n <= 120; arXiv:2010.07278 lists only k in {20,21} derived codes.
- **Live External Sources Checked:**
  - https://www.codetables.de/BKLC/BKLC.php?q=2&n=227&k=17 (and the same URL pattern for (228,17), (228,18), (229,18), (244,22), (245,22), (246,22), (248,22), (249,22), (248,23), (249,23), (254,22), (256,23)) — all 13 pages fetched live on 2026-12-13
  - https://arxiv.org/abs/2010.07278 — Carrasquillo-López, Gómez-Flores, Soto, Piñero, Introducing Three Best Known Goppa Codes (2020)
  - https://arxiv.org/abs/2609.37056 — Seddas, Shashkov, Viazovska, Abbe, Evolving Towards Better Codes: LLM-Guided Search for High-Distance Binary Linear Codes (2026)
  - https://arxiv.org/abs/2612.07669 — Li, Li, Sun, Record-Breaking Binary Codes From Kloosterman Sums (Dec 2026)
  - https://arxiv.org/abs/2612.07889 — Duplichan, A Database of Binary Cyclic Codes for Constructions, and 666 Improved Binary Linear Codes (Dec 2026)
  - https://arxiv.org/abs/2412.15551 — Yu, Zhu, Chen, Li, Zhang, New record-breaking binary linear codes constructed from group codes (2024)
  - https://arxiv.org/abs/2108.06752 — New Binary and Ternary Quasi-Cyclic Codes with Good Properties (search hit, snippet only)
  - WebSearch restricted to site:eprint.iacr.org for binary linear code / Goppa puncturing / Construction X records — no eprint paper on these parameters surfaced
<!-- VERIFYHASH_PRIOR_ART_END -->

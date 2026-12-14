# 18 New Record Binary Linear Codes over $\mathbb{F}_2$ ($k \in \{15, 16, 17, 18\}$)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25176158.svg)](https://doi.org/10.5281/zenodo.25176158)

Explicit, non-degenerate binary linear codes over $\mathbb{F}_2$ strictly improving **18 open minimum-distance lower bounds** on Markus Grassl's live [`codetables.de`](https://www.codetables.de) (verified live on 2026-12-14), spanning four dimensions $k \in \{15, 16, 17, 18\}$ across lengths $n \in [180, 244]$ — including four bounds previously unchanged since **2001-01-30** (`[232, 15, 103]_2`, `[233, 16, 103]_2`, `[180, 17, 73]_2`, `[244, 18, 106]_2`) and two new **8-divisible** record codes (`[233, 15, 104]_2` and `[234, 16, 104]_2`).

All 18 parameters are strictly disjoint from our prior binary linear code releases (`#182`, `#183`, `#191`). Every generator matrix is provided in canonical row-reduced echelon form (`codes/gf2_n*_k*_d*.txt`), algebraically reconstructed from scratch, and verified **100% exhaustively** over all $2^k - 1$ nonzero codewords by standalone zero-dependency Python 3 (`verify_gf2_wave4.py`), standalone zero-dependency C++20 (`verify_exact.cpp`), and an independent Magma script (`verify_magma.m`).

---

## Summary of 18 New Lower-Bound Records

| New Binary Code | Live `codetables.de` Bound (Last Modified) | New $d$ | Gain | $A_d$ | $\max w$ | Parity / Div. | Explicit Matrix |
|---|---|---:|---:|---:|---:|:---:|---|
| `[232, 15, 103]_2` | 102–108 (2001-01-30) | 103 | +1 | 2,236 | 136 | No | `gf2_n232_k15_d103.txt` |
| `[233, 15, 104]_2` | 103–108 (2019-04-09) | 104 | +1 | 5,056 | 136 | 8-div | `gf2_n233_k15_d104.txt` |
| `[233, 16, 103]_2` | 102–108 (2001-01-30) | 103 | +1 | 4,016 | 136 | No | `gf2_n233_k16_d103.txt` |
| `[234, 16, 104]_2` | 103–108 (2019-04-09) | 104 | +1 | 9,072 | 136 | 8-div | `gf2_n234_k16_d104.txt` |
| `[180, 17, 73]_2` | 72–80 (2001-01-30) | 73 | +1 | 153 | 177 | No | `gf2_n180_k17_d73.txt` |
| `[181, 17, 74]_2` | 73–81 (2010-11-13) | 74 | +1 | 348 | 178 | No | `gf2_n181_k17_d74.txt` |
| `[183, 17, 75]_2` | 74–82 (2004-11-02) | 75 | +1 | 239 | 180 | No | `gf2_n183_k17_d75.txt` |
| `[184, 17, 76]_2` | 75–82 (2004-11-02) | 76 | +1 | 867 | 182 | Yes | `gf2_n184_k17_d76.txt` |
| `[229, 17, 99]_2` | 98–105 (2019-04-09) | 99 | +1 | 2,710 | 136 | No | `gf2_n229_k17_d99.txt` |
| `[230, 17, 100]_2` | 99–106 (2014-03-29) | 100 | +1 | 6,178 | 136 | Yes | `gf2_n230_k17_d100.txt` |
| `[232, 17, 101]_2` | 100–106 (2014-03-28) | 101 | +1 | 4,176 | 136 | No | `gf2_n232_k17_d101.txt` |
| `[233, 17, 102]_2` | 101–107 (2014-03-28) | 102 | +1 | 9,540 | 136 | Yes | `gf2_n233_k17_d102.txt` |
| `[230, 18, 99]_2` | 98–104 (2014-03-29) | 99 | +1 | 4,729 | 136 | No | `gf2_n230_k18_d99.txt` |
| `[231, 18, 100]_2` | 99–104 (2014-03-29) | 100 | +1 | 10,956 | 136 | Yes | `gf2_n231_k18_d100.txt` |
| `[233, 18, 101]_2` | 100–106 (2014-03-28) | 101 | +1 | 7,328 | 136 | No | `gf2_n233_k18_d101.txt` |
| `[234, 18, 102]_2` | 101–106 (2019-04-09) | 102 | +1 | 16,868 | 136 | Yes | `gf2_n234_k18_d102.txt` |
| `[243, 18, 105]_2` | 104–112 (2014-03-29) | 105 | +1 | 3,506 | 144 | No | `gf2_n243_k18_d105.txt` |
| `[244, 18, 106]_2` | 105–112 (2001-01-30) | 106 | +1 | 8,102 | 144 | Yes | `gf2_n244_k18_d106.txt` |

*All metrics ($n, k, d, A_d, \max w$, even-weight and 8-divisibility flags) are computed programmatically by exhaustive enumeration over all $2^k - 1$ nonzero codewords and match `codes/index.json`.*

### Structural Properties & Non-Degeneracy
- Every released generator matrix has **full rank $k$** over $\mathbb{F}_2$ and **zero all-zero columns** (strictly non-degenerate).
- Two codes — `[233, 15, 104]_2` ($A_{104} = 5,056$) and `[234, 16, 104]_2` ($A_{104} = 9,072$) — are **8-divisible** (all codeword weights divisible by $8$).
- Six additional codes — `[184, 17, 76]_2`, `[230, 17, 100]_2`, `[233, 17, 102]_2`, `[231, 18, 100]_2`, `[234, 18, 102]_2`, and `[244, 18, 106]_2` — are **even-weight** codes arising directly from odd-weight dual-codeword puncturing (Theorem 1 below).

---

## Explicit Algebraic Constructions

### Algebraic Principle: Odd-Weight Dual-Codeword Puncturing & Dual Sunflowers

**Theorem 1 (Odd-Weight Dual-Codeword Puncturing).** *Let $C = [N, K, D]_2$ be an even-weight binary linear code ($D$ even) and let $h_1, \dots, h_r \in C^\perp$ be pairwise disjoint dual codewords of odd weights $p_1, \dots, p_r$. Let $C'$ be the code obtained by puncturing $C$ on $P = \bigsqcup_{j=1}^r \operatorname{supp}(h_j)$ (of total size $p = \sum_{j=1}^r p_j$). Then:*
1. *Every codeword $c \in C$ satisfies $|\operatorname{supp}(c) \cap \operatorname{supp}(h_j)| \equiv 0 \pmod{2}$ for every $j$, so $C'$ remains an **even-weight** binary linear code.*
2. *Since each $p_j$ is odd, $|\operatorname{supp}(c) \cap \operatorname{supp}(h_j)| \le p_j - 1$, so total weight loss on $P$ is at most $\sum_{j=1}^r (p_j - 1) = p - r$.*
3. *Whenever $C'$ has dimension $K$, it is an even-weight $[N - p,\; K,\; \ge D - p + r]_2$ code (gaining $+r$ over the generic puncturing bound $D - p$).*

**Corollary 2 (Dual-Sunflower Shortening & Puncturing).** *Let $C = [N, K, D]_2$ be an even-weight binary linear code whose dual $C^\perp$ contains weight-4 codewords $h_1, \dots, h_r$ forming an $r$-petal sunflower centered at a single coordinate $x$ ($h_i \cap h_j = \{x\}$ for all $i \ne j$). Shortening $C$ at $x$ yields an even-weight $[N-1, K-1, \ge D]_2$ code whose dual contains the $r$ pairwise disjoint odd weight-3 codewords $h_j \setminus \{x\}$. Puncturing all $3r$ petal coordinates yields an even-weight $[N - 1 - 3r,\; K - 1,\; \ge D - 2r]_2$ code.*

All 18 codes arise from three classical published parent codes on `codetables.de` (exact generating polynomials and coordinate sets stored verbatim in `codes/index.json`):

### 1. Dual-Codeword Construction B & Sunflower Family from $[238, 19, 104]_2$ (12 Codes, $k \in \{15, 16, 17, 18\}$)
Let $C_{238} = [238, 19, 104]_2$ be the **8-divisible** 7-quasi-cyclic code of height 4 over $\mathbb{F}_2[x]/(x^{34} + 1)$ listed on `codetables.de` (last modified `2019-04-09`; 28 generating polynomials verbatim in `codes/index.json`), with weight distribution
$$A_0 = 1,\; A_{104} = 46{,}036,\; A_{112} = 115{,}464,\; A_{120} = 247{,}656,\; A_{128} = 88{,}247,\; A_{136} = 26{,}884.$$
Its dual code $C_{238}^\perp$ contains 102 weight-4 codewords, including the 2-petal sunflower centered at coordinate $0$,
$$h_1 = \{0, 49, 96, 108\}, \qquad h_3 = \{0, 79, 156, 191\},$$
and the $+1$-shifted disjoint weight-4 dual codeword $h_2 = \{1, 50, 97, 109\}$:
- **`[234, 16, 104]_2` (8-divisible) & `[233, 16, 103]_2`:** Construction B on $h_1$ — shortening $C_{238}$ at $\{49, 96, 108\}$ forces coordinate $0$ to vanish identically; deleting coordinate $0$ yields the 8-divisible $[234, 16, 104]_2$ code ($A_{104} = 9,072$). Puncturing one further coordinate yields $[233, 16, 103]_2$.
- **`[233, 15, 104]_2` (8-divisible) & `[232, 15, 103]_2`:** Shortening `[234, 16, 104]_2` at coordinate $0$ yields the 8-divisible $[233, 15, 104]_2$ code ($A_{104} = 5,056$). Puncturing one further coordinate yields $[232, 15, 103]_2$.
- **`[234, 18, 102]_2` & `[233, 18, 101]_2`:** Shortening $C_{238}$ at coordinate $0$ and puncturing the weight-3 dual word $\{49, 96, 108\}$ yields even-weight $[234, 18, 102]_2$ (Theorem 1); puncturing one further coordinate yields $[233, 18, 101]_2$.
- **`[231, 18, 100]_2` & `[230, 18, 99]_2`:** Shortening $C_{238}$ at the sunflower center $0$ and puncturing both disjoint weight-3 petals $\{49, 96, 108\} \sqcup \{79, 156, 191\}$ yields even-weight $[231, 18, 100]_2$ (Corollary 2); puncturing one further coordinate yields $[230, 18, 99]_2$.
- **`[233, 17, 102]_2` & `[232, 17, 101]_2`:** Shortening $C_{238}$ at $\{0, 1\}$ and puncturing the weight-3 dual word $\{49, 96, 108\}$ yields even-weight $[233, 17, 102]_2$; puncturing one further coordinate yields $[232, 17, 101]_2$.
- **`[230, 17, 100]_2` & `[229, 17, 99]_2`:** Shortening $C_{238}$ at $\{0, 1\}$ and puncturing the two disjoint weight-3 dual words $\{49, 96, 108\} \sqcup \{50, 97, 109\}$ yields even-weight $[230, 17, 100]_2$; puncturing one further coordinate yields $[229, 17, 99]_2$.

### 2. Disjoint Weight-3 Dual Puncturing of Shortened Extended BCH$(255, 111)$ (2 Codes, $k = 18$)
Let $\overline{\text{BCH}}(255, 111) = [256, 21, 112]_2$ be the extended binary primitive narrow-sense BCH code of designed distance $111$ over $\mathbb{F}_{2^8} = \mathbb{F}_2[x]/(x^8 + x^4 + x^3 + x^2 + 1)$ (`codetables.de`, last modified `2001-01-30`). Shortening at $\{253, 254, 255\}$ gives the **8-divisible** $[253, 18, 112]_2$ code ($A_{112} = 29{,}772$), whose dual contains three pairwise disjoint weight-3 codewords:
$$\{54, 182, 234\}, \qquad \{103, 141, 143\}, \qquad \{146, 176, 242\}.$$
- **`[244, 18, 106]_2` & `[243, 18, 105]_2`:** Puncturing all $9$ coordinates of the union of these three disjoint weight-3 dual codewords guarantees weight loss $\le 6$ and preserves even weight (Theorem 1), yielding $[244, 18, 106]_2$ ($A_{106} = 8,102$, improving the 2001 bound $105 \to 106$). Puncturing one further coordinate yields $[243, 18, 105]_2$ ($A_{105} = 3,506$, breaking the 7-length plateau $n \in [237, 243]$ previously fixed at $d = 104$).

### 3. Punctured Construction-X 2-Quasi-Cyclic Code $[189, 17, 80]_2$ (4 Codes, $k = 17$)
Let $C_{189} = [189, 17, 80]_2$ be the even-weight Construction-X code (`codetables.de`, last modified `2014-03-28`) formed from the nested 2-quasi-cyclic codes $[186, 16, 80]_2 \subset [186, 17, 77]_2$ over $\mathbb{F}_2[x]/(x^{93} + 1)$ (exact generating polynomials in `codes/index.json`; 17th generator $(1^{93} \mid 0^{93})$) with $[3, 1, 3]_2$ repetition tail ($A_{80} = 5{,}208$, $A_{82} = 4{,}836$, next weight $88$):
- **`[184, 17, 76]_2`:** The 5-coordinate set $\{61, 102, 106, 147, 188\}$ is an **odd weight-5 dual codeword** of $C_{189}$ ($G_{189} h^T = 0$). Puncturing it yields the even-weight $[184, 17, 76]_2$ code ($A_{76} = 867$, Theorem 1).
- **`[183, 17, 75]_2`:** Puncturing the 6 body coordinates $\{23, 41, 90, 117, 145, 173\}$ yields $[183, 17, 75]_2$ ($A_{75} = 239$).
- **`[181, 17, 74]_2`:** Puncturing the 8 body coordinates $\{0, 74, 86, 97, 104, 162, 169, 176\}$ yields $[181, 17, 74]_2$ ($A_{74} = 348$).
- **`[180, 17, 73]_2`:** Puncturing the 9 body coordinates $\{29, 65, 105, 113, 133, 141, 168, 169, 182\}$ yields $[180, 17, 73]_2$ ($A_{73} = 153$, improving the 2001 bound $72 \to 73$).

---

## Independent Verification

### 1. Standalone Zero-Dependency Python 3 (Reconstructs All 3 Parents + Exhaustive $2^k - 1$ Check + Mutation Controls)
```bash
python3 verify_gf2_wave4.py
```
Verifies all 18 codes end-to-end in ~2 seconds:
- Reconstructs all 3 parent codes from scratch from their algebraic definitions in `codes/index.json`,
- Checks every dual-codeword parity identity $G h^T = 0$,
- Rebuilds all 18 codes and confirms exact RREF identity against `codes/gf2_n*_k*_d*.txt`,
- Verifies full rank $k$, zero all-zero columns, and exact exhaustive minimum distance $d$, $A_d$, $\max w$, even-weight, and 8-divisibility over all $2^k - 1$ nonzero codewords,
- Runs 3 fail-closed negative mutation controls (one per parent family) confirming that single-bit matrix perturbations are caught.

### 2. Standalone Zero-Dependency C++20 Exhaustive Verifier
```bash
g++ -O3 -std=c++20 verify_exact.cpp -o verify_exact && ./verify_exact
```

### 3. Independent Magma Verification
```bash
magma verify_magma.m
```

---

## References
1. M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, online database [`https://www.codetables.de`](https://www.codetables.de) (all 18 target entries and 3 parent entries queried live on 2026-12-14).
2. F. J. MacWilliams and N. J. A. Sloane, *The Theory of Error-Correcting Codes*, North-Holland, 1977 (Construction B, Construction X, extended BCH codes).
3. M. Grassl and G. White, *New Codes from Chains of Quasi-cyclic Codes*, IEEE ISIT 2005.

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-14T04:21:40Z`
- **Strongest Prior Published Record Checked:** The strongest comparable prior art is Grassl's live codetables.de. I checked 5 of the 18 entries live, and each matches the README's prior lower bound and date exactly: [244,18] LB 105 (2001-01-30), [234,16] LB 103 (2019-04-09, GG construction), [180,17] LB 72 (Chen QC, 2001-01-30), [233,15] LB 103 (2019-04-09), [184,17] LB 75 (2004-11-02, from QC [186,18,76]). Recent record-code preprints work in other parameter ranges: arXiv:2609.37056 covers k≈20–22 and n≈171–201, and arXiv:2010.07278 covers k=21. Searches found no prior [n,k,d] that ties or beats any of the 18 claimed codes.
- **Live External Sources Checked:**
  - https://www.codetables.de/BKLC/BKLC.php?q=2&n=244&k=18 (live: 105–112, last modified 2001-01-30)
  - https://www.codetables.de/BKLC/BKLC.php?q=2&n=234&k=16 (live: 103–108, 2019-04-09)
  - https://www.codetables.de/BKLC/BKLC.php?q=2&n=180&k=17 (live: 72–80, Chen QC, 2001-01-30)
  - https://www.codetables.de/BKLC/BKLC.php?q=2&n=233&k=15 (live: 103–108, 2019-04-09)
  - https://www.codetables.de/BKLC/BKLC.php?q=2&n=184&k=17 (live: 75–82, 2004-11-02)
  - https://arxiv.org/abs/2609.37056 (LLM-guided search for high-distance binary linear codes, 2026; records at k in roughly 20–22, n 171–201)
  - https://arxiv.org/abs/2412.15551 (record-breaking binary linear codes from group codes)
  - https://arxiv.org/abs/2010.07278 (binary Goppa codes, k=21, e.g. [239,21,103])
<!-- VERIFYHASH_PRIOR_ART_END -->

# New Best-Known Ternary Euclidean LCD Codes and Quaternary Hermitian LCD Code (Wave 5)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25155891.svg)](https://doi.org/10.5281/zenodo.25155891)

## Summary

This release provides **7 explicit linear complementary dual (LCD) codes** — **6 ternary Euclidean LCD codes** $[n, k, d]_3$ over $\mathbb{F}_3$ ($23 \le n \le 25$) and **1 quaternary Hermitian LCD code** $[23, 11, 9]_4^H$ over $\mathbb{F}_4 = \mathbb{F}_2[\omega]/(\omega^2 + \omega + 1)$ — that strictly improve the best-known lower bounds on $d_3(n, k)$ and $d_4^H(n, k)$ against all published tables through 2026, including Li, Shi, and Liu (2024), Araya and Harada (2024, Table 6), An, Hong, Kim, and Lim (2026), Abdukhalikov, Ho, and Shat (2026), and Karabakla and Özkaya (2026):

- **4 previously open parameters closed to exact optimality:**
  - **`[23, 11, 8]_3`** — determines **$d_3(23, 11) = 8$** (previously `7-8`; resolves the first open case of the Corollary of Li, Shi, and Liu, 2024, proving $d_3(23, 11) \le 8 < d_{\text{linear}}(23, 11) = 9$).
  - **`[24, 8, 11]_3`** — determines **$d_3(24, 8) = 11$** (previously `10-11`; attains the exact linear upper bound $d_{\text{linear}}(24, 8) = 11$ in Grassl's `codetables.de`).
  - **`[24, 12, 8]_3`** — determines **$d_3(24, 12) = 8$** (previously `7-8`; resolves the second open case of the Corollary of Li, Shi, and Liu, 2024, proving $d_3(24, 12) \le 8 < d_{\text{linear}}(24, 12) = 9$, also matching the ternary LCD LP upper bound of Karabakla and Özkaya, 2026).
  - **`[23, 11, 9]_4^H`** — determines **$d_4^H(23, 11) = 9$** (previously `8-9` in Araya and Harada, 2024, Table 6; attains the exact linear upper bound $d_{\text{linear}}(23, 11) = 9$ in Grassl's `codetables.de`).
- **3 additional open ternary LCD lower bounds strictly improved by $+1$:**
  - **`[24, 11, 8]_3`** (`8-9`, previously `7-9`).
  - **`[25, 10, 10]_3`** (`10-11`, previously `9-11`; attains $d_{\text{BKLC}}(25, 10) = 10$).
  - **`[25, 12, 8]_3`** (`8-9`, previously `7-9`).
- **Maximal-Entanglement Quantum Coding Corollary:** Every Euclidean LCD $[n, k, d]_3$ code yields a maximal-entanglement qutrit entanglement-assisted quantum error-correcting code (EAQECC) $[[n, k, d; n-k]]_3$, and every quaternary Hermitian LCD $[n, k, d]_4^H$ code yields a maximal-entanglement binary EAQECC $[[n, k, d; n-k]]_2$ (Guenda, Jitman, and Gulliver, 2018). In particular, `[23, 11, 9]_4^H` induces **`[[23, 11, 9; 12]]_2`**, which strictly improves **`[[23, 11, 8; 12]]_2`** in Table IV of Li, Ezerman, Li, Ling, and Sun (2026) at identical $(n, k, c) = (23, 11, 12)$ by $d + 1$.

> **Mathematical Context:** By the equivalence theorem of Carlet, Mesnager, Tang, Qi, and Pellikaan (2018), every linear code over $\mathbb{F}_q$ ($q \ge 4$) is monomially equivalent to a Euclidean LCD code, and every linear code over $\mathbb{F}_{q^2}$ ($q \ge 3$) is monomially equivalent to a Hermitian LCD code. Consequently, binary Euclidean ($q=2$), **ternary Euclidean ($q=3$)**, and **quaternary Hermitian ($q^2=4$)** LCD codes are the exact three finite-field regimes where the LCD condition $\dim(C \cap C^\perp) = 0$ is algebraically nontrivial and can strictly restrict the largest achievable minimum distance — exemplified here by $d_3(23, 11) = d_3(24, 12) = 8 < 9 = d_{\text{linear}}$.

---

## Main Results: Comparison Against Published Bounds

All parameters, Gram ranks/determinants, and minimum-weight counts below are generated programmatically from [`codes/index.json`](codes/index.json) and independently verified by exhaustive enumeration of all $q^k$ codewords in [`verify_lcd_gf3_gf4_wave5.py`](verify_lcd_gf3_gf4_wave5.py).

### Ternary Euclidean LCD Codes ($\mathbb{F}_3$, $23 \le n \le 25$)

| Explicit Code $[n, k, d]_3$ | Prior Bound (2024–2026) | Updated $d_3(n, k)$ | Linear `codetables.de` | $A_d$ (Proj.) | $\operatorname{rank}(G G^T)$ (`det`) | Induced EAQECC | Generator Matrix |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `[23, 11, 8]_3` | `7-8` | **8 (Optimal; attains LCD UB)** | `9` | `308` (`154`) | `11/11` (`det=1`) | `[[23, 11, 8; 12]]_3` | [`lcd3_23_11_8.txt`](codes/lcd3_23_11_8.txt) |
| `[24, 8, 11]_3` | `10-11` | **11 (Optimal; attains linear UB)** | `11` | `208` (`104`) | `8/8` (`det=1`) | `[[24, 8, 11; 16]]_3` | [`lcd3_24_8_11.txt`](codes/lcd3_24_8_11.txt) |
| `[24, 11, 8]_3` | `7-9` | **8-9** (+1) | `9` | `146` (`73`) | `11/11` (`det=2`) | `[[24, 11, 8; 13]]_3` | [`lcd3_24_11_8.txt`](codes/lcd3_24_11_8.txt) |
| `[24, 12, 8]_3` | `7-8` | **8 (Optimal; attains LCD UB)** | `9` | `468` (`234`) | `12/12` (`det=1`) | `[[24, 12, 8; 12]]_3` | [`lcd3_24_12_8.txt`](codes/lcd3_24_12_8.txt) |
| `[25, 10, 10]_3` | `9-11` | **10-11** (+1) | `10-11` | `362` (`181`) | `10/10` (`det=1`) | `[[25, 10, 10; 15]]_3` | [`lcd3_25_10_10.txt`](codes/lcd3_25_10_10.txt) |
| `[25, 12, 8]_3` | `7-9` | **8-9** (+1) | `9` | `192` (`96`) | `12/12` (`det=2`) | `[[25, 12, 8; 13]]_3` | [`lcd3_25_12_8.txt`](codes/lcd3_25_12_8.txt) |

### Quaternary Hermitian LCD Code ($\mathbb{F}_4$, $n = 23$)

| Explicit Code $[n, k, d]_4^H$ | Prior Bound (AH24 Table 6) | Updated $d_4^H(n, k)$ | Linear `codetables.de` | $A_d$ (Proj.) | $\operatorname{rank}(G G^\dagger)$ (`det`) | Induced EAQECC | Generator Matrix |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `[23, 11, 9]_4^H` | `8-9` | **9 (Optimal; attains linear UB)** | `9` | `957` (`319`) | `11/11` (`det=1`) | `[[23, 11, 9; 12]]_2` | [`hlcd4_23_11_9.txt`](codes/hlcd4_23_11_9.txt) |

*Notes:*
- Ternary prior bounds reflect Li, Shi, and Liu (2024, Table 8 and companion database `ahu-coding.github.io/code1/`), cross-checked against An, Hong, Kim, and Lim (2026) and Karabakla and Özkaya (2026, `karabakla/code_search`).
- For `(23, 11)` and `(24, 12)` over $\mathbb{F}_3$, Li, Shi, and Liu (2024, Corollary) proved $d_3(23, 11) \le 8$ and $d_3(24, 12) \le 8$ from $d_3(19, 7) = d_3(20, 8) = 8$ (Araya, Harada, and Saito, 2021, Table 7); thus our explicit `[23, 11, 8]_3` and `[24, 12, 8]_3` codes settle both parameters to exact optimality despite $d_{\text{linear}} = 9$.
- For `[24, 8, 11]_3` and `[23, 11, 9]_4^H`, optimality follows from attaining the exact linear-code upper bound $d_{\text{linear}}(n, k)$ in Grassl's `codetables.de`. No global optimality claim is made for `[24, 11, 8]_3`, `[25, 10, 10]_3`, or `[25, 12, 8]_3`, whose upper bounds remain higher.
- For $\mathbb{F}_4 = \mathbb{F}_2[\omega]/(\omega^2 + \omega + 1)$, generator matrices encode elements as `0` $= 0$, `1` $= 1$, `2` $= \omega$, `3` $= \omega^2$, with Hermitian conjugation $x \mapsto x^2$ swapping `2` $\leftrightarrow$ `3`. Every matrix is in systematic form $G = [I_k \mid A]$ with zero zero-columns.

---

## Exact Weight Enumerators

Every weight distribution below was computed by exhaustive enumeration over all $q^k$ codewords ($3^k \in [6{,}561,\; 531{,}441]$ for ternary; $4^{11} = 4{,}194{,}304$ for quaternary):

- **`[23, 11, 8]_3`** (`lcd3_23_11_8`): $A_{0} = 1$, $A_{8} = 308$, $A_{9} = 902$, $A_{10} = 2288$, $A_{11} = 4994$, $A_{12} = 10098$, $A_{13} = 17930$, $A_{14} = 25212$, $A_{15} = 30558$, $A_{16} = 29898$, $A_{17} = 24970$, $A_{18} = 16566$, $A_{19} = 8536$, $A_{20} = 3784$, $A_{21} = 924$, $A_{22} = 154$, $A_{23} = 24$.
- **`[24, 8, 11]_3`** (`lcd3_24_8_11`): $A_{0} = 1$, $A_{11} = 208$, $A_{12} = 304$, $A_{13} = 496$, $A_{14} = 592$, $A_{15} = 1072$, $A_{16} = 1072$, $A_{17} = 1072$, $A_{18} = 816$, $A_{19} = 544$, $A_{20} = 288$, $A_{21} = 48$, $A_{22} = 48$.
- **`[24, 11, 8]_3`** (`lcd3_24_11_8`): $A_{0} = 1$, $A_{8} = 146$, $A_{9} = 452$, $A_{10} = 1272$, $A_{11} = 3164$, $A_{12} = 7018$, $A_{13} = 12686$, $A_{14} = 20128$, $A_{15} = 26934$, $A_{16} = 30450$, $A_{17} = 28306$, $A_{18} = 21960$, $A_{19} = 14160$, $A_{20} = 6940$, $A_{21} = 2672$, $A_{22} = 724$, $A_{23} = 122$, $A_{24} = 12$.
- **`[24, 12, 8]_3`** (`lcd3_24_12_8`): $A_{0} = 1$, $A_{8} = 468$, $A_{9} = 1488$, $A_{10} = 3588$, $A_{11} = 9816$, $A_{12} = 20172$, $A_{13} = 38304$, $A_{14} = 60792$, $A_{15} = 82000$, $A_{16} = 90252$, $A_{17} = 84096$, $A_{18} = 66260$, $A_{19} = 42744$, $A_{20} = 21252$, $A_{21} = 7680$, $A_{22} = 2016$, $A_{23} = 480$, $A_{24} = 32$.
- **`[25, 10, 10]_3`** (`lcd3_25_10_10`): $A_{0} = 1$, $A_{10} = 362$, $A_{11} = 760$, $A_{12} = 1470$, $A_{13} = 2690$, $A_{14} = 5110$, $A_{15} = 7510$, $A_{16} = 9510$, $A_{17} = 9810$, $A_{18} = 8690$, $A_{19} = 6520$, $A_{20} = 3914$, $A_{21} = 1830$, $A_{22} = 670$, $A_{23} = 170$, $A_{24} = 20$, $A_{25} = 12$.
- **`[25, 12, 8]_3`** (`lcd3_25_12_8`): $A_{0} = 1$, $A_{8} = 192$, $A_{9} = 726$, $A_{10} = 2154$, $A_{11} = 5834$, $A_{12} = 12914$, $A_{13} = 26862$, $A_{14} = 45760$, $A_{15} = 67460$, $A_{16} = 83964$, $A_{17} = 88938$, $A_{18} = 78752$, $A_{19} = 58308$, $A_{20} = 35092$, $A_{21} = 16552$, $A_{22} = 6078$, $A_{23} = 1574$, $A_{24} = 256$, $A_{25} = 24$.
- **`[23, 11, 9]_4^H`** (`hlcd4_23_11_9`): $A_{0} = 1$, $A_{9} = 957$, $A_{10} = 5709$, $A_{11} = 13563$, $A_{12} = 39435$, $A_{13} = 109560$, $A_{14} = 237600$, $A_{15} = 419496$, $A_{16} = 621753$, $A_{17} = 782925$, $A_{18} = 775533$, $A_{19} = 611523$, $A_{20} = 372075$, $A_{21} = 154638$, $A_{22} = 44022$, $A_{23} = 5514$.

---

## Independent Verification

### 1. Zero-Dependency Python 3 Exhaustive Verifier

```bash
python3 verify_lcd_gf3_gf4_wave5.py
```

The verifier independently loads every generator matrix from [`codes/`](codes/), confirms systematic form $G = [I_k \mid A]$, zero zero-columns, full rank $\operatorname{rank}(G) = k$, nonsingular Gram matrix ($G G^T$ over $\mathbb{F}_3$ or $G G^\dagger$ over $\mathbb{F}_4$) and exact determinant, enumerates all $q^k$ codewords to verify the complete weight enumerator against [`codes/index.json`](codes/index.json), and executes negative mutation controls confirming that perturbed matrices are rejected.

### 2. Independent Magma Verification Script

An independent Magma verification script is provided in [`codes/verify_magma.m`](codes/verify_magma.m):

```bash
magma codes/verify_magma.m
```

### 3. Integrity Check

```bash
sha256sum -c SHA256SUMS
```

---

## References

1. J. L. Massey, *Linear codes with complementary duals*, Discrete Mathematics, 106/107:337–342, 1992.
2. C. Carlet and S. Guilley, *Complementary dual codes for counter-measures to side-channel attacks*, Advances in Mathematics of Communications, 10(1):131–150, 2016.
3. C. Carlet, S. Mesnager, C. Tang, Y. Qi, and R. Pellikaan, *Linear codes over $\mathbb{F}_q$ are equivalent to LCD codes for $q > 3$*, IEEE Transactions on Information Theory, 64(4):3010–3017, 2018.
4. K. Guenda, S. Jitman, and T. A. Gulliver, *Constructions of good entanglement-assisted quantum error correcting codes*, Designs, Codes and Cryptography, 86(1):121–136, 2018.
5. M. Araya, M. Harada, and K. Saito, *On the minimum weights of binary LCD codes and ternary LCD codes*, Finite Fields and Their Applications, 76:101925, 2021 (arXiv:1908.08661).
6. M. Araya and M. Harada, *On the minimum weights of quaternary Hermitian LCD codes*, Cryptography and Communications, 16(6):1539–1558, 2024. DOI: `10.1007/s12095-024-00733-y`. (Table 6.)
7. S. Li, M. Shi, and H. Liu, *Several constructions of optimal LCD codes over small finite fields*, Cryptography and Communications, 16(4):779–800, 2024 (arXiv:2206.04936; database: `https://ahu-coding.github.io/code1/`).
8. J. An, J.-H. Hong, J.-L. Kim, and H. Lim, *Shortest LCD embeddings of binary, ternary and quaternary linear codes*, arXiv:2601.20600, 2026.
9. E. Karabakla and B. Özkaya, *Extended LP bound for LCD codes and new binary and ternary LCD codes*, Applicable Algebra in Engineering, Communication and Computing, 2026 (companion database: `github.com/karabakla/code_search`).
10. K. Abdukhalikov, D. Ho, and R. M. Shat, *New distance bounds for one-generator quasi-cyclic codes with applications to Hermitian LCD codes and entanglement-assisted quantum codes*, arXiv:2609.31300v1, September 2026.
11. Y. Li, M. F. Ezerman, S. Li, S. Ling, and Z. Sun, *Generalized extended codes with applications in entanglement-assisted qubit and qutrit codes*, arXiv:2607.02170, July 2026. (Table IV.)
12. M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, `https://www.codetables.de/` (accessed December 2026).

---

## License

MIT License. See [`LICENSE`](LICENSE).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-13T13:36:48Z`
- **Strongest Prior Published Record Checked:** Ternary: Li, Shi, Liu (2024, Cryptogr. Commun. 16:779-800, arXiv:2206.04936), Table 8 and Corollary 5.8. Its bounds are d3(23,11)=7-8, d3(24,8)=10-11, d3(24,11)=7-9, d3(24,12)=7-8, d3(25,10)=9-11, d3(25,12)=7-9. An-Hong-Kim-Lim (arXiv:2601.20600) does not touch these parameters. Quaternary Hermitian: d4^H(23,11)=8-9, from Ishizuka (arXiv:2207.00801, Table 2) and the Araya-Harada Table 6 used by Abdukhalikov-Ho-Shat (arXiv:2609.31300). The best known code is [23,11,8]_4^H (shortened [30,18,8] code, arXiv:2010.10166). EAQECC: [[23,11,8;12]]_2 (Li-Ezerman-Li-Ling-Sun, arXiv:2607.02170, Table IV No. 61). No published source I found ties or beats any of the 7 claimed codes.
- **Live External Sources Checked:**
  - https://arxiv.org/pdf/2206.04936 (Li, Shi, Liu 2024): Table 8 gives d3(23,11)=7-8, d3(24,8)=10-11, d3(24,11)=7-9, d3(24,12)=7-8, d3(25,10)=9-11, d3(25,12)=7-9; Corollary 5.8 proves d3(23,11), d3(24,12) <= 8. All match the README.
  - https://www.arxiv.org/pdf/2601.20600 (An, Hong, Kim, Lim 2026): Table 1 has new ternary codes [23,4,14], [23,5,12], [24,6,12], [25,5,14] and the F4 code [21,10,8]. None of these overlap the claimed parameters.
  - https://arxiv.org/pdf/2012.12093 (Lu et al., Optimal ternary LCD codes): its tables only cover n <= 20.
  - https://arxiv.org/pdf/2207.00801 (Ishizuka, Construction of quaternary Hermitian LCD codes): Table 2 gives d4^H(23,11)=8-9, consistent with the README.
  - https://arxiv.org/pdf/2609.31300 (Abdukhalikov, Ho, Shat 2026): Table 3 improvements are [26,12,10], [26,13,9], [30,15,10], [21,7,11], [27,7,15], [27,9,13]. There is no [23,11] entry. It uses Araya-Harada Table 6 as its baseline.
  - https://arxiv.org/abs/2603.15071 (Abdukhalikov, Ho 2026): Hermitian LCD [22,10,9]_4 only, not (23,11).
  - https://arxiv.org/pdf/2607.02170 (Li, Ezerman, Li, Ling, Sun 2026): Table IV entry No. 61 is [[23,11,8;12]]_2, confirmed.
  - https://arxiv.org/pdf/2610.30561 (Ishizuka 2026, classification): covers ternary n<=15 and quaternary Hermitian n<=13 only.
<!-- VERIFYHASH_PRIOR_ART_END -->

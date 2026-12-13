# Five New High-Distance ($d^{\perp} \in \{9, 11\}$) Quaternary Hermitian Self-Orthogonal Codes Improving Open CRSS Stabilizer Bounds

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25156258.svg)](https://doi.org/10.5281/zenodo.25156258)

This release presents **five new explicit $\mathbb{F}_4$-linear Hermitian self-orthogonal codes** $C \subseteq C^{\perp_H}$ over $\mathbb{F}_4 = \mathbb{F}_2[\omega]/(\omega^2 + \omega + 1)$ — `[57, 22]_4` ($d^\perp = 11$) and `[96, 21]_4`, `[101, 22]_4`, `[107, 22]_4`, `[121, 23]_4` ($d^\perp = 9$) — whose pure Calderbank–Rains–Shor–Sloane (CRSS) binary stabilizer corollaries `[[57, 13, 11]]_2`, `[[96, 54, 9]]_2`, `[[101, 57, 9]]_2`, `[[107, 63, 9]]_2`, and `[[121, 75, 9]]_2` strictly improve **all** of the following benchmarks simultaneously: (i) Markus Grassl's live online tables (`codetables.de`, table footer `Last change: 10.06.2024`, accessed 2026-12-13), (ii) Liangdong Lu et al. (`arXiv:2610.36700`, October 2026), (iii) Marin Girard's November 2026 table update (`arXiv:2611.08744`, including all 192 explicit codes and 1,873 raised entries), and (iv) the prior VerifyHash high-distance HSO release (`DOI 10.5281/zenodo.25148829`).

Together with three net-new propagation corollaries disjoint from all prior literature (`[[58, 13, >=11]]_2` and `[[59, 13, >=11]]_2` by lengthening of `[[57, 13, 11]]_2`, and `[[96, 53, >=9]]_2` by subcode restriction of the isolated code `[[96, 54, 9]]_2`), these five explicit codes raise **8 open entries** in the binary quantum stabilizer code tables. Every code is supplied in both compact quasi-cyclic / bordered-row polynomial form and explicit $m \times n$ generator matrix form in [`codes/`](codes/) and [`codes/index.json`](codes/index.json), together with explicit minimum-weight dual witness codewords $v^* \in C^{\perp_H} \setminus C$, a zero-dependency Python verifier ([`verify_hso_codes.py`](verify_hso_codes.py)), a standalone exact C++20 parity-check verifier ([`verify_dperp_exact.cpp`](verify_dperp_exact.cpp)), and an independent Magma CAS script ([`verify_magma.m`](verify_magma.m)).

## Mathematical Setting

Let $\mathbb{F}_4 = \{0, 1, \omega, \omega^2\}$ with $\omega^2 + \omega + 1 = 0$ and Frobenius conjugation $\bar{x} = x^2$. The Hermitian inner product on $\mathbb{F}_4^n$ is

$$\langle u, v \rangle_H = \sum_{j=0}^{n-1} u_j \bar{v}_j = \sum_{j=0}^{n-1} u_j v_j^2.$$

A linear $[n, m]_4$ code $C$ with full-rank generator matrix $G \in \mathbb{F}_4^{m \times n}$ is **Hermitian self-orthogonal** ($C \subseteq C^{\perp_H}$) if and only if $G G^\dagger = 0_{m \times m}$, where $(G^\dagger)_{j,i} = G_{i,j}^2$. By Theorem 2 of Calderbank, Rains, Shor, and Sloane (1998), any $\mathbb{F}_4$-linear Hermitian self-orthogonal $[n, m]_4$ code $C$ with $d(C^{\perp_H}) = d^\perp$ yields a **pure** binary stabilizer code with parameters $[[n, n - 2m, d^\perp]]_2$. Because every codeword $c \in C \subseteq C^{\perp_H}$ satisfies $\langle c, c \rangle_H = \operatorname{wt}(c) \bmod 2 = 0$, every codeword of $C$ has **even** Hamming weight; since $d(C^{\perp_H}) \in \{9, 11\}$ is odd for all five codes in this release, strict purity $d(C) \ge d(C^{\perp_H}) + 1 > d(C^{\perp_H})$ holds unconditionally.

## Summary of New Verified Records

All metrics below are generated directly from [`codes/index.json`](codes/index.json) and verified independently by [`verify_hso_codes.py`](verify_hso_codes.py) and [`verify_dperp_exact.cpp`](verify_dperp_exact.cpp).

| Code ID | Primal HSO $C$ | Hermitian Dual $C^{\perp_H}$ | CRSS Corollary | Live `codetables.de` Prior Bound | Girard (Nov 2026) | Lu et al. (Oct 2026) | Gain |
|---|---|---|---|---|---|---|---|
| `hso_57_22_dperp11` | `[57, 22]_4` ($d \ge 12$) | `[57, 35, 11]_4` | `[[57, 13, 11]]_2` | `10–16` | None (open) | `9` (prop.) | `+1` |
| `hso_96_21_dperp9` | `[96, 21]_4` ($d \ge 10$) | `[96, 75, 9]_4` | `[[96, 54, 9]]_2` | `8–14` | None (open) | None (open) | `+1` |
| `hso_101_22_dperp9` | `[101, 22]_4` ($d \ge 10$) | `[101, 79, 9]_4` | `[[101, 57, 9]]_2` | `8–14` | None (open) | None (open) | `+1` |
| `hso_107_22_dperp9` | `[107, 22]_4` ($d \ge 10$) | `[107, 85, 9]_4` | `[[107, 63, 9]]_2` | `8–14` | None (open) | None (open) | `+1` |
| `hso_121_23_dperp9` | `[121, 23]_4` ($d \ge 10$) | `[121, 98, 9]_4` | `[[121, 75, 9]]_2` | `8–14` | None (open) | None (open) | `+1` |

### Prior-Art Comparison and Net-New Propagation Corollaries

- **Primary baseline:** Markus Grassl, *Bounds on the minimum distance of linear codes and quantum codes* (`https://www.codetables.de/QECC/`, table footer `Last change: 10.06.2024`, accessed 2026-12-13).
- **2026 literature cross-checks:** Every primary code and propagation corollary listed here was cross-checked against all 192 explicit codes and 1,873 raised table entries in Marin Girard, *Random encoders and expurgation improve 1,873 entries of the Grassl qubit code tables* (`arXiv:2611.08744`, November 2026), against all certified and propagated entries in Liangdong Lu et al., *Ancestor Lifting of Quasi-Cyclic Additive Codes and Certified Quantum Codes* (`arXiv:2610.36700`, October 2026), and against the prior VerifyHash high-distance HSO release (`DOI 10.5281/zenodo.25148829`, which established `[[56, 12, 11]]_2`, `[[57, 12, >=11]]_2`, `[[58, 12, >=11]]_2`, and `[[99, 55, 9]]_2`).
- **Net-new lengthening corollaries from `[[57, 13, 11]]_2`:** Applying stabilizer lengthening $[[n, k, d]]_2 \to [[n+1, k, \ge d]]_2$ (Theorem 6(a) of Calderbank–Rains–Shor–Sloane, 1998) raises `[[58, 13, >=11]]_2` (live `codetables.de` `10–16`, Girard: open, Lu et al.: `10`) and `[[59, 13, >=11]]_2` (live `codetables.de` `10–17`, Girard: open, Lu et al.: `10`). All three entries sit strictly below Girard's shortest $d = 11$ length ($n = 60$) and at strictly higher dimension ($k = 13$) than `[[56, 12, 11]]_2` (`DOI 10.5281/zenodo.25148829`).
- **Isolated record & subcode corollary for `[[96, 54, 9]]_2`:** Both neighboring diagonal entries `[[95, 53]]_2` (`8–14`) and `[[97, 55]]_2` (`8–14`) remain at lower bound `8` across `codetables.de`, Girard (2026), and Lu et al. (2026). Stabilizer subcode restriction $[[n, k, d]]_2 \to [[n, k-1, \ge d]]_2$ yields one additional net-new entry `[[96, 53, >=9]]_2` (prior `8–14`, open in Girard and Lu et al.).
- **Diagonal context for `n = 101, 107, 121`:** On `codetables.de` combined with Girard (2026), diagonal neighbors reach distance `9` at `(100, 56)`, `(102, 58)`, `(106, 62)`, `(108, 64)`, `(120, 74)`, and `(122, 76)`, whereas `(101, 57)`, `(107, 63)`, and `(121, 75)` all remained at lower bound `8` because stabilizer shortening does not hold unconditionally.
- **No global-optimality claim:** All five achieved dual distances strictly improve the best-known lower bounds while remaining below the published upper bounds (`codetables.de`).

## Explicit Code Specifications

### `hso_57_22_dperp11` — `[57, 22]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 11`)

- **Structure:** 2-generator bordered quasi-cyclic (l=5, m0=11, border_rows=0, border_cols=2, twist=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{22 \times 22}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 22$
- **Hermitian dual minimum distance:** $d(C^{\perp_H}) = 11$ (strictly pure by parity: $d(C) \ge 12 > 11$)
- **CRSS stabilizer corollary:** pure `[[57, 13, 11]]_2` code (improves `codetables.de` lower bound `10` to `11`; upper bound `16`)
- **Matrix file:** [`codes/hso_57_22_dperp11.txt`](codes/hso_57_22_dperp11.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{11} - 1)$:**
  - $a_{0}(x) = 1$
  - $a_{1}(x) = 0$
  - $a_{2}(x) = 1 + x^2 + w^2*x^3 + w^2*x^4 + w^2*x^5 + x^7 + x^9 + w^2*x^10$
  - $a_{3}(x) = 1 + x + w*x^2 + w*x^3 + x^4 + w^2*x^5 + w*x^6 + w*x^7 + w^2*x^10$
  - $a_{4}(x) = w + w*x + w*x^2 + w^2*x^4 + w^2*x^5 + x^6 + x^7 + w*x^8 + x^9 + x^10$
  - $b_{0}(x) = 0$
  - $b_{1}(x) = 1$
  - $b_{2}(x) = w*x + w^2*x^2 + w*x^3 + w*x^4 + w^2*x^5 + x^7 + x^9 + w^2*x^10$
  - $b_{3}(x) = 1 + w*x + w*x^3 + w*x^4 + x^6 + w*x^8 + w^2*x^10$
  - $b_{4}(x) = w + x + w^2*x^2 + w*x^3 + w^2*x^4 + w*x^5 + w*x^6 + w*x^7 + w^2*x^9 + w^2*x^10$
  - Border column #1 (col `55`): generator-block scalars `[1, 1]` (each repeated $11$ times); border-row entries `[none]`
  - Border column #2 (col `56`): generator-block scalars `[1, w]` (each repeated $11$ times); border-row entries `[none]`
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `11`): `(1: 1), (4: 1), (9: w), (18: w), (20: 1), (21: w^2), (24: w), (28: 1), (33: 1), (34: w), (37: 1)`

### `hso_96_21_dperp9` — `[96, 21]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 9`)

- **Structure:** 1-generator double-bordered-row bordered quasi-cyclic (l=5, m0=19, border_rows=2, border_cols=1, twist=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{21 \times 21}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 21$
- **Hermitian dual minimum distance:** $d(C^{\perp_H}) = 9$ (strictly pure by parity: $d(C) \ge 10 > 9$)
- **CRSS stabilizer corollary:** pure `[[96, 54, 9]]_2` code (improves `codetables.de` lower bound `8` to `9`; upper bound `14`)
- **Matrix file:** [`codes/hso_96_21_dperp9.txt`](codes/hso_96_21_dperp9.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{19} - 1)$:**
  - $a_{0}(x) = 1$
  - $a_{1}(x) = w^2 + w^2*x + x^2 + w*x^3 + x^5 + w*x^7 + x^9 + w^2*x^11 + w*x^12 + x^13 + x^16 + x^17$
  - $a_{2}(x) = w*x + w*x^3 + x^4 + w^2*x^5 + w*x^6 + w^2*x^8 + w^2*x^10 + w^2*x^11 + x^13 + w^2*x^14 + w*x^15 + w^2*x^18$
  - $a_{3}(x) = w^2 + x^2 + w*x^5 + w*x^7 + x^8 + x^9 + w^2*x^10 + w^2*x^12 + x^13 + w*x^14 + w^2*x^15 + w*x^16 + w*x^18$
  - $a_{4}(x) = 1 + x + w^2*x^3 + w^2*x^4 + x^6 + w*x^7 + x^8 + w^2*x^10 + w^2*x^11 + x^13 + w*x^15 + x^16 + w^2*x^17 + w*x^18$
  - Border row #1 (row `19`): constant block scalars `[0, 0, 1, w, 1]` (each repeated $19$ times); border-column entries `[1]`
  - Border row #2 (row `20`): constant block scalars `[w, w^2, 1, w, 0]` (each repeated $19$ times); border-column entries `[0]`
  - Border column #1 (col `95`): generator-block scalars `[0]` (each repeated $19$ times); border-row entries `[1, 0]`
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `9`): `(2: w), (5: 1), (8: 1), (16: 1), (51: 1), (55: w), (64: w), (82: w^2), (91: 1)`

### `hso_101_22_dperp9` — `[101, 22]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 9`)

- **Structure:** 2-generator bordered quasi-cyclic (l=9, m0=11, border_rows=0, border_cols=2, twist=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{22 \times 22}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 22$
- **Hermitian dual minimum distance:** $d(C^{\perp_H}) = 9$ (strictly pure by parity: $d(C) \ge 10 > 9$)
- **CRSS stabilizer corollary:** pure `[[101, 57, 9]]_2` code (improves `codetables.de` lower bound `8` to `9`; upper bound `14`)
- **Matrix file:** [`codes/hso_101_22_dperp9.txt`](codes/hso_101_22_dperp9.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{11} - 1)$:**
  - $a_{0}(x) = 1$
  - $a_{1}(x) = 0$
  - $a_{2}(x) = 1 + x + w*x^3 + w*x^4 + w^2*x^6 + x^7 + w*x^8 + w*x^9$
  - $a_{3}(x) = 1 + x + w^2*x^2 + w*x^3 + w*x^4 + w^2*x^5 + w*x^8$
  - $a_{4}(x) = w + w*x + w^2*x^2 + w*x^3 + x^5 + w*x^7 + w*x^9 + x^10$
  - $a_{5}(x) = w*x + w*x^3 + x^4 + w*x^5 + w^2*x^7 + w^2*x^8 + x^10$
  - $a_{6}(x) = w^2 + x^3 + x^4 + w*x^5 + w*x^6 + w^2*x^7 + w*x^9 + x^10$
  - $a_{7}(x) = 1 + w*x + x^2 + x^3 + w^2*x^4 + w*x^6 + w*x^7 + w^2*x^8 + w*x^10$
  - $a_{8}(x) = 1 + x + x^2 + w*x^3 + w*x^5 + x^6 + w^2*x^7 + w*x^8 + x^10$
  - $b_{0}(x) = 0$
  - $b_{1}(x) = 1$
  - $b_{2}(x) = w + x + x^2 + x^3 + w*x^4 + x^5 + w*x^6 + w^2*x^7 + x^8 + w^2*x^9 + x^10$
  - $b_{3}(x) = w^2 + w^2*x^2 + x^3 + w*x^4 + x^5 + w^2*x^6 + w^2*x^8 + w*x^9$
  - $b_{4}(x) = w^2 + x + w*x^3 + w^2*x^4 + x^5 + w^2*x^6 + w^2*x^7 + w*x^9$
  - $b_{5}(x) = 1 + x + x^2 + w*x^4 + w^2*x^5 + w*x^6 + x^7 + x^8 + w*x^10$
  - $b_{6}(x) = w^2*x + x^5 + w*x^6 + x^7 + x^8 + x^9$
  - $b_{7}(x) = 1 + x^2 + w*x^3 + w^2*x^4 + x^5 + x^7 + w*x^8 + w^2*x^9 + w^2*x^10$
  - $b_{8}(x) = 1 + w*x + w*x^2 + w^2*x^3 + w*x^4 + w^2*x^5 + x^6 + w^2*x^7 + w^2*x^9$
  - Border column #1 (col `99`): generator-block scalars `[1, 0]` (each repeated $11$ times); border-row entries `[none]`
  - Border column #2 (col `100`): generator-block scalars `[0, 1]` (each repeated $11$ times); border-row entries `[none]`
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `9`): `(12: w^2), (25: 1), (26: w), (29: w), (48: w^2), (57: w), (65: 1), (66: w), (85: 1)`

### `hso_107_22_dperp9` — `[107, 22]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 9`)

- **Structure:** 1-generator bordered-row bordered quasi-cyclic (l=5, m0=21, border_rows=1, border_cols=2, twist=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{22 \times 22}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 22$
- **Hermitian dual minimum distance:** $d(C^{\perp_H}) = 9$ (strictly pure by parity: $d(C) \ge 10 > 9$)
- **CRSS stabilizer corollary:** pure `[[107, 63, 9]]_2` code (improves `codetables.de` lower bound `8` to `9`; upper bound `14`)
- **Matrix file:** [`codes/hso_107_22_dperp9.txt`](codes/hso_107_22_dperp9.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{21} - 1)$:**
  - $a_{0}(x) = 1$
  - $a_{1}(x) = w^2 + w^2*x^2 + w^2*x^3 + w*x^4 + w*x^6 + w*x^7 + x^8 + x^11 + x^12 + w^2*x^13 + w*x^14 + w*x^15 + w*x^16 + w^2*x^18 + w^2*x^19 + w*x^20$
  - $a_{2}(x) = 1 + w*x + x^2 + x^3 + x^6 + x^7 + w^2*x^9 + w*x^10 + w*x^11 + x^12 + x^15 + w^2*x^17 + w*x^18 + x^19 + w*x^20$
  - $a_{3}(x) = w^2 + x + w*x^4 + w*x^5 + w^2*x^7 + w*x^8 + x^10 + w^2*x^11 + w*x^12 + x^13 + x^14 + w^2*x^15 + w^2*x^17 + x^18 + x^20$
  - $a_{4}(x) = w + w^2*x + w*x^3 + w^2*x^4 + w*x^5 + x^7 + w*x^8 + w^2*x^11 + w*x^12 + w^2*x^15 + w*x^16 + w*x^17 + x^18 + w^2*x^19 + x^20$
  - Border row #1 (row `21`): constant block scalars `[0, 1, 0, w, w^2]` (each repeated $21$ times); border-column entries `[0, 1]`
  - Border column #1 (col `105`): generator-block scalars `[1]` (each repeated $21$ times); border-row entries `[0]`
  - Border column #2 (col `106`): generator-block scalars `[1]` (each repeated $21$ times); border-row entries `[1]`
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `9`): `(3: 1), (9: 1), (29: 1), (30: 1), (76: w^2), (78: w^2), (87: w^2), (94: 1), (96: w)`

### `hso_121_23_dperp9` — `[121, 23]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 9`)

- **Structure:** 2-generator bordered-row quasi-cyclic (l=11, m0=11, border_rows=1, border_cols=0, twist=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{23 \times 23}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 23$
- **Hermitian dual minimum distance:** $d(C^{\perp_H}) = 9$ (strictly pure by parity: $d(C) \ge 10 > 9$)
- **CRSS stabilizer corollary:** pure `[[121, 75, 9]]_2` code (improves `codetables.de` lower bound `8` to `9`; upper bound `14`)
- **Matrix file:** [`codes/hso_121_23_dperp9.txt`](codes/hso_121_23_dperp9.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{11} - 1)$:**
  - $a_{0}(x) = 1$
  - $a_{1}(x) = 0$
  - $a_{2}(x) = 1 + x + x^2 + w^2*x^3 + w^2*x^4 + x^5 + w^2*x^7 + x^9 + w^2*x^10$
  - $a_{3}(x) = w^2*x + w^2*x^2 + w*x^3 + w^2*x^5 + x^7 + x^8 + x^9 + x^10$
  - $a_{4}(x) = w^2 + w*x + x^2 + w^2*x^3 + w*x^4 + w^2*x^6 + x^8 + w^2*x^9$
  - $a_{5}(x) = w + w^2*x + w^2*x^2 + w^2*x^3 + w^2*x^4 + x^5 + w*x^6 + w*x^7 + w^2*x^9$
  - $a_{6}(x) = 1 + w^2*x + w*x^2 + w^2*x^3 + w^2*x^4 + w*x^6 + w*x^7 + x^8 + w^2*x^9 + x^10$
  - $a_{7}(x) = x^3 + w*x^4 + w^2*x^5 + w*x^6 + x^8 + x^10$
  - $a_{8}(x) = 1 + w^2*x^2 + w^2*x^4 + w*x^5 + w*x^6 + w^2*x^7 + x^8 + w^2*x^9$
  - $a_{9}(x) = w^2*x + w*x^2 + w^2*x^3 + x^4 + w*x^5 + x^7 + w^2*x^9 + x^10$
  - $a_{10}(x) = x + x^2 + w*x^3 + w^2*x^5 + w^2*x^6 + x^7 + x^8 + x^9 + w^2*x^10$
  - $b_{0}(x) = 0$
  - $b_{1}(x) = 1$
  - $b_{2}(x) = 1 + w^2*x + w*x^3 + x^4 + w^2*x^5 + x^6 + x^7 + w*x^9 + w^2*x^10$
  - $b_{3}(x) = x + w*x^2 + w*x^3 + w^2*x^6 + w^2*x^7 + w^2*x^8 + w^2*x^9 + x^10$
  - $b_{4}(x) = w*x^3 + w*x^4 + x^6 + w^2*x^7 + w*x^9 + w*x^10$
  - $b_{5}(x) = w*x + w*x^2 + x^3 + w*x^6 + w*x^7 + w^2*x^9 + x^10$
  - $b_{6}(x) = w^2 + w^2*x + w^2*x^2 + x^3 + w^2*x^5 + x^6 + w^2*x^7 + w^2*x^8 + w*x^9 + x^10$
  - $b_{7}(x) = w + x + x^3 + w*x^4 + w^2*x^5 + x^6 + w*x^7 + x^8 + x^9 + w^2*x^10$
  - $b_{8}(x) = w^2 + w^2*x + w^2*x^2 + w^2*x^3 + x^4 + w*x^5 + w*x^7 + w^2*x^8$
  - $b_{9}(x) = w + x + x^2 + w*x^3 + w^2*x^4 + x^5 + w*x^6 + w*x^7 + w^2*x^9 + x^10$
  - $b_{10}(x) = w^2*x^3 + w^2*x^4 + w^2*x^5 + w^2*x^6 + x^7 + x^8 + x^10$
  - Border row #1 (row `22`): constant block scalars `[1, w, w, 1, w, 0, 1, 0, 1, 0, 1]` (each repeated $11$ times); border-column entries `[none]`
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `9`): `(18: 1), (34: w^2), (52: 1), (61: 1), (66: w), (74: 1), (95: w^2), (105: w^2), (115: w^2)`

## Independent Verification

### 1. Zero-Dependency Python Algebraic & Witness Verification (<1s)

```bash
python3 verify_hso_codes.py
```

### 2. Exact Exhaustive C++20 Parity-Check Dual-Distance Certification

```bash
g++ -O3 -fopenmp -std=c++20 verify_dperp_exact.cpp -o verify_dperp_exact
./verify_dperp_exact
```

### 3. Independent Magma CAS Verification

```bash
magma verify_magma.m
```

### 4. File Integrity

```bash
sha256sum -c SHA256SUMS
```

## References

1. A. R. Calderbank, E. M. Rains, P. W. Shor, and N. J. A. Sloane, *"Quantum error correction via codes over GF(4)"*, IEEE Transactions on Information Theory, vol. 44, no. 4, pp. 1369–1387, 1998.
2. M. Grassl, *"Bounds on the minimum distance of linear codes and quantum codes"*, Online available at `https://www.codetables.de`, table footer `Last change: 10.06.2024`, accessed 2026-12-13.
3. L. Lu et al., *"Ancestor Lifting of Quasi-Cyclic Additive Codes and Certified Quantum Codes"*, `arXiv:2610.36700`, October 2026.
4. M. Girard, *"Random encoders and expurgation improve 1,873 entries of the Grassl qubit code tables"*, `arXiv:2611.08744`, November 2026.
5. VerifyHash, *"High-Distance (d_perp in {9, 11}) Quaternary Hermitian Self-Orthogonal Codes Improving Open CRSS Stabilizer Bounds"*, Zenodo DOI `10.5281/zenodo.25148829`, December 2026.
6. M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *"Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes"*, `arXiv:2405.15057`, 2024.
7. M. Gao, Y. Sun, T. Yan, and C. Zhao, *"Construction of Self-Orthogonal Quasi-Cyclic Codes and Their Application to Quantum Error-Correcting Codes"*, `arXiv:2507.17319`, 2025.

## License

MIT License — see [`LICENSE`](LICENSE).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-13T13:51:34Z`
- **Strongest Prior Published Record Checked:** Grassl codetables.de (fetched live per entry): [[57,13,10]], [[58,13,10]], [[59,13,10]], [[96,54,8]], [[96,53,8]], [[101,57,8]], [[107,63,8]], [[121,75,8]]. Upper bounds are 16, 16, 17, 14, 14, 14, 14 and 14. Searches of 2025–2026 arXiv work turned up no publicly indexed source that ties or beats [[57,13,11]], [[96,54,9]], [[101,57,9]], [[107,63,9]] or [[121,75,9]]. That covers Girard arXiv:2611.08744, Fu/Lu/Xu/Yang arXiv:2610.36700, arXiv:2607.12242, arXiv:2210.04487, arXiv:2405.15057 and arXiv:2507.17319; their full tables were not read.
- **Live External Sources Checked:**
  - https://codetables.de/QECC/QECC.php?q=4&n=57&k=13 (lb 10, ub 16; also n=58,k=13: 10-16; n=59,k=13: 10-17)
  - https://codetables.de/QECC/QECC.php?q=4&n=96&k=54 (8-14; n=96,k=53: 8-14)
  - https://codetables.de/QECC/QECC.php?q=4&n=101&k=57 (8-14)
  - https://codetables.de/QECC/QECC.php?q=4&n=107&k=63 (8-14)
  - https://codetables.de/QECC/QECC.php?q=4&n=121&k=75 (8-14)
  - https://arxiv.org/pdf/2611.08744 (Random encoders and expurgation improve 1,873 entries of the Grassl qubit code tables)
  - https://arxiv.org/pdf/2610.36700 (Fu, Lu, Xu, Yang - Ancestor Lifting of Quasi-Cyclic Additive Codes and Certified Quantum Codes)
  - https://arxiv.org/abs/2210.04487 (Lu et al., New binary quantum codes from Hermitian dual-containing quasi-cyclic codes)
<!-- VERIFYHASH_PRIOR_ART_END -->

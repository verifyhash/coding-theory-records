# Record Binary Qubit Quantum Stabilizer Codes over $\mathbb{F}_4$ (Wave 5: 11 New Live Improvements on CodeTables.de)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25196052.svg)](https://doi.org/10.5281/zenodo.25196052)

This release provides **8** explicit, independently verified pure Hermitian self-orthogonal (HSO) linear codes over $\mathbb{F}_4 = \mathbb{F}_2[\omega]/(\omega^2 + \omega + 1)$, yielding **8** explicit binary qubit quantum stabilizer codes $[[n, k, d]]_2$ via the Calderbank–Rains–Shor–Sloane (CRSS) Hermitian construction [1], together with **3** immediate single-step CRSS Theorem 6 corollaries — **11** total strict new lower-bound improvements over Markus Grassl's live quantum code tables (`codetables.de`, `q=4`, table footer `Last change: 10.06.2024`, audited live `2026-12-14T11:58:00Z`) [2].

Highlights include two new distance-$9$ binary qubit stabilizer codes (**`[[38, 6, 9]]_2`** and **`[[44, 12, 9]]_2`**, each improving on `8–12`), two new distance-$7$ codes (**`[[38, 14, 7]]_2`** and **`[[62, 34, 7]]_2`**), and four new distance-$6$ codes (**`[[47, 27, 6]]_2`**, **`[[58, 36, 6]]_2`**, **`[[59, 37, 6]]_2`**, and **`[[61, 39, 6]]_2`**). All 11 reported parameter improvements (8 explicit codes and 3 single-step corollaries) are disjoint from prior VerifyHash $\mathbb{F}_4$ HSO releases (`#133`, `#137`, `#146`, `#150`, `#166`) and absent from surveyed 2024–2026 arXiv preprints, including Ezerman et al. (arXiv:2405.15057) [3] and Girard (arXiv:2611.08744) [5]. (Applying CRSS Theorem 6(b) to our explicit pure `[[62, 34, 7]]_2` code also gives an independent `[[62, 33, 7]]_2` derivation tying Girard's explicit code `round2-003` [5]; `[[62, 33, 7]]_2` is excluded from the 11 new improvements counted here.)

---

## Explicit Record Binary Qubit Stabilizer Codes (8 Codes)

All 8 explicit codes are pure ($d(C^{\perp_H}) = d(C^{\perp_H} \setminus C) = d$) and satisfy exact Hermitian self-orthogonality $G G^\dagger = 0$ over $\mathbb{F}_4$ (conjugation $x \mapsto x^2$). Where $r \le 14$, the exact dual minimum-weight multiplicity $A_d(C^{\perp_H})$ is independently confirmed via the MacWilliams transform.

| Quantum Code | Classical HSO Code | Algebraic Structure | Live `codetables.de` Bound | Gain | Purity (`A_d` dual) |
| :--- | :--- | :--- | :---: | :---: | :--- |
| `[[38, 6, 9]]_2` | `[38, 16]_4` | Bordered 4-quasi-cyclic (m=9, b=2) | [`8–12`](https://www.codetables.de/QECC/QECC.php?q=4&n=38&k=6) | **+1** | Pure |
| `[[38, 14, 7]]_2` | `[38, 12]_4` | Bordered 4-quasi-cyclic (m=9, b=2) | [`6–9`](https://www.codetables.de/QECC/QECC.php?q=4&n=38&k=14) | **+1** | Pure (`1,809`)
| `[[44, 12, 9]]_2` | `[44, 16]_4` | Bordered 2-quasi-cyclic (m=21, b=2) | [`8–12`](https://www.codetables.de/QECC/QECC.php?q=4&n=44&k=12) | **+1** | Pure |
| `[[47, 27, 6]]_2` | `[47, 10]_4` | Bordered 3-quasi-cyclic (m=15, b=2) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=4&n=47&k=27) | **+1** | Pure (`10,395`)
| `[[58, 36, 6]]_2` | `[58, 11]_4` | Bordered 3-quasi-cyclic (m=19, b=1) | [`5–8`](https://www.codetables.de/QECC/QECC.php?q=4&n=58&k=36) | **+1** | Pure (`7,980`)
| `[[59, 37, 6]]_2` | `[59, 11]_4` | Bordered 3-quasi-cyclic (m=19, b=2) | [`5–8`](https://www.codetables.de/QECC/QECC.php?q=4&n=59&k=37) | **+1** | Pure (`7,695`)
| `[[61, 39, 6]]_2` | `[61, 11]_4` | Bordered 4-quasi-cyclic (m=15, b=1) | [`5–7`](https://www.codetables.de/QECC/QECC.php?q=4&n=61&k=39) | **+1** | Pure (`10,455`)
| `[[62, 34, 7]]_2` | `[62, 14]_4` | Bordered 4-quasi-cyclic (m=15, b=2) | [`6–10`](https://www.codetables.de/QECC/QECC.php?q=4&n=62&k=34) | **+1** | Pure (`5,220`)

---

## Verified Single-Step CRSS Theorem 6 Corollaries (3 Additional New Improvements)

By Calderbank–Rains–Shor–Sloane (1998, Theorem 6) [1] (see also Ketkar et al., 2006 [4]):
- **Theorem 6(a) (Lengthening):** An $[[n, k, d]]_2$ stabilizer code with $k > 0$ implies an $[[n+1, k, d]]_2$ code.
- **Theorem 6(b) (Subcode):** A pure $[[n, k, d]]_2$ stabilizer code with $k > 1$ implies an $[[n, k-1, \ge d]]_2$ code.

Applying a single step of Theorem 6(a) or 6(b) to the certified pure codes above yields **3** additional strict new lower-bound improvements over live `codetables.de` and surveyed 2024–2026 preprints:

| Quantum Code | Single-Step Derivation | Live `codetables.de` Bound | Gain |
| :--- | :--- | :---: | :---: |
| `[[44, 11, 9]]_2` | CRSS (1998) Theorem 6(b): [[44, 12, 9]]_2 -> [[44, 11, >=9]]_2 (k=12 > 1, pure) | [`8–12`](https://www.codetables.de/QECC/QECC.php?q=4&n=44&k=11) | **+1** |
| `[[45, 12, 9]]_2` | CRSS (1998) Theorem 6(a): [[44, 12, 9]]_2 -> [[45, 12, 9]]_2 (k=12 > 0) | [`8–12`](https://www.codetables.de/QECC/QECC.php?q=4&n=45&k=12) | **+1** |
| `[[59, 36, 6]]_2` | CRSS (1998) Theorem 6(a): [[58, 36, 6]]_2 -> [[59, 36, 6]]_2 (k=36 > 0; also subcode of [[59, 37, 6]]_2) | [`5–8`](https://www.codetables.de/QECC/QECC.php?q=4&n=59&k=36) | **+1** |

*Note on prior art:* Applying CRSS Theorem 6(b) to `[[62, 34, 7]]_2` also implies `[[62, 33, 7]]_2`, which ties the explicit code `round2-003` published by M. Girard (arXiv:2611.08744, Nov 2026) [5] and is therefore not counted among the 11 new improvements in this release.

---

## Algebraic Representation & Encoding

- **Finite Field:** $\mathbb{F}_4 = \mathbb{F}_2[\omega]/(\omega^2 + \omega + 1)$ with elements encoded as `0` $= 0$, `1` $= 1$, `2` $= \omega$, `3` $= \omega^2 = \omega + 1$.
- **Hermitian Inner Product:** $\langle u, v \rangle_H = \sum_{j=0}^{n-1} u_j v_j^2 = 0$ over $\mathbb{F}_4$.
- **Bordered $\ell$-Quasi-Cyclic Structure:** Each explicit $[n, r]_4$ generator matrix $G$ has length $n = \ell m + b$ (odd $m$, border width $b \in \{1, 2\}$), decomposing into $\ell$ cyclic blocks of length $m$ plus $b$ invariant border coordinates aligned with the self-conjugate factor $(x + 1) \mid (x^m + 1)$ (where $\langle (1, \dots, 1), (1, \dots, 1) \rangle_H = m \bmod 2 = 1$).
- **Exact Matrix Files:** Every explicit generator matrix is stored in plain ASCII under `codes/gf4_hso_<n>_<k>_d<d>.txt`, with full metadata and explicit pure weight-$d$ dual witnesses $v^* \in C^{\perp_H} \setminus C$ in `codes/index.json`.

---

## Independent Verification

Three independent verifiers are included (zero symmetry assumptions used in any verifier):

### 1. Zero-Dependency Python 3 Verifier (Full Exactness in ~8s)
```bash
python3 verify_gf4_hso_wave5.py
```
Independently checks all 8 explicit matrices for exact $G G^\dagger = 0$, exact row rank $r$, exact pure dual witness $v^* \in C^{\perp_H} \setminus C$ of weight $d$, **zero-symmetry exact $d(C^{\perp_H}) \ge d$ via exact meet-in-the-middle syndrome enumeration**, exact MacWilliams dual weight enumerator cross-check for $r \le 12$, fail-closed single-entry mutation control, and all 3 single-step CRSS Theorem 6 corollary parameter checks.

### 2. Standalone C++20 / OpenMP Verifier (Full Exactness in <0.5s)
```bash
g++ -O3 -march=native -fopenmp -std=c++20 verify_exact.cpp -o verify_exact
./verify_exact
```
Independently verifies $G G^\dagger = 0$, exact rank $r$, exact $d(C^{\perp_H}) = d$ (both lower bound $d(C^{\perp_H}) > d - 1$ and tightness $d(C^{\perp_H}) \le d$ via exact meet-in-the-middle syndrome enumeration), exact MacWilliams dual weight multiplicity $A_d$ for all $r \le 14$, and fail-closed mutation control.

### 3. Magma Verification Script
```bash
magma verify_magma.m
```
Loads all 8 generator matrices directly over `ext<GF(2) | x^2 + x + 1>`, verifies `Rank(G) eq r`, `G * Transpose(Gconj) eq 0`, `MinimumWeight(ChermDual) eq d`, and constructs `QuantumCode(C : Hermitian := true)`.

---

## References

1. A. R. Calderbank, E. M. Rains, P. W. Shor, and N. J. A. Sloane, *Quantum Error Correction via Codes over $\mathrm{GF}(4)$*, IEEE Transactions on Information Theory, vol. 44, no. 4, pp. 1369–1387, July 1998 (Theorem 2 & Theorem 6).
2. M. Grassl, *Bounds on the Minimum Distance of Linear Codes and Quantum Codes*, online database at [codetables.de](https://www.codetables.de/QECC/Tables.php?q=4) (table footer `Last change: 10.06.2024`, audited live `2026-12-14T11:58:00Z`).
3. M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes*, IEEE Transactions on Information Theory (2025), arXiv:2405.15057.
4. A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary Stabilizer Codes Over Finite Fields*, IEEE Transactions on Information Theory, vol. 52, no. 11, pp. 4892–4914, Nov. 2006.
5. M. Girard, *Random encoders and expurgation improve 1,873 entries of the Grassl qubit code tables*, arXiv:2611.08744 (v1 5 Nov 2026, v2 10 Nov 2026), public data at [github.com/MarinAndreGirard/qubit-stabilizer-codes-2026](https://github.com/MarinAndreGirard/qubit-stabilizer-codes-2026).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-14T13:59:21Z`
- **Strongest Prior Published Record Checked:** The strongest prior results found are the lower bounds in Grassl's codetables.de q=4 tables, as the README states: d=8 for [[38,6]], [[44,12]], [[44,11]] and [[45,12]]; d=6 for [[38,14]] and [[62,34]]; d=5 for [[47,27]], [[58,36]], [[59,37]], [[59,36]] and [[61,39]]. The closest recent preprint is M. Girard, arXiv:2611.08744 (Nov 2026), whose raised_entries.csv starts at n=53. Its only overlap is [[62,33,7]] (round2-003). The README already excludes that derived code from its count and credits Girard for it. No published source found ties or beats any of the 11 claimed parameter sets.
- **Live External Sources Checked:**
  - https://www.codetables.de/QECC/Tables.php?q=4 (per-cell links in README, e.g. https://www.codetables.de/QECC/QECC.php?q=4&n=38&k=6)
  - https://arxiv.org/abs/2611.08744 (M. Girard, Random encoders and expurgation improve 1,873 entries of the Grassl qubit code tables)
  - https://raw.githubusercontent.com/MarinAndreGirard/qubit-stabilizer-codes-2026/main/comparison/raised_entries.csv (whole file read; only n=62,k=33,6->7 overlaps a derived cell, which the README already excludes and credits)
  - https://arxiv.org/abs/2607.12242 (Lu, Yang, Liu, Fu, Guo, Hermitian Hulls of Cyclic Codes and Exact Dual Distances of Extended Linear Codes; binary codes in n=38..62 seen: [[61,25,9]], [[45,15,8]], [[52,18,9]], [[53..61, 24..29, 8]], none matching)
  - https://arxiv.org/abs/2405.15057 (Ezerman, Grassl, Ling, Özbudak, Özkaya, nearly self-orthogonal QT codes)
  - https://arxiv.org/abs/2210.04487 (Lu, Guan, Li, Ren, Quasi-cyclic Hermitian construction of binary quantum codes; names [[42,10,9]], [[74,36,9]], [[78,40,9]], none matching)
  - https://arxiv.org/abs/2112.07137 (Guan, Li, Lu, Yao, New binary quantum codes from quasi-cyclic codes, symplectic)
  - https://arxiv.org/pdf/1912.05142 (Constructions of quasi-twisted quantum codes)
<!-- VERIFYHASH_PRIOR_ART_END -->

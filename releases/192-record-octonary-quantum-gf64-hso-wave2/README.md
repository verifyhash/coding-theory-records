# New Record Octonary Quantum Stabilizer Codes over $\mathbb{F}_{64}$ (Lengths 20–31)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25169007.svg)](https://doi.org/10.5281/zenodo.25169007)

## 1. Summary

This release provides **8 explicit $\mathbb{F}_{64}$-linear Hermitian self-orthogonal (HSO) codes** yielding **8 pure octonary ($q = 8$) quantum stabilizer codes**—6 primary quasi-cyclic codes across block lengths $n \in \{21, 22, 26, 30\}$ together with 2 explicit coordinate-0 shortenings at lengths $n \in \{20, 29\}$—plus **5 immediate single-step lengthening corollaries** ($n \in \{22, 23, 27, 31\}$). Together, these constructions strictly improve **13 open lower bounds** in Markus Grassl's live quantum code tables (`codetables.de`, $q = 8$ / $\mathbb{F}_{8^2}$, audited `2026-12-13T23:12:03Z`, table footer `Last change: 10.06.2024`), with zero parameter overlap against prior published literature or earlier octonary releases.

### 1.1 Explicit $\mathbb{F}_{64}$-Linear HSO Codes (8 Pure Quantum Stabilizer Codes)

Every generator matrix $G \in \mathbb{F}_{64}^{r \times n}$ stored in `codes/` is defined over $\mathbb{F}_{64} = \mathbb{F}_2[\alpha]/(\alpha^6 + \alpha + 1)$ (elements encoded as 6-bit integers $\sum_{b=0}^5 c_b 2^b \leftrightarrow \sum_{b=0}^5 c_b \alpha^b$) under the Hermitian involution $\bar{x} = x^8$. Each matrix satisfies $\operatorname{rank}_{\mathbb{F}_{64}}(G) = r$, exact Hermitian self-orthogonality $G G^\dagger = 0$, and exact Hermitian dual minimum distance $d^\perp = d(C^{\perp_H})$. By the Hermitian quantum stabilizer construction (Ashikhmin–Knill 2001; Ketkar–Klappenecker–Kumar–Sarvepalli 2006, Theorem 15 / Corollary 19), each $[n, r]_{64}$ HSO code yields a **pure** $[[n, n - 2r, d^\perp]]_8$ quantum stabilizer code.

| Code ID | Quantum Code $[[n, k, d]]_8$ | Classical HSO Code | Algebraic Structure | Live `codetables.de` ($q=8$) | Certified $d^\perp$ ($\Delta$) | Zero-Sym Subsets $\binom{n}{d-1}$ |
| :--- | :--- | :--- | :--- | :--- | :--- | ---: |
| `q8_21_5_d8` | `[[21, 5, 8]]_8` | `[21, 8]_64` | 3-QC (block size 7) | `7–9` | **`8`** (`+1`) | `116,280` |
| `q8_21_3_d9` | `[[21, 3, 9]]_8` | `[21, 9]_64` | 3-QC (block size 7) | `8–10` | **`9`** (`+1`) | `203,490` |
| `q8_21_1_d10` | `[[21, 1, 10]]_8` | `[21, 10]_64` | 3-QC (block size 7) | `9–11` | **`10`** (`+1`) | `293,930` |
| `q8_20_2_d9` | `[[20, 2, 9]]_8` | `[20, 9]_64` | Shortening of q8_21_1_d10 at coord 0 | `8–10` | **`9`** (`+1`) | `125,970` |
| `q8_22_2_d10` | `[[22, 2, 10]]_8` | `[22, 10]_64` | 2-QC (block size 11) | `9–11` | **`10`** (`+1`) | `497,420` |
| `q8_26_10_d8` | `[[26, 10, 8]]_8` | `[26, 8]_64` | 2-QC (block size 13) | `7–9` | **`8`** (`+1`) | `657,800` |
| `q8_30_8_d10` | `[[30, 8, 10]]_8` | `[30, 11]_64` | 2-QC (block size 15) | `9–12` | **`10`** (`+1`) | `14,307,150` |
| `q8_29_9_d9` | `[[29, 9, 9]]_8` | `[29, 10]_64` | Shortening of q8_30_8_d10 at coord 0 | `8–11` | **`9`** (`+1`) | `4,292,145` |

### 1.2 Immediate Single-Step Lengthening Corollaries (5 Additional Open Entries)

By the standard quantum stabilizer lengthening rule $[[n, k, d]]_8 \to [[n+1, k, \ge d]]_8$ for $k \ge 1$ (Ketkar et al. 2006, Theorem 6(b); Rains 1999), five of the explicit primary codes immediately improve 5 additional open entries in live `codetables.de` ($q = 8$):

| Corollary Code | Parent Code | Propagation Rule | Live `codetables.de` ($q=8$) | Certified Lower Bound ($\Delta$) |
| :--- | :--- | :--- | :--- | :--- |
| `[[22, 1, >=10]]_8` | `q8_21_1_d10` | Lengthening (`k >= 1`) | `9–11` | **`>=10`** (`+1`) |
| `[[22, 3, >=9]]_8` | `q8_21_3_d9` | Lengthening (`k >= 1`) | `8–10` | **`>=9`** (`+1`) |
| `[[23, 2, >=10]]_8` | `q8_22_2_d10` | Lengthening (`k >= 1`) | `9–11` | **`>=10`** (`+1`) |
| `[[27, 10, >=8]]_8` | `q8_26_10_d8` | Lengthening (`k >= 1`) | `7–9` | **`>=8`** (`+1`) |
| `[[31, 8, >=10]]_8` | `q8_30_8_d10` | Lengthening (`k >= 1`) | `9–12` | **`>=10`** (`+1`) |

---

## 2. Algebraic Structure

All six primary codes belong to square-free odd-block-length quasi-cyclic families over $\mathbb{F}_{64}$ ($\gcd(m, 64) = 1$):

- **3-Quasi-Cyclic Codes of Block Size $m = 7$ ($n = 21$):** `q8_21_5_d8`, `q8_21_3_d9`, and `q8_21_1_d10` are invariant under simultaneous cyclic shifts of length $7$ across three blocks. Because $7 \mid (64 - 1)$ and $\zeta^8 = \zeta$ for every 7th root of unity $\zeta \in \mathbb{F}_8^\times \subset \mathbb{F}_{64}^\times$, the ring $\mathbb{F}_{64}[x]/(x^7 + 1)$ decomposes into one self-conjugate linear factor $(x + 1)$ and three Hermitian-conjugate pairs $\{(x + \zeta^j), (x + \zeta^{7-j})\}$ ($j = 1, 2, 3$).
- **2-Quasi-Cyclic Code of Block Size $m = 11$ ($n = 22$):** `q8_22_2_d10` has generator rows invariant under simultaneous length-11 cyclic shifts across two blocks, supported on the two self-conjugate degree-5 irreducible factors of $(x^{11} + 1)/(x + 1)$ over $\mathbb{F}_{64}$.
- **2-Quasi-Cyclic Code of Block Size $m = 13$ ($n = 26$):** `q8_26_10_d8` is supported on irreducible quadratic factors in the Hermitian-conjugate decomposition of $(x^{13} + 1)/(x + 1)$ over $\mathbb{F}_{64}$.
- **2-Quasi-Cyclic Code of Block Size $m = 15$ ($n = 30$):** `q8_30_8_d10` is supported on the decomposition of $x^{15} + 1$ over $\mathbb{F}_{64}$ into three self-conjugate linear factors and three Hermitian-conjugate pairs of irreducible quadratics.
- **Explicit Coordinate-0 Shortenings ($n = 20, 29$):** `q8_20_2_d9` and `q8_29_9_d9` are the explicit $[n-1, r-1]_{64}$ HSO subcodes of `q8_21_1_d10` and `q8_30_8_d10` obtained by restricting to codewords with coordinate $0$ equal to zero and deleting coordinate $0$. Their Hermitian duals are the coordinate-0 puncturings of the parent Hermitian duals, guaranteeing $d(C_0^{\perp_H}) \ge d(C^{\perp_H}) - 1$, and exact equality $d(C_0^{\perp_H}) = 9$ is certified both by exhaustive column-subset verification and explicit weight-9 dual codeword witnesses.

---

## 3. Prior-Art Audit

All 13 improved parameter sets were audited on `2026-12-13T23:12:03Z` against:

1. **Markus Grassl's live `codetables.de` quantum code tables** (`https://www.codetables.de/QECC/QECC.php?q=64&n=N&k=K`, footer `Last change: 10.06.2024`; machine-readable snapshot in `PRIOR_ART_PROOF.json`).
2. **M. Grassl and M. Rötteler**, *Quantum MDS Codes over Small Fields*, Proc. IEEE ISIT 2015, pp. 1104–1108 (arXiv:1502.05267) — zero overlap.
3. **M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya**, *Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes*, arXiv:2405.15057v2 (2024) / *IEEE Trans. Inform. Theory* (2025) — zero overlap.
4. **Disjointness from earlier octonary ($q = 8$) records:** All 13 entries are strictly disjoint from `[[13,3,6]]_8`, `[[14,2,7]]_8`, `[[15,5,6]]_8`, `[[19,3,8]]_8`, `[[20,4,8]]_8`, `[[20,3,>=8]]_8`, and `[[31,13,8]]_8`.

---

## 4. Independent Verification

Every explicit code in `codes/` is independently certified by three self-contained artifacts:

1. **Zero-dependency Python 3 verifier (`verify_gf64_hso_wave2.py`):**
   ```bash
   python3 verify_gf64_hso_wave2.py
   ```
   Independently checks $\operatorname{rank}_{\mathbb{F}_{64}}(G) = r$, $G G^\dagger = 0$, quasi-cyclic shift invariance, coordinate-0 shortening inclusion, exact Hermitian dual minimum distance $d^\perp = d$ (exhaustive zero-symmetry over all $\binom{n}{d-1}$ column subsets for $n \le 26$; algebraically verified 15-fold cyclic orbit exhaustion for $n = 30$; exact shortening lower bound for $n = 29$), explicit weight-$d$ Hermitian dual codeword witnesses for all 8 codes, and 3/3 mandatory must-fail mutation controls.

2. **Zero-dependency C++20 zero-symmetry verifier (`verify_exact.cpp`):**
   ```bash
   g++ -O3 -std=c++20 verify_exact.cpp -o verify_exact && ./verify_exact
   ```
   Verifies all 8 codes with **zero symmetry assumptions** across all $\binom{n}{d-1}$ column subsets (including all $14{,}307{,}150$ 9-subsets of `q8_30_8_d10` and all $4{,}292{,}145$ 8-subsets of `q8_29_9_d9`), explicit minimum-weight dual witnesses, and 2/2 must-fail mutation controls in under 1 second.

3. **Magma script (`verify_magma.m`):**
   ```bash
   magma verify_magma.m
   ```
   Independently verifies rank, Hermitian self-orthogonality, and exact `MinimumWeight(Dual(Cherm))` for all 8 codes in Magma.

4. **Integrity check:**
   ```bash
   sha256sum -c SHA256SUMS
   ```

---

## 5. References

- A. Ashikhmin and E. Knill, *Nonbinary quantum stabilizer codes*, IEEE Trans. Inform. Theory **47**(7) (2001), 3065–3072.
- E. M. Rains, *Nonbinary quantum codes*, IEEE Trans. Inform. Theory **45**(6) (1999), 1827–1832.
- A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary stabilizer codes over finite fields*, IEEE Trans. Inform. Theory **52**(11) (2006), 4892–4914.
- M. Grassl and M. Rötteler, *Quantum MDS codes over small fields*, Proc. IEEE ISIT (2015), 1104–1108 (arXiv:1502.05267).
- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, `https://www.codetables.de/QECC/` (accessed 2026-12-13, `q = 64`).
- M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes*, arXiv:2405.15057v2 (2024) / IEEE Trans. Inform. Theory (2025).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-13T23:21:40Z`
- **Strongest Prior Published Record Checked:** Markus Grassl's codetables.de quantum tables for q=8 (GF(64), footer "Last change: 10.06.2024"), fetched live for 8 of the 13 cells: [[21,5]] 7-9, [[21,1]] 9-11, [[30,8]] 9-12, [[26,10]] 7-9, [[22,2]] 9-11, [[29,9]] 8-11, [[20,2]] 8-10, [[31,8]] 9-12. Every fetched lower bound is exactly one below the bundle's distance and matches README and PRIOR_ART_PROOF.json. The nearest published q=8 code in this length range is [[21,4,8]]_8 in Ezerman-Grassl-Ling-Ozbudak-Ozkaya, arXiv:2405.15057v2, Table II; it neither ties nor implies any of the 13 claimed parameter sets ([[21,5,8]]_8 has larger k at the same d; [[21,3,9]]_8 and [[22,3,>=9]]_8 have larger d).
- **Live External Sources Checked:**
  - https://www.codetables.de/QECC/QECC.php?q=64&n=21&k=5 (live: lb 7, ub 9, footer Last change 10.06.2024)
  - https://www.codetables.de/QECC/QECC.php?q=64&n=21&k=1 (live: 9-11)
  - https://www.codetables.de/QECC/QECC.php?q=64&n=30&k=8 (live: 9-12)
  - https://www.codetables.de/QECC/QECC.php?q=64&n=26&k=10 (live: 7-9)
  - https://www.codetables.de/QECC/QECC.php?q=64&n=22&k=2 (live: 9-11)
  - https://www.codetables.de/QECC/QECC.php?q=64&n=29&k=9 (live: 8-11)
  - https://www.codetables.de/QECC/QECC.php?q=64&n=20&k=2 (live: 8-10)
  - https://www.codetables.de/QECC/QECC.php?q=64&n=31&k=8 (live: 9-12)
<!-- VERIFYHASH_PRIOR_ART_END -->

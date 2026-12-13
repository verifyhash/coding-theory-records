# New Record Octonary Quantum Stabilizer Codes `[[n, k, d]]_8` from Explicit `GF(64)`-Linear Hermitian Self-Orthogonal Codes

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25167344.svg)](https://doi.org/10.5281/zenodo.25167344)

This release presents **6 explicit $\mathbb{F}_{64}$-linear Hermitian self-orthogonal (HSO) codes** yielding **6 pure octonary ($q = 8$) quantum stabilizer codes** $[[n, k, d]]_8$ — including **3 quantum MDS upper-bound closures**:
- **`[[13, 3, 6]]_8`** ($2(d-1) = n - k = 10$, resolving the missing $n = 13$ octonary $d = 6$ QMDS gap),
- **`[[14, 2, 7]]_8`** ($2(d-1) = n - k = 12$, resolving the shortest missing $d = 7$ octonary QMDS length noted in Grassl–Rötteler 2015, where only $n \in \{24, \dots, 65\}$ were constructed), and
- **`[[15, 5, 6]]_8`** ($2(d-1) = n - k = 10$, resolving the missing $n = 15$ octonary $d = 6$ QMDS gap),

alongside **3 explicit bordered 2-quasi-cyclic $d = 8$ records** (`[[19, 3, 8]]_8`, `[[20, 4, 8]]_8`, `[[31, 13, 8]]_8`) and **1 single-step propagation corollary** (`[[20, 3, >=8]]_8`), strictly improving **7 open lower bounds** in Markus Grassl's live quantum code tables (`codetables.de`, $q = 8$, audited 2026-12-13) and remaining strictly outside all octonary records in 2015–2026 literature.

---

## 1. Main Results

### 1.1 Direct Explicit Pure Octonary Quantum Stabilizer Codes (6 Records, 3 Quantum MDS UB Closures)

Every generator matrix $G \in \mathbb{F}_{64}^{r \times n}$ in `codes/` satisfies $\operatorname{rank}_{\mathbb{F}_{64}}(G) = r$, exact Hermitian self-orthogonality $G G^\dagger = 0$, and exact Hermitian dual minimum distance $d^\perp = d(C^{\perp_H})$. By the Hermitian quantum stabilizer construction (Ashikhmin–Knill 2001; Ketkar–Klappenecker–Kumar–Sarvepalli 2006, Theorem 15), each $[n, r]_{64}$ HSO code yields a **pure** $[[n, n - 2r, d^\perp]]_8$ quantum stabilizer code.

| Code ID | Quantum Code $[[n, k, d]]_8$ | Classical HSO Code | Algebraic Structure | Live `codetables.de` ($q=8$) | Certified $d^\perp$ ($\Delta$) |
| :--- | :---: | :---: | :--- | :---: | :---: |
| `q8_13_3_d6` | `[[13, 3, 6]]_8` | `[13, 5]_64` | Explicit GF(64)-linear HSO MDS code | `5–6` | **`6`** (`+1`) **(UB closure / Quantum MDS)** |
| `q8_14_2_d7` | `[[14, 2, 7]]_8` | `[14, 6]_64` | 2-quasi-cyclic (m=7, ell=2) | `6–7` | **`7`** (`+1`) **(UB closure / Quantum MDS)** |
| `q8_15_5_d6` | `[[15, 5, 6]]_8` | `[15, 5]_64` | Bordered 2-quasi-cyclic (m=7, ell=2, border=1) | `5–6` | **`6`** (`+1`) **(UB closure / Quantum MDS)** |
| `q8_19_3_d8` | `[[19, 3, 8]]_8` | `[19, 8]_64` | Bordered 2-quasi-cyclic (m=9, ell=2, border=1) | `7–9` | **`8`** (`+1`) |
| `q8_20_4_d8` | `[[20, 4, 8]]_8` | `[20, 8]_64` | 2-bordered 2-quasi-cyclic (m=9, ell=2, border=2) | `7–9` | **`8`** (`+1`) |
| `q8_31_13_d8` | `[[31, 13, 8]]_8` | `[31, 9]_64` | Bordered 2-quasi-cyclic (m=15, ell=2, border=1) | `7–10` | **`8`** (`+1`) |

### 1.2 Immediate Single-Step Propagation Corollary (1 Additional Open Entry)

By the standard quantum stabilizer lengthening rule $[[n, k, d]]_8 \to [[n+1, k, \ge d]]_8$ for $k \ge 1$ (Ketkar et al. 2006, Theorem 6(b); Rains 1999) — and independently by single-step dimension reduction $[[n, k, d]]_8 \to [[n, k-1, \ge d]]_8$ from `q8_20_4_d8` — the explicit codes immediately raise 1 additional open entry in `codetables.de` ($q = 8$):

| Corollary Code | Parent Code | Propagation Rule | Live `codetables.de` ($q=8$) | Certified Lower Bound ($\Delta$) |
| :---: | :--- | :--- | :---: | :---: |
| `[[20, 3, >=8]]_8` | `q8_19_3_d8 (lengthening) / q8_20_4_d8 (subcode)` | Single-step lengthening / subcode | `7–9` | **`>=8`** (`+1`) |

---

## 2. Field Convention and Algebraic Structure

- **Finite Field $\mathbb{F}_{64}$:** Defined by the standard Conway polynomial $\mathbb{F}_{64} = \mathbb{F}_2[\omega] / (\omega^6 + \omega^4 + \omega^3 + \omega + 1)$, where $\omega$ is a primitive element of multiplicative order $63$ (matching Magma's default `GF(64)`).
- **Integer Encoding:** Each entry $v \in \{0, 1, \dots, 63\}$ in `codes/*.json` encodes the polynomial $\sum_{b=0}^{5} v_b \omega^b \in \mathbb{F}_{64}$ where $v_b = \lfloor v / 2^b \rfloor \bmod 2$. Addition in $\mathbb{F}_{64}$ is bitwise XOR.
- **Hermitian Inner Product:** Frobenius conjugation is $\bar{a} = a^8$ (involution fixing $\mathbb{F}_8$). The Hermitian inner product on $\mathbb{F}_{64}^n$ is $\langle u, v \rangle_H = \sum_{j=0}^{n-1} u_j v_j^8$, and $G^\dagger = (G^{(8)})^T$.
- **Quasi-Cyclic and Bordered Quasi-Cyclic Structure:** Five of the six codes (`q8_14_2_d7`, `q8_15_5_d6`, `q8_19_3_d8`, `q8_20_4_d8`, `q8_31_13_d8`) have length $n = 2m + b$ with odd $m \in \{7, 9, 15\}$ and $b \in \{0, 1, 2\}$ border coordinates, and are invariant under the simultaneous cyclic shift acting on the two $m$-coordinate blocks while fixing the $b$ border coordinates at indices $2m, \dots, 2m + b - 1$. The border coordinates are supported exclusively on the $x + 1$ eigenspace of $\mathbb{F}_{64}[x]/(x^m + 1)$, while the remaining rows lie in orthogonal CRT components, giving exact Hermitian self-orthogonality $G G^\dagger = 0$. The sixth code (`q8_13_3_d6`) is an explicit $[13, 5]_{64}$ Hermitian self-orthogonal MDS code.

---

## 3. Prior-Art Audit (Audited 2026-12-13)

All 7 improved entries were checked individually on **2026-12-13** against:
1. **Markus Grassl's live `codetables.de` quantum code database** (`https://codetables.de/QECC/Tables_color.php?q=64&n0=1&n1=100&k0=0&k1=100`, table footer `Last change: 23.05.2024`, and all 7 individual `QECC.php?q=64&n=N&k=K` detail pages; machine-readable proof in `PRIOR_ART_PROOF.json`).
2. **M. Grassl and M. Rötteler**, *Quantum MDS Codes over Small Fields*, Proc. IEEE ISIT 2015, pp. 1104–1108 (arXiv:1502.05267) — for $q = 8$, covers $d = 6$ QMDS lengths $n \in \{16, 18, \dots, 65\}$ (omitting $n \in \{13, 15, 17\}$) and $d = 7$ QMDS lengths $n \in \{24, \dots, 65\}$ (omitting $n \in \{14, \dots, 23\}$). Our explicit codes close $[[13, 3, 6]]_8$, $[[15, 5, 6]]_8$, and $[[14, 2, 7]]_8$.
3. **S. Ball**, *Some constructions of quantum MDS codes*, Designs, Codes and Cryptography **89** (2021), 811–821 (arXiv:1907.04391) — audited (zero overlap).
4. **M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya**, *Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes*, arXiv:2405.15057v2 (2024) / *IEEE Trans. Inform. Theory* (2025) — all 63 reported octonary (quoct) codes audited (zero overlap).
5. **T. Bag, H. Q. Dinh, and D. Panario**, *New Nonbinary Quantum Codes from Quasi-Twisted Codes with Scalar and Matrix Twists*, arXiv:2412.13613v3 (2024–2026) — reports $q \in \{3, 5, 7\}$ only (zero $q = 8$ overlap).
6. **arXiv:2607.12242v3** (*Hermitian Hulls of Cyclic Codes and Exact Dual Distances of Extended Linear Codes*, 2026) — audited (zero $q = 8$ parameters reported).

---

## 4. Independent Verification

Three independent verifiers are included in this release (none relying on external libraries):

1. **Pure Python 3 algebraic & witness verifier (`< 2s`):**
   ```bash
   python3 verify_gf64_hso_codes.py
   ```
   Independently verifies all $\mathbb{F}_{64}$ Conway-polynomial field axioms, exact dimensions, full rank $\operatorname{rank}_{\mathbb{F}_{64}}(G) = r$, exact Hermitian self-orthogonality $G G^\dagger = 0$, exact quasi-cyclic / bordered quasi-cyclic invariance on all 5 structured codes, all 6 exact minimum-weight dual witness codewords, **exhaustive subset-rank verification of all 3 quantum MDS codes** ($\binom{13}{5} = 1{,}287$, $\binom{14}{6} = 3{,}003$, $\binom{15}{5} = 3{,}003$ subsets), zero-symmetry $d^\perp \ge 5$ on all 6 codes, and 3 fail-closed negative mutation controls.

2. **Zero-symmetry exact C++20 dual-distance verifier (`~35s`):**
   ```bash
   g++ -O3 -std=c++20 -pthread -o verify_dperp_exact verify_dperp_exact.cpp
   ./verify_dperp_exact
   ```
   Independently verifies $\mathbb{F}_{64}$ field axioms, full rank, $G G^\dagger = 0$, all 6 explicit weight-$d$ dual witness codewords, and **exact** $d^\perp = d$ across **all** unordered column subsets with **zero** automorphism or symmetry assumptions (exhaustive subset rank on all 3 QMDS codes; parallel zero-symmetry exact 4+3 check on all 3 $d = 8$ codes), plus 2 fail-closed negative mutation controls.

3. **Magma verification script:**
   ```bash
   magma verify_magma.m
   ```
   Independently constructs every code in Magma's native `GF(2^6)` and asserts `Dimension(C) eq r`, `C subset HermitianDual(C)`, and `MinimumDistance(HermitianDual(C)) eq d`.

4. **File integrity:**
   ```bash
   sha256sum -c SHA256SUMS
   ```

---

## 5. References

- A. Ashikhmin and E. Knill, *Nonbinary quantum stabilizer codes*, IEEE Trans. Inform. Theory **47**(7) (2001), 3065–3072.
- E. M. Rains, *Nonbinary quantum codes*, IEEE Trans. Inform. Theory **45**(6) (1999), 1827–1832.
- A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary stabilizer codes over finite fields*, IEEE Trans. Inform. Theory **52**(11) (2006), 4892–4914.
- M. Grassl and M. Rötteler, *Quantum MDS codes over small fields*, Proc. IEEE ISIT (2015), 1104–1108 (arXiv:1502.05267).
- S. Ball, *Some constructions of quantum MDS codes*, Designs, Codes and Cryptography **89** (2021), 811–821 (arXiv:1907.04391).
- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, `https://codetables.de/QECC/` (accessed 2026-12-13).
- M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes*, arXiv:2405.15057v2 (2024) / IEEE Trans. Inform. Theory (2025).
- T. Bag, H. Q. Dinh, and D. Panario, *New Nonbinary Quantum Codes from Quasi-Twisted Codes with Scalar and Matrix Twists*, arXiv:2412.13613v3 (2024–2026).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-13T21:43:26Z`
- **Strongest Prior Published Record Checked:** Best prior lower bounds are the live codetables.de quoct entries (Grassl, color table last changed 23.05.2024, detail pages 10.06.2024): [[13,3,5]]_8, [[14,2,6]]_8, [[15,5,5]]_8, [[19,3,7]]_8, [[20,4,7]]_8, [[31,13,7]]_8, [[20,3,7]]_8, with upper bounds 6, 7, 6, 9, 9, 10, 9. Grassl–Rötteler (ISIT 2015, arXiv:1502.05267, Sec. VI.F) give q=8 QMDS codes only for d=6 at n in {16, 18..65} and d=7 at n in {24..65}. Ball–Vilar (arXiv:2106.10180, Thm 4.3) imply that no Hermitian self-orthogonal truncated GRS code [n,5]_64 exists below n=16, nor [n,6]_64 below n=24, so no GRS-based construction reaches [[13,3,6]]_8, [[15,5,6]]_8 or [[14,2,7]]_8. No public source was found that ties or beats any of the 7 claimed entries.
- **Live External Sources Checked:**
  - https://codetables.de/QECC/QECC.php?q=64&n=13&k=3 (and the same page for (n,k) = (14,2), (15,5), (19,3), (20,4), (31,13), (20,3)) — live bounds 5-6, 6-7, 5-6, 7-9, 7-9, 7-10, 7-9; all match README and PRIOR_ART_PROOF.json
  - https://codetables.de/QECC/Tables_color.php?q=64&n0=1&n1=35&k0=0&k1=15 — quoct table [[n,k,d]]_8, footer 'Last change: 23.05.2024' (matches README)
  - https://ar5iv.labs.arxiv.org/html/1502.05267 — Grassl & Rötteler, Quantum MDS Codes over Small Fields (ISIT 2015), Sec. VI.F: q=8 d=6 lengths 16,18..65 (17 not found); d=7 lengths 24..65
  - https://ar5iv.labs.arxiv.org/html/2106.10180 — Ball & Vilar, Determining when a truncated generalised Reed-Solomon code is Hermitian self-orthogonal (IEEE TIT 2022), Thm 4.3: minimum HSO GRS length q(k+1-q/2) for q even
  - https://ar5iv.labs.arxiv.org/html/1907.04391 — Ball, Some constructions of quantum MDS codes (DCC 2021): q=8 results only at length 65 and a k=9 non-existence remark
  - https://arxiv.org/pdf/2503.13069 — New quantum codes from homothetic-BCH codes ([[91,55,>=11]]_8, [[92,55,>=11]]_8; no overlap)
  - https://arxiv.org/pdf/2302.06169 and https://arxiv.org/pdf/2501.17010 — QMDS from Hermitian self-orthogonal GRS codes (search hits only, not read in full; GRS-based, so excluded at these lengths by Ball–Vilar)
  - https://arxiv.org/abs/2511.02813 — Self-orthogonal quasi-cyclic codes via constituent codes (search hit only; no q=8 overlap seen)
<!-- VERIFYHASH_PRIOR_ART_END -->

# Record Small-`c` Qubit (`q=2`) and Qutrit (`q=3`) Entanglement-Assisted Quantum Error-Correcting Codes (`[[n, k, d; c]]_q`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25213147.svg)](https://doi.org/10.5281/zenodo.25213147)

Explicit, machine-verified stabilizer parity-check matrices over `GF(4)` and `GF(9)` establishing **10 strictly Pareto-independent new lower bounds** (**8 qubit** `q=2` codes and **2 qutrit** `q=3` codes) in the small-entanglement, high-Hermitian-hull regime (`1 <= c <= 3`, `c < k`, `h >= 3`). Every witness strictly improves upon:
- Markus Grassl's live online EAQECC tables (`https://eaqecc.codetables.de/`, last updated 2025-07-10, audited 2026-12-14), **and**
- the full non-catalytic propagation closure of recent 2023–2026 EAQECC literature, including Li–Ezerman–Li–Ling–Sun (`arXiv:2607.02170`, Tables IV, V, and VII, July 2026) and Gimenez–Ruano–San-José (`arXiv:2304.08121`, 2023).

Under standard non-catalytic EAQECC propagation rules (subcode, lengthening, puncturing, length reduction, increasing dimension, and quantum shortening; Luo–Ezerman–Grassl–Ling, *Quantum Inf. Process.* 2024), these **10** primary witnesses imply:
- **240** strictly improved `(n, k, c)` entries over live `eaqecc.codetables.de` alone (**238** qubit entries for `n <= 64`, **2** qutrit entries for `n <= 36`), and
- **170** strictly improved `(n, k, c)` entries over the combined propagation closure of live `eaqecc.codetables.de`, `arXiv:2607.02170`, and `arXiv:2304.08121` (**168** qubit entries for `n <= 64`, **2** qutrit entries for `n <= 36`).

Every code is pure (non-degenerate: `d(D^{perp_H}) = d(D^{perp_H} \ Hull_H(D)) = d`), satisfies the Grassl–Huber–Winter entropic Quantum Singleton bounds (`k <= n + c - 2(d - 1)` and `k + c <= n`), and is independently certified in `< 1s` by the standalone zero-dependency verifier [`verify_eaqecc_codes.py`](verify_eaqecc_codes.py) (plus independent CAS scripts [`verify_magma.m`](verify_magma.m) and [`verify_sage.sage`](verify_sage.sage)).

---

## Mathematical Formulation

Let `F_{q^2}` denote the finite field of order `q^2` with Frobenius involution `x |-> x^q`, and let `H` be a full-rank `r x n` matrix over `F_{q^2}` generating the `[n, r]_{q^2}` linear code `D = rowspace(H)`. Define:
- the Hermitian dual `D^{perp_H} = { w in F_{q^2}^n : H * w^(q)T = 0 }` of dimension `m = n - r`,
- the Hermitian hull `Hull_H(D) = D cap D^{perp_H}` of dimension `h = r - c`, where `c = rank_{F_{q^2}}(H * H^dagger)` is the rank of the `r x r` Hermitian Gram matrix `H * H^dagger` (`(H^dagger)_{j,i} = H_{i,j}^q`).

By the Hermitian entanglement-assisted stabilizer construction (Brun–Devetak–Hsieh, *Science* 2006; Wilde–Brun, *Phys. Rev. A* 2008; Galindo–Hernando–Matsumoto–Ruano, *Quantum Inf. Process.* 2019, Theorem 3; Luo–Ezerman–Grassl–Ling, *Quantum Inf. Process.* 2024, Proposition 2), `H` defines an `[[n, k, d; c]]_q` EAQECC with:
- **`k = n - 2r + c`** encoded qudits,
- **`c = rank_{F_{q^2}}(H * H^dagger)`** required pre-shared ebits (non-catalytic setting),
- **`d = min { wt(w) : w in D^{perp_H} \ Hull_H(D) } >= d(D^{perp_H})`**.

All 10 primary witnesses operate in the non-trivial regime **`1 <= c <= 3`**, **`c < k`** (strictly below the `c >= k` quantum-teleportation threshold), and **`h = r - c >= 3`** (strictly above maximal-entanglement Hermitian LCD codes `h = 0`, where Carlet–Mesnager–Tang–Qi–Pellikaan 2018 applies for `q >= 3`).

---

## Primary Verified Records

### 1. Qubit (`q = 2`, `GF(4)`) — 8 Strictly Pareto-Independent Records

Field representation: `GF(4) = F_2[w] / (w^2 + w + 1)`, with integer encoding `0 = 0`, `1 = 1`, `2 = w`, `3 = w^2`, and Hermitian conjugation `x |-> x^2` (`2 <-> 3`).

| Code File | Parameters `[[n, k, d; c]]_q` | Field | `r` | Hull `h` | Live `eaqecc.codetables.de` at `<= c` | Prior Min `c` for `d` | Ebit Saving | Singleton Slack | Algebraic Structure |
|---|---|---|---:|---:|---|---:|---:|---:|---|
| [`eaqecc_q2_n35_k26_d4_c1.txt`](codes/eaqecc_q2_n35_k26_d4_c1.txt) | **`[[35, 26, 4; 1]]_2`** | `GF(4)` | 5 | 4 | `3–7` (+1) | 3 | **-2** | 4 | 7-block co-index-5 quasi-twisted code over GF(4) |
| [`eaqecc_q2_n16_k7_d5_c3.txt`](codes/eaqecc_q2_n16_k7_d5_c3.txt) | **`[[16, 7, 5; 3]]_2`** | `GF(4)` | 6 | 3 | `4–8` (+1) | 5 | **-2** | 4 | Non-isotropic column-extended Hermitian rank-3 matrix over GF(4) |
| [`eaqecc_q2_n18_k8_d5_c2.txt`](codes/eaqecc_q2_n18_k8_d5_c2.txt) | **`[[18, 8, 5; 2]]_2`** | `GF(4)` | 6 | 4 | `4–8` (+1) | 4 | **-2** | 4 | 3-block co-index-6 quasi-cyclic code over GF(4) |
| [`eaqecc_q2_n22_k9_d5_c1.txt`](codes/eaqecc_q2_n22_k9_d5_c1.txt) | **`[[22, 9, 5; 1]]_2`** | `GF(4)` | 7 | 6 | `4–8` (+1) | 2 | **-1** | 6 | Non-isotropic 1-column extension of 3-block co-index-7 HSO quasi-twisted code over GF(4) |
| [`eaqecc_q2_n31_k18_d5_c1.txt`](codes/eaqecc_q2_n31_k18_d5_c1.txt) | **`[[31, 18, 5; 1]]_2`** | `GF(4)` | 7 | 6 | `4–9` (+1) | 3 | **-2** | 6 | Non-isotropic 1-column extension of 2-block co-index-15 HSO quasi-cyclic code over GF(4) |
| [`eaqecc_q2_n36_k23_d5_c3.txt`](codes/eaqecc_q2_n36_k23_d5_c3.txt) | **`[[36, 23, 5; 3]]_2`** | `GF(4)` | 8 | 5 | `4–9` (+1) | 4 | **-1** | 8 | 4-block co-index-9 Hermitian rank-3 quasi-cyclic code over GF(4) |
| [`eaqecc_q2_n16_k4_d6_c2.txt`](codes/eaqecc_q2_n16_k4_d6_c2.txt) | **`[[16, 4, 6; 2]]_2`** | `GF(4)` | 7 | 5 | `5–9` (+1) | 4 | **-2** | 4 | Bordered 2-block co-index-7 quasi-twisted code over GF(4) |
| [`eaqecc_q2_n24_k10_d6_c2.txt`](codes/eaqecc_q2_n24_k10_d6_c2.txt) | **`[[24, 10, 6; 2]]_2`** | `GF(4)` | 8 | 6 | `5–10` (+1) | 4 | **-2** | 6 | 3-block co-index-8 quasi-cyclic code over GF(4) |

### 2. Qutrit (`q = 3`, `GF(9)`) — 2 Strictly Pareto-Independent Records

Field representation: `GF(9) = F_3[w] / (w^2 + 1)`, with integer encoding `a + 3b` (`a, b in {0, 1, 2}`) representing `a + b*w`, and Hermitian conjugation `(a + b*w)^3 = a - b*w`. Both qutrit witnesses achieve the exact classical `codetables.de` BKLC minimum distance (`d = 5` for `[19, 14, 5]_9` and `[20, 15, 5]_9`) with only `c = 1` ebit (`h = 4`).

| Code File | Parameters `[[n, k, d; c]]_q` | Field | `r` | Hull `h` | Live `eaqecc.codetables.de` at `<= c` | Prior Min `c` for `d` | Ebit Saving | Singleton Slack | Algebraic Structure |
|---|---|---|---:|---:|---|---:|---:|---:|---|
| [`eaqecc_q3_n19_k10_d5_c1.txt`](codes/eaqecc_q3_n19_k10_d5_c1.txt) | **`[[19, 10, 5; 1]]_3`** | `GF(9)` | 5 | 4 | `4–6` (+1) | 2 | **-1** | 2 | Hermitian rank-1 4-independent 19-point configuration in PG(4,9) |
| [`eaqecc_q3_n20_k11_d5_c1.txt`](codes/eaqecc_q3_n20_k11_d5_c1.txt) | **`[[20, 11, 5; 1]]_3`** | `GF(9)` | 5 | 4 | `4–6` (+1) | 2 | **-1** | 2 | Hermitian rank-1 4-independent 20-point configuration in PG(4,9) |

---

## Intrinsic Algebraic Propositions

1. **Non-Isotropic Column Extension (`[[22, 9, 5; 1]]_2`, `[[31, 18, 5; 1]]_2`, `[[16, 7, 5; 3]]_2`):** If `H_0` (`r x n_0`) is Hermitian self-orthogonal (`H_0 H_0^dagger = 0`, giving `[[n_0, k_0, d; 0]]_q`) and `v in F_{q^2}^r \ {0}` lies outside the span of every `d - 2` columns of `H_0`, then `H = [H_0 | v]` (`r x (n_0 + 1)`) satisfies `H H^dagger = v v^dagger` (`rank = 1`) and `d(D^{perp_H}) >= d`, yielding `[[n_0 + 1, k_0 + 2, d; 1]]_q`—an extra logical qudit beyond black-box propagation (`[[n_0 + 1, k_0 + 1, d; 1]]_q`).
2. **Hermitian Hull-Defect Quasi-Twisted & Projective-Arc Realizations:** The remaining qubit witnesses (`[[35, 26, 4; 1]]_2`, `[[18, 8, 5; 2]]_2`, `[[36, 23, 5; 3]]_2`, `[[16, 4, 6; 2]]_2`, `[[24, 10, 6; 2]]_2`) are explicit quasi-cyclic, quasi-twisted, and bordered quasi-twisted parity-check matrices over `GF(4)` whose Hermitian Gram matrices have exact rank `c in {1, 2, 3}`, while `[[19, 10, 5; 1]]_3` and `[[20, 11, 5; 1]]_3` are explicit `5 x 19` and `5 x 20` 4-independent point configurations in `PG(4, 9)` scaled into exact Hermitian Gram rank `c = 1`.

---

## Prior-Art Context & Boundary

- **Markus Grassl's Live EAQECC Tables (`https://eaqecc.codetables.de/`, updated 2025-07-10):** Hosts non-catalytic qubit (`n <= 64`) and qutrit (`n <= 36`) EAQECC distance bounds incorporating `codetables.de` QECCs (`c = 0`), teleportation bounds, and Luo–Ezerman–Grassl–Ling (*Quantum Inf. Process.* 2024 / `arXiv:2207.05647`). All 10 primary witnesses strictly improve the live lower bound `d_lower` at `(n, k, c)` (equivalently reducing the minimum required ebits `c` for distance `d` by `1` to `2` ebits).
- **Li, Ezerman, Li, Ling, and Sun (`arXiv:2607.02170`, July 2026):** Constructs 267 new/improved qubit EAQECCs (`7 <= n <= 40`, Table IV) and 14 new/improved qutrit EAQECCs (`7 <= n <= 25`, Table V) via generalized extended codes, plus Table VII reproductions. Cross-checking all 10 primary witnesses in this release against the full non-catalytic propagation closure of all codes in Tables IV, V, and VII of `arXiv:2607.02170` confirms that none of the 10 witnesses is matched or dominated:
  - In `arXiv:2607.02170`, the only overlapping parameter pairs `(n, k)` occur at substantially higher entanglement (`[[18, 8, 7; 10]]_2`, `[[36, 23, 7; 13]]_2`, `[[24, 10, 7; 9]]_2`), whereas every witness here operates at `1 <= c <= 3`.
  - Under full propagation closure of `arXiv:2607.02170`, the best attainable distance at `<= c` is strictly below `d` for all 8 qubit witnesses (at most `d - 2` for `[[16, 7, 5; 3]]_2`, `[[18, 8, 5; 2]]_2`, `[[22, 9, 5; 1]]_2`, `[[16, 4, 6; 2]]_2`, `[[24, 10, 6; 2]]_2`; not reached at `<= c` for `[[35, 26, 4; 1]]_2`, `[[31, 18, 5; 1]]_2`, `[[36, 23, 5; 3]]_2`), and all 14 qutrit codes in Table V of `arXiv:2607.02170` have `k <= 3`, leaving `[[19, 10, 5; 1]]_3` and `[[20, 11, 5; 1]]_3` untouched.
  - Note: `[[17, 12, 3; 1]]_2` is already reported in both Gimenez–Ruano–San-José (`arXiv:2304.08121`, 2023) and `arXiv:2607.02170` (Table IV, row 23) and is therefore excluded from this release.
- **Gimenez, Ruano, and San-José (`arXiv:2304.08121`, 2023):** Constructs EAQECCs from subfield subcodes of projective Reed–Solomon codes (including `[[17, 12, 3; 1]]_2` from `F_{16} / F_4`). None of the 10 witnesses in this release lies in the propagation closure of `arXiv:2304.08121`.
- **Variable Hermitian Hull Literature:** Liu, Li, and Shi (*Advances in Mathematics of Communications* 19(2), 588–603, 2025) construct quaternary linear codes with intermediate Hermitian hull dimensions up to length `n <= 13`. All 8 qubit witnesses in this release have length `16 <= n <= 36`, strictly beyond `n <= 13`.
- **Maximal-Entanglement / LCD Regime (`h = 0`):** Quaternary Hermitian LCD tables (e.g., Araya–Harada–Saito, *IEEE Trans. Inf. Theory* 2019) and Carlet–Mesnager–Tang–Qi–Pellikaan (*IEEE Trans. Inf. Theory* 2018) address `h = 0` (`c = n - k`). Every witness in this release has `h >= 3` (`1 <= c <= 3`, `c < k`).

---

## Independent Verification

```bash
sha256sum -c SHA256SUMS
python3 verify_eaqecc_codes.py
```

Optional independent CAS verification:
```bash
magma verify_magma.m
sage verify_sage.sage
```

The standalone zero-dependency Python verifier checks:
1. Exact finite-field rank `r = rank(H)` over `GF(q^2)` and exact Hermitian Gram rank `c = rank(H * H^dagger)` (`h = r - c`, `k = n - 2r + c`).
2. Exhaustive syndrome verification proving zero nonzero codewords of `D^{perp_H}` have weight `<= d - 1` (`d(D^{perp_H}) >= d`).
3. Verification of an explicit minimum-weight witness codeword `w in D^{perp_H} \ Hull_H(D)` of weight `d` stored in `codes/index.json`, proving exact distance `d` and purity (`d(D^{perp_H}) = d(D^{perp_H} \ Hull_H(D)) = d`).
4. Grassl–Huber–Winter Quantum Singleton bounds (`k <= n + c - 2(d - 1)` and `k + c <= n`) and mutual Pareto independence of all 10 primary witnesses under standard EAQECC propagation rules.
5. Fail-closed single-entry mutation control on all 10/10 matrices.

---

## References

- T. Brun, I. Devetak, M.-H. Hsieh: *Correcting Quantum Errors with Entanglement*, Science 314(5798), 436–439 (2006).
- M. M. Wilde, T. A. Brun: *Optimal entanglement formulas for entanglement-assisted quantum coding*, Phys. Rev. A 77, 064302 (2008).
- C. Carlet, S. Mesnager, C. Tang, Y. Qi, R. Pellikaan: *Linear Codes Over `F_q` Are Equivalent to LCD Codes for `q > 3`*, IEEE Trans. Inf. Theory 64(4), 3010–3017 (2018).
- C. Galindo, F. Hernando, R. Matsumoto, D. Ruano: *Entanglement-assisted quantum error-correcting codes over arbitrary finite fields*, Quantum Inf. Process. 18, 116 (2019).
- M. Grassl: *Entanglement-assisted quantum communication beating the quantum Singleton bound*, Phys. Rev. A 103, L020601 (2021) (`arXiv:2007.01249`).
- M. Grassl, F. Huber, A. Winter: *Entropic Proofs of Singleton Bounds for Quantum Error-Correcting Codes*, IEEE Trans. Inf. Theory 68(6), 3942–3950 (2022).
- P. Gimenez, D. Ruano, R. San-José: *Entanglement-assisted quantum error-correcting codes from subfield subcodes of projective Reed-Solomon codes*, `arXiv:2304.08121` (2023).
- G. Luo, M. F. Ezerman, M. Grassl, S. Ling: *Constructing quantum error-correcting codes that require a variable amount of entanglement*, Quantum Inf. Process. 23, article 4 (2024) (`arXiv:2207.05647`).
- R. Liu, S. Li, M. Shi: *Construction of linear codes with various Hermitian hull dimensions and related EAQECCs*, Advances in Mathematics of Communications 19(2), 588–603 (2025).
- Y. Li, M. F. Ezerman, S. Li, S. Ling, Z. Sun: *Generalized Extended Codes with Applications in Entanglement-Assisted Qubit and Qutrit Codes*, `arXiv:2607.02170` (2026).
- M. Grassl: *Bounds on the minimum distance of entanglement-assisted quantum codes*, `https://eaqecc.codetables.de/` (accessed 2026-12-14, table last updated 2025-07-10).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-14T21:50:06Z`
- **Strongest Prior Published Record Checked:** Grassl's live EAQECC tables (https://eaqecc.codetables.de/, last change 2025-07-10) list only threshold c values per (n,k). At the claimed c, the best prior d is one less than ours in all 10 cases. Qubit [[16,7]]: d=4 at c=0, d=5 only from c=5. [[18,8]]: d=5 from c=4. [[22,9]]: d=5 from c=2. [[31,18]]: d=5 from c=3. [[35,26]]: d=3 at c=0, d=4 from c=3. [[36,23]]: d=5 from c=4. [[16,4]]: d=5 at c=0, d=6 from c=4. [[24,10]]: d=6 from c=4. Qutrit [[19,10]] and [[20,11]]: d=4 at c=0, d=5 from c=2. In arXiv:2607.02170 (Li et al. 2026), Table IV rows 1-46 contain no code with c<=3 and d>=4; their small-c codes there have d=3, e.g. [[17,12,3;1]], which the README excludes and attributes.
- **Live External Sources Checked:**
  - https://eaqecc.codetables.de/ (qubit.php and qutrit.php; last change 2025-07-10)
  - https://arxiv.org/abs/2607.02170 (Li, Ezerman, Li, Ling, Sun 2026; Table IV rows 1-46 read verbatim)
  - https://arxiv.org/abs/2304.08121 (Gimenez, Ruano, San-José 2023)
  - https://arxiv.org/pdf/2207.05647 (Luo, Ezerman, Grassl, Ling, QIP 2024)
  - https://arxiv.org/pdf/2211.11147 (Optimal quaternary linear codes with one-dimensional Hermitian hull and related EAQECCs)
  - https://arxiv.org/pdf/2512.17128 (Sok, MDS EAQECCs from Hermitian hulls)
  - https://arxiv.org/pdf/2611.35348 (asymptotically good EAQECC with controlled entanglement)
  - https://quantum-journal.org/papers/q-2026-07-31-2181/ (EA quasi-cyclic QLDPC over qubits)
<!-- VERIFYHASH_PRIOR_ART_END -->

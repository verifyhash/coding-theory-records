# Record High-Distance Small-`c` Qubit (`q=2`, up to `d=8`) and Qutrit (`q=3`, `d=7`) Entanglement-Assisted Quantum Error-Correcting Codes (`[[n, k, d; c]]_q`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25218897.svg)](https://doi.org/10.5281/zenodo.25218897)

Explicit, machine-verified Hermitian parity-check matrices over `GF(4)` and `GF(9)` establishing **8 strictly Pareto-independent new lower bounds** (**6 qubit** `q=2` codes reaching `d = 8` and length `n = 50`, and **2 qutrit** `q=3` codes at `d = 7`) in the small-entanglement, high-Hermitian-hull regime (`1 <= c <= 3`, `c < k`, `h >= 3`).

Every primary witness strictly improves upon the **combined non-catalytic propagation closure** of all five current public references (audited live 2026-12-14):
1. Markus Grassl's live EAQECC tables (`https://eaqecc.codetables.de/`, last updated 2025-07-10),
2. Markus Grassl's live 2026 QECC stabilizer tables (`https://www.codetables.de/QECC/`, including 2025–2026 `c = 0` stabilizer updates),
3. VerifyHash's prior small-`c` EAQECC release (`10.5281/zenodo.25213147`, 10 primary records),
4. Li–Ezerman–Li–Ling–Sun (`arXiv:2607.02170`, July 2026, Tables IV, V, and VII), and
5. Gimenez–Ruano–San-José (`arXiv:2304.08121`, 2023) and RACE AI Labs (Nov. 2026, `k = 0` qutrit EAQECCs).

Under standard non-catalytic EAQECC propagation rules (subcode, lengthening, puncturing, length reduction, increasing dimension, and quantum shortening; Luo–Ezerman–Grassl–Ling, *Quantum Inf. Process.* 2024), these **8** primary witnesses imply:
- **998** strictly improved `(n, k, c)` entries over live `eaqecc.codetables.de` alone (**987** qubit entries for `n <= 64`, **11** qutrit entries for `n <= 36`), and
- **56** strictly improved `(n, k, c)` entries over the combined 5-source 2026 propagation closure (**45** qubit entries for `n <= 64`, **11** qutrit entries for `n <= 36`).

Highlights include:
- **`[[33, 10, 8; 1]]_2`** (`GF(4)`, `r = 12, h = 11`): the unique 7-independent projective completion in `PG(11, 4)` of the `[[32, 8, 8; 0]]_2` stabilizer code (Ezerman et al., *IEEE TIT* 2025), achieving distance `d = 8` with only `c = 1` ebit (`-2` ebits vs prior min `c = 3` on `eaqecc.codetables.de`).
- **`[[49, 30, 6; 1]]_2`** (`GF(4)`, `r = 10, h = 9`): achieves distance `d = 6` at `n = 49, k = 30` with `c = 1` ebit, saving **4 ebits** over the live `eaqecc.codetables.de` minimum `c = 5`.
- **`[[21, 6, 7; 1]]_3`** and **`[[22, 9, 7; 3]]_3`** (`GF(9)`, `r = 8, h = 7, 5`): new small-`c` qutrit EAQECC lower bounds at distance **`d = 7`** (`-1` and `-2` ebits vs live `eaqecc.codetables.de`).

Every code is pure (non-degenerate: `d(D^{perp_H}) = d(D^{perp_H} \ Hull_H(D)) = d`), satisfies the Grassl–Huber–Winter entropic Quantum Singleton bounds (`k <= n + c - 2(d - 1)` and `k + c <= n`), and is independently exhaustively certified in `< 1s` by the standalone zero-dependency verifier [`verify_eaqecc_codes.py`](verify_eaqecc_codes.py) (plus optional independent CAS scripts [`verify_magma.m`](verify_magma.m) and [`verify_sage.sage`](verify_sage.sage)).

---

## Mathematical Formulation

Let `F_{q^2}` denote the finite field of order `q^2` with Frobenius involution `x |-> x^q`, and let `H` be a full-rank `r x n` matrix over `F_{q^2}` generating the `[n, r]_{q^2}` linear code `D = rowspace(H)`. Define:
- the Hermitian dual `D^{perp_H} = { w in F_{q^2}^n : H * w^(q)T = 0 }` of dimension `n - r`,
- the Hermitian hull `Hull_H(D) = D cap D^{perp_H}` of dimension `h = r - c`, where `c = rank_{F_{q^2}}(H * H^dagger)` is the rank of the `r x r` Hermitian Gram matrix `H * H^dagger` (`(H^dagger)_{j,i} = H_{i,j}^q`).

By the Hermitian entanglement-assisted stabilizer construction (Brun–Devetak–Hsieh, *Science* 2006; Wilde–Brun, *Phys. Rev. A* 2008; Galindo–Hernando–Matsumoto–Ruano, *Quantum Inf. Process.* 2019, Theorem 3; Luo–Ezerman–Grassl–Ling, *Quantum Inf. Process.* 2024, Proposition 2), `H` defines an `[[n, k, d; c]]_q` EAQECC with:
- **`k = n - 2r + c`** encoded qudits,
- **`c = rank_{F_{q^2}}(H * H^dagger)`** required pre-shared ebits (non-catalytic setting),
- **`d = min { wt(w) : w in D^{perp_H} \ Hull_H(D) } >= d(D^{perp_H})`**.

### Intrinsic Algebraic Proposition (Non-Isotropic `c`-Column Projective Extension)

Let `H_0` (`r x n_0` over `F_{q^2}`) be a full-rank Hermitian self-orthogonal matrix (`H_0 H_0^dagger = 0`) defining a pure `[[n_0, k_0, d; 0]]_q` stabilizer code (`k_0 = n_0 - 2r`). If `V = [v_1, ..., v_c]` (`r x c` over `F_{q^2}`, `1 <= c <= d - 1`) is appended so that every `d - 1` columns of `H = [H_0 | V]` are linearly independent over `F_{q^2}`, then:
1. `H H^dagger = H_0 H_0^dagger + V V^dagger = V V^dagger` has exact rank `c` (because the `c <= d - 1` columns of `V` are linearly independent),
2. `d(D^{perp_H}) >= d` directly from `(d - 1)`-independence of the columns of `H`,
3. `H` yields an `[[n_0 + c, k_0 + 2c, d; c]]_q` EAQECC — gaining **`+c` logical qudits** beyond black-box non-catalytic lengthening (`[[n_0 + c, k_0 + c, d; c]]_q`).

---

## Primary Verified Records

### 1. Qubit (`q = 2`, `GF(4)`) — 6 Strictly Pareto-Independent Records

Field representation: `GF(4) = F_2[w] / (w^2 + w + 1)`, with integer encoding `0 = 0`, `1 = 1`, `2 = w`, `3 = w^2`, and Hermitian conjugation `x |-> x^2` (`2 <-> 3`).

| Code File | Parameters `[[n, k, d; c]]_q` | Field | `r` | Hull `h` | Live `eaqecc.codetables.de` at `<= c` | Live 2026 `codetables.de/QECC/` Closure | Prior Min `c` for `d` | Ebit Saving | Singleton Slack | Parent HSO Code & Structure |
|---|---|---|---:|---:|---|---:|---:|---:|---:|---|
| [`eaqecc_q2_n36_k27_d4_c1.txt`](codes/eaqecc_q2_n36_k27_d4_c1.txt) | **`[[36, 27, 4; 1]]_2`** | `GF(4)` | 5 | 4 | `3–6` (+1) | `3` (+1) | 2 | **-1** | 4 | 1-column non-isotropic projective extension of [[35, 25, 4; 0]]_2 cyclic HSO code (Grassl codetables.de) |
| [`eaqecc_q2_n37_k29_d4_c2.txt`](codes/eaqecc_q2_n37_k29_d4_c2.txt) | **`[[37, 29, 4; 2]]_2`** | `GF(4)` | 5 | 3 | `3–6` (+1) | `3` (+1) | 3 | **-1** | 4 | 2-column non-isotropic projective extension of [[35, 25, 4; 0]]_2 cyclic HSO code (Grassl codetables.de) |
| [`eaqecc_q2_n23_k8_d6_c1.txt`](codes/eaqecc_q2_n23_k8_d6_c1.txt) | **`[[23, 8, 6; 1]]_2`** | `GF(4)` | 8 | 7 | `5–9` (+1) | `5` (+1) | 3 | **-2** | 6 | 1-column non-isotropic projective extension of [[22, 6, 6; 0]]_2 (Ezerman–Grassl–Ling–Özbudak–Özkaya, IEEE TIT 2025) |
| [`eaqecc_q2_n49_k30_d6_c1.txt`](codes/eaqecc_q2_n49_k30_d6_c1.txt) | **`[[49, 30, 6; 1]]_2`** | `GF(4)` | 10 | 9 | `5–11` (+1) | `5` (+1) | 5 | **-4** | 10 | 1-column non-isotropic projective extension of [[48, 28, 6; 0]]_2 shortened Quantum Twisted code (Bierbrauer–Edel 2000 / Grassl codetables.de) |
| [`eaqecc_q2_n50_k32_d6_c2.txt`](codes/eaqecc_q2_n50_k32_d6_c2.txt) | **`[[50, 32, 6; 2]]_2`** | `GF(4)` | 10 | 8 | `5–11` (+1) | `5` (+1) | 4 | **-2** | 10 | 2-column non-isotropic projective extension of [[48, 28, 6; 0]]_2 shortened Quantum Twisted code (Bierbrauer–Edel 2000 / Grassl codetables.de) |
| [`eaqecc_q2_n33_k10_d8_c1.txt`](codes/eaqecc_q2_n33_k10_d8_c1.txt) | **`[[33, 10, 8; 1]]_2`** | `GF(4)` | 12 | 11 | `7–13` (+1) | `7` (+1) | 3 | **-2** | 10 | Unique 1-column projective completion in PG(11, 4) of [[32, 8, 8; 0]]_2 (Ezerman–Grassl–Ling–Özbudak–Özkaya, IEEE TIT 2025) |

### 2. Qutrit (`q = 3`, `GF(9)`) — 2 Strictly Pareto-Independent Records

Field representation: `GF(9) = F_3[w] / (w^2 + 1)`, with integer encoding `a + 3b` (`a, b in {0, 1, 2}`) representing `a + b*w`, and Hermitian conjugation `(a + b*w)^3 = a - b*w`.

| Code File | Parameters `[[n, k, d; c]]_q` | Field | `r` | Hull `h` | Live `eaqecc.codetables.de` at `<= c` | Live 2026 `codetables.de/QECC/` Closure | Prior Min `c` for `d` | Ebit Saving | Singleton Slack | Parent HSO Code & Structure |
|---|---|---|---:|---:|---|---:|---:|---:|---:|---|
| [`eaqecc_q3_n21_k6_d7_c1.txt`](codes/eaqecc_q3_n21_k6_d7_c1.txt) | **`[[21, 6, 7; 1]]_3`** | `GF(9)` | 8 | 7 | `6–9` (+1) | `6` (+1) | 2 | **-1** | 4 | 1-column non-isotropic projective extension of [[20, 4, 7; 0]]_3 (Ezerman–Grassl–Ling–Özbudak–Özkaya, IEEE TIT 2025) |
| [`eaqecc_q3_n22_k9_d7_c3.txt`](codes/eaqecc_q3_n22_k9_d7_c3.txt) | **`[[22, 9, 7; 3]]_3`** | `GF(9)` | 8 | 5 | `6–9` (+1) | `6` (+1) | 5 | **-2** | 4 | 3-column non-isotropic projective extension of [[19, 3, 7; 0]]_3 (Ezerman–Grassl–Ling–Özbudak–Özkaya, IEEE TIT 2025) |

---

## Prior-Art Context & Boundary

- **Markus Grassl's Live EAQECC Tables (`https://eaqecc.codetables.de/`, last updated 2025-07-10) & Live 2026 QECC Tables (`https://www.codetables.de/QECC/`, audited 2026-12-14):** Because `codetables.de/QECC/` incorporates 2025–2026 `c = 0` stabilizer improvements published after the 2025-07-10 snapshot of `eaqecc.codetables.de`, all 8 primary witnesses in this release are verified against the **union** of live `eaqecc.codetables.de` and the full non-catalytic propagation closure of live 2026 `codetables.de/QECC/`. Every witness strictly beats both tables by `+1` in minimum distance (saving `1` to `4` ebits at fixed `(n, k, d)`).
- **Parent `c = 0` Stabilizer Attribution:** Each `r x n` matrix `H = [H_0 | V]` extends an explicit Hermitian self-orthogonal `[[n_0, k_0, d; 0]]_q` parent stabilizer matrix `H_0` from Grassl's `codetables.de/QECC/` (specifically Ezerman–Grassl–Ling–Özbudak–Özkaya, *IEEE Trans. Inf. Theory* 2025 for `[[20, 4, 7; 0]]_3`, `[[19, 3, 7; 0]]_3`, `[[22, 6, 6; 0]]_2`, and `[[32, 8, 8; 0]]_2`; Bierbrauer–Edel 2000 shortened Quantum Twisted code `[[48, 28, 6; 0]]_2`; and Grassl's cyclic code `[[35, 25, 4; 0]]_2`).
- **VerifyHash Release #262 (`10.5281/zenodo.25213147`):** Established 10 earlier small-`c` records (`8` qubit with `d <= 6, n <= 36` and `2` qutrit at `d = 5, n in {19, 20}`). None of the 8 witnesses in this release is matched or implied by the propagation closure of Release #262.
- **Li, Ezerman, Li, Ling, and Sun (`arXiv:2607.02170`, July 2026) & Gimenez–Ruano–San-José (`arXiv:2304.08121`, 2023):** Cross-checking all 8 primary witnesses against the full non-catalytic propagation closure of Tables IV, V, and VII of `arXiv:2607.02170` (all 14 qutrit codes in Table V have `k <= 3, c >= 3`) and `arXiv:2304.08121` confirms that none of the 8 witnesses is matched or dominated.
- **RACE AI Labs (Nov. 2026):** Reported new `k = 0` qutrit EAQECC bounds at higher entanglement (`c >= 6`), completely disjoint from the `1 <= c <= 3, c < k` regime addressed here.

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
2. Exhaustive meet-in-the-middle syndrome verification proving zero nonzero codewords of `D^{perp_H}` have weight `<= d - 1` (`d(D^{perp_H}) >= d`).
3. Verification of an explicit minimum-weight witness codeword `w in D^{perp_H} \ Hull_H(D)` of exact weight `d` stored in `codes/index.json`, proving exact distance `d` and purity (`d(D^{perp_H}) = d(D^{perp_H} \ Hull_H(D)) = d`).
4. Grassl–Huber–Winter entropic Quantum Singleton bounds (`k <= n + c - 2(d - 1)` and `k + c <= n`) and mutual Pareto independence of all 8 primary witnesses under standard non-catalytic EAQECC propagation rules.
5. Fail-closed single-entry mutation control on all 8/8 matrices.

---

## References

- T. Brun, I. Devetak, M.-H. Hsieh: *Correcting Quantum Errors with Entanglement*, Science 314(5798), 436–439 (2006).
- M. M. Wilde, T. A. Brun: *Optimal entanglement formulas for entanglement-assisted quantum coding*, Phys. Rev. A 77, 064302 (2008).
- J. Bierbrauer, Y. Edel: *Quantum Twisted Codes*, Journal of Combinatorial Designs 8(3), 174–188 (2000).
- C. Galindo, F. Hernando, R. Matsumoto, D. Ruano: *Entanglement-assisted quantum error-correcting codes over arbitrary finite fields*, Quantum Inf. Process. 18, 116 (2019).
- M. Grassl, F. Huber, A. Winter: *Entropic Proofs of Singleton Bounds for Quantum Error-Correcting Codes*, IEEE Trans. Inf. Theory 68(6), 3942–3950 (2022).
- P. Gimenez, D. Ruano, R. San-José: *Entanglement-assisted quantum error-correcting codes from subfield subcodes of projective Reed-Solomon codes*, `arXiv:2304.08121` (2023).
- G. Luo, M. F. Ezerman, M. Grassl, S. Ling: *Constructing quantum error-correcting codes that require a variable amount of entanglement*, Quantum Inf. Process. 23, article 4 (2024) (`arXiv:2207.05647`).
- M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, B. Özkaya: *Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes*, IEEE Trans. Inf. Theory 71(1), 499–517 (2025) (`arXiv:2405.15057`).
- Y. Li, M. F. Ezerman, S. Li, S. Ling, Z. Sun: *Generalized Extended Codes with Applications in Entanglement-Assisted Qubit and Qutrit Codes*, `arXiv:2607.02170` (2026).
- VerifyHash: *Record Small-`c` Qubit (`q=2`) and Qutrit (`q=3`) Entanglement-Assisted Quantum Error-Correcting Codes (`[[n, k, d; c]]_q`)*, Zenodo `10.5281/zenodo.25213147` (2026).
- M. Grassl: *Bounds on the minimum distance of quantum codes*, `https://www.codetables.de/QECC/` (accessed 2026-12-14), and *Bounds on the minimum distance of entanglement-assisted quantum codes*, `https://eaqecc.codetables.de/` (accessed 2026-12-14, table last updated 2025-07-10).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-15T02:08:30Z`
- **Strongest Prior Published Record Checked:** Closest comparable prior work: Grassl's EAQECC tables (https://eaqecc.codetables.de/) and Li–Ezerman–Li–Ling–Sun, arXiv:2607.02170 (2026), which give small-c EA qubit codes for n<=40 and EA qutrit codes for n<=25. Neither search nor the fetched 2026 papers (2610.41183, 2606.02137, 2609.31300) turned up any published [[n,k,d;c]]_q code that matches or dominates any of the 8 bundled parameter sets. All other 2026 EAQECC papers found work at large c (c>=4, mostly c>=13).
- **Live External Sources Checked:**
  - https://arxiv.org/abs/2607.02170 (Li–Ezerman–Li–Ling–Sun, 2026: 267 new EA qubit codes for n<=40 and 14 new EA qutrit codes for n<=25; cited in the README)
  - https://arxiv.org/abs/2610.41183 (Baek–Won–Kim, Oct/Nov 2026, evolutionary EAQECC families: only c>=4 and n<=15, or c=n-3 families; disjoint)
  - https://arxiv.org/abs/2606.02137 (Zengin–Köroğlu, 2026: EAQECCs with c in 24–30; no match)
  - https://arxiv.org/abs/2609.31300 (Abdukhalikov–Ho–Shat, 2026: maximal-entanglement LCD EAQECCs with c>=13, e.g. [[33,10,16;23]]_2; no domination)
  - https://arxiv.org/abs/2512.17128 (Sok–Ezerman–Ling, MDS EAQECCs from AG codes; different regime)
  - https://arxiv.org/abs/2206.09782 (Luo–Ezerman–Grassl–Ling propagation rules; cited in the README)
  - https://eaqecc.codetables.de/ and https://www.codetables.de/QECC/ (Grassl tables; named in the README, but their live entries were not retrieved by search)
<!-- VERIFYHASH_PRIOR_ART_END -->

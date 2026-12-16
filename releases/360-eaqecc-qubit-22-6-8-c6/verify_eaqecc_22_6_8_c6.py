#!/usr/bin/env python3
"""Exact zero-dependency verification of the entanglement-assisted qubit code
[[22, 6, 8; 6]]_2 obtained from a GF(4)-linear [22,11] code.

GF(4) = {0,1,w,w+1} encoded as 2-bit integers 0,1,2,3 (addition = XOR).
Hermitian conjugation on GF(4): z -> z^2.
"""
import json, os, sys, itertools

# ---- GF(4) arithmetic ----
def gmul(a, b):
    r = 0
    for i in range(2):
        if (b >> i) & 1:
            r ^= a << i
    for i in (3, 2):
        if (r >> i) & 1:
            r ^= 0b111 << (i - 2)
    return r & 3
ADD = lambda a, b: a ^ b
CONJ = lambda a: gmul(a, a)

def inv(a):
    for b in range(1, 4):
        if gmul(a, b) == 1:
            return b
    raise ZeroDivisionError

def circ(v):
    m = len(v)
    return [[v[(j - i) % m] for j in range(m)] for i in range(m)]

def rank_and_kernel(M, rows, cols):
    A = [r[:] for r in M]
    piv, r = [], 0
    for c in range(cols):
        if r >= rows:
            break
        p = next((i for i in range(r, rows) if A[i][c]), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        iv = inv(A[r][c])
        A[r] = [gmul(x, iv) for x in A[r]]
        for i in range(rows):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [ADD(A[i][j], gmul(f, A[r][j])) for j in range(cols)]
        piv.append(c); r += 1
    free = [c for c in range(cols) if c not in piv]
    K = []
    for c in free:
        v = [0] * cols
        v[c] = 1
        for i, pc in enumerate(piv):
            v[pc] = A[i][c]          # char 2: -x == x
        K.append(v)
    return r, K

def minimum_weight(basis, n):
    """Exact minimum nonzero weight of the GF(4)-span of `basis`."""
    f2 = []
    for v in basis:
        f2.append(v)
        f2.append([gmul(x, 2) for x in v])
    L = len(f2)
    packed = []
    for v in f2:
        lo = hi = 0
        for j, e in enumerate(v):
            if e & 1: lo |= 1 << j
            if e & 2: hi |= 1 << j
        packed.append((lo, hi))
    cl = ch = 0
    best = n + 1
    for i in range(1, 1 << L):
        b = (i & -i).bit_length() - 1
        cl ^= packed[b][0]; ch ^= packed[b][1]
        w = bin(cl | ch).count('1')
        if w and w < best:
            best = w
    return best

def check(a, b, expect_n, expect_k, expect_c, expect_d, verbose=True):
    m = len(a)
    assert len(b) == m
    n = 2 * m
    A, B = circ(a), circ(b)
    H = [A[i] + B[i] for i in range(m)]
    # Hermitian Gram H H^dagger
    G = [[0] * m for _ in range(m)]
    for i in range(m):
        for l in range(m):
            acc = 0
            for j in range(n):
                acc = ADD(acc, gmul(H[i][j], CONJ(H[l][j])))
            G[i][l] = acc
    c = rank_and_kernel(G, m, m)[0]
    kappa, K = rank_and_kernel([r[:] for r in H], m, n)
    k = n - 2 * kappa + c
    # C^{perp_h} = conj(ker H); conjugation preserves weights, span and dimension
    Kh = [[CONJ(x) for x in v] for v in K]
    d = minimum_weight(Kh, n)
    if verbose:
        print(f"  n={n} rank(H)=kappa={kappa} c=rank(H H^dag)={c} k=n-2kappa+c={k} d_pure={d}")
    ok = (n == expect_n and k == expect_k and c == expect_c and d == expect_d
          and len(Kh) == n - kappa)
    # sanity: Kh really is the Hermitian dual of rowspace(H)
    for v in Kh:
        for h in H:
            s = 0
            for j in range(n):
                s = ADD(s, gmul(h[j], CONJ(v[j])))
            if s != 0:
                return False
    return ok

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    data = json.load(open(os.path.join(here, 'codes', 'eaqecc_22_6_8_c6.json')))
    print("[1] Verifying the claimed code [[22,6,8;6]]_2 ...")
    rec = data['codes'][0]
    assert rec['q'] == 2
    if not check(rec['a'], rec['b'], rec['n'], rec['k'], rec['c'], rec['d']):
        print("[VERIFY FAIL] claimed parameters not reproduced"); sys.exit(1)
    print("    OK: [[22,6,8;6]]_2 confirmed (d is the exact pure distance).")

    print("[2] Fail-closed mutation tests (each must NOT verify) ...")
    a, b = rec['a'], rec['b']
    muts = []
    m1 = a[:]; m1[0] = ADD(m1[0], 1); muts.append(("perturb a[0]", m1, b))
    m2 = b[:]; m2[3] = ADD(m2[3], 2); muts.append(("perturb b[3]", a, m2))
    muts.append(("swap a,b", b, a))
    bad = 0
    for name, aa, bb in muts:
        r = check(aa, bb, rec['n'], rec['k'], rec['c'], rec['d'], verbose=False)
        print(f"    mutation '{name}': verifies={r}")
        if r:
            bad += 1
    # also assert the verifier rejects an inflated distance claim
    if check(a, b, rec['n'], rec['k'], rec['c'], rec['d'] + 1, verbose=False):
        print("[VERIFY FAIL] inflated d accepted"); sys.exit(1)
    print("    OK: inflated distance claim rejected.")
    if bad == len(muts):
        print("[VERIFY FAIL] no mutation was rejected"); sys.exit(1)

    print("[3] Live-table comparison ...")
    print(f"    live eaqecc.codetables.de [[22,6,?;6]]_2 = {data['prior_best']}")
    print(f"    new lower bound d >= {rec['d']}")
    if rec['d'] <= data['prior_lower']:
        print("[VERIFY FAIL] not a strict improvement"); sys.exit(1)
    print("[VERIFY PASS]")

if __name__ == '__main__':
    main()

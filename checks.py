# Numerical checks for the report on "Fixed point subfactors and semidual actions".
# Usage: python3 checks.py   (numpy needed, about 5 minutes on 1 core)
#
# Part 1  Proposition 4.5: the counts 15 and 14, and the range of s.
# Part 2  Proposition 7.6: free products of planar algebras via Boolean cumulants,
#         the table 1,3,12,55 and 1,3,12,57, and the first excess formula.
# Part 3  Proposition 9.1 and Theorem 9.4: ballot numbers, the 3 infinite graphs of norm 2.
# Part 4  Lemma 8.3: dim W_m against the fusion rule, and the span of the words.
# Part 5  Lemma 8.4: injectivity of R and S for l >= 3, and its failure at l = 2.
import random
from fractions import Fraction
from itertools import combinations
from math import comb, prod
import numpy as np

# ---------------------------------------------------------------- partitions
def set_partitions(n):
    if n == 0:
        yield []
        return
    for p in set_partitions(n - 1):
        for i in range(len(p)):
            yield p[:i] + [p[i] + [n]] + p[i + 1:]
        yield p + [[n]]

def noncrossing(p):
    for A, B in combinations(p, 2):
        for a1, a2 in combinations(A, 2):
            for b1, b2 in combinations(B, 2):
                if a1 < b1 < a2 < b2 or b1 < a1 < b2 < a2:
                    return False
    return True

def fix_dim(k, n, free):
    """dim Fix(u^{(x)k}) for S_n^+ (free, n >= 4) or S_n (classical)"""
    if free:
        assert n >= 4
        return sum(1 for p in set_partitions(k) if noncrossing(p))
    return sum(1 for p in set_partitions(k) if len(p) <= n)

print("Part 1. Proposition 4.5")
for s in [3, 4, 5, 6, 7]:
    free_big = s >= 4
    free_stab = s - 1 >= 4
    stab = sum(comb(3, j) * fix_dim(j, s - 1, free_stab) for j in range(4))
    hom = fix_dim(4, s, free_big)
    print(f"  s={s}: rows fixed by the stabilizer: {stab}, dim Hom(u^3,u): {hom}, strict: {stab > hom}")

# ---------------------------------------------------------------- free products
def kreweras(p, n):
    perm = {}
    for blk in p:
        for i, x in enumerate(blk):
            perm[x] = blk[(i + 1) % len(blk)]
    inv = {v: k for k, v in perm.items()}
    comp = {i: inv[i % n + 1] for i in range(1, n + 1)}
    seen, blocks = set(), []
    for i in range(1, n + 1):
        if i not in seen:
            blk, j = [], i
            while j not in seen:
                seen.add(j); blk.append(j); j = comp[j]
            blocks.append(sorted(blk))
    return blocks

def boolean_from_moments(d):
    K = len(d) - 1
    B = [Fraction(0)] * (K + 1)
    for k in range(1, K + 1):
        B[k] = d[k] - sum(B[j] * d[k - j] for j in range(1, k))
    return B

def moments_from_boolean(B):
    K = len(B) - 1
    d = [Fraction(1)] + [Fraction(0)] * K
    for k in range(1, K + 1):
        d[k] = sum(B[j] * d[k - j] for j in range(1, k + 1))
    return d

NC = {k: [p for p in set_partitions(k) if noncrossing(p)] for k in range(1, 7)}

def free_product(d1, d2):
    K = len(d1) - 1
    B1, B2 = boolean_from_moments(d1), boolean_from_moments(d2)
    B = [Fraction(0)] * (K + 1)
    for k in range(1, K + 1):
        for p in NC[k]:
            t = Fraction(1)
            for V in p: t *= B1[len(V)]
            for W in kreweras(p, k): t *= B2[len(W)]
            B[k] += t
    return [int(x) for x in moments_from_boolean(B)]

print("Part 2. Proposition 7.6")
K = 6
cat = [1] + [comb(2 * k, k) // (k + 1) for k in range(1, K + 1)]
bell = [1, 1, 2, 5, 15, 52, 203]
fuss = [comb(3 * k, k) // (2 * k + 1) for k in range(K + 1)]
print("  P(S_d^+) * P(S_e^+):", free_product(cat, cat)[1:], " Fuss-Catalan:", fuss[1:])
print("  P(S_d)   * P(S_e)  :", free_product(bell, bell)[1:], " (d, e >= 6)")
random.seed(1)
ok = True
for trial in range(40):
    r = random.choice([2, 3, 4, 5, 6])
    b1 = [1] + [random.randint(1, 3) + k for k in range(1, K + 1)]
    b2 = [1] + [random.randint(1, 3) + 2 * k for k in range(1, K + 1)]
    a1, a2 = b1[:], b2[:]
    a1[r] += random.randint(0, 4); a2[r] += random.randint(0, 4)
    a, b = free_product(a1, a2), free_product(b1, b2)
    ok &= a[:r] == b[:r] and a[r] - b[r] == b2[1] ** r * (a1[r] - b1[r]) + b1[1] ** r * (a2[r] - b2[r])
print("  first excess formula on 40 random inputs:", ok)

# ---------------------------------------------------------------- ballot numbers, graphs of norm 2
print("Part 3. Proposition 9.1 and Theorem 9.4")
K = 12
c = [comb(2 * k, k) // (k + 1) for k in range(K + 1)]
f = [[comb(2 * k, k - j) - (comb(2 * k, k - j - 1) if k - j - 1 >= 0 else 0) if j <= k else 0
      for j in range(K + 1)] for k in range(K + 1)]
g = [[0] * (K + 2) for _ in range(K + 1)]; g[0][0] = 1
for k in range(K):
    for j in range(K + 1):
        if g[k][j]:
            if j == 0:
                g[k + 1][0] += g[k][j]; g[k + 1][1] += g[k][j]
            else:
                g[k + 1][j - 1] += g[k][j]; g[k + 1][j] += 2 * g[k][j]; g[k + 1][j + 1] += g[k][j]
print("  f_kj = [v^k : v_j] from the fusion rules:", all(f[k][j] == g[k][j] for k in range(K + 1) for j in range(K + 1)))
print("  f_kj/c_k = (2j+1) prod (k-l)/(k+2+l):",
      all(Fraction(f[k][j], c[k]) == (2 * j + 1) * prod(Fraction(k - l, k + 2 + l) for l in range(j))
          for k in range(1, K + 1) for j in range(k + 1)))

def mult(a):
    m = []
    for k in range(len(a)):
        m.append(a[k] - sum(f[k][j] * m[j] for j in range(k)))
    return m

def walks(adj, root, K):
    A = np.array(adj, dtype=object); w = np.zeros(len(adj), dtype=object); w[root] = 1
    out = []
    for k in range(K + 1):
        out.append(int(w[root])); w = A.dot(A.dot(w))
    return out

n = 2 * K + 6
half = [[1 if abs(i - j) == 1 else 0 for j in range(n)] for i in range(n)]
line = [[1 if abs(i - j) == 1 else 0 for j in range(2 * n + 1)] for i in range(2 * n + 1)]
dinf = [[0] * (n + 2) for _ in range(n + 2)]
for (i, j) in [(0, 2), (1, 2)] + [(t, t + 1) for t in range(2, n + 1)]:
    dinf[i][j] = dinf[j][i] = 1
for name, adj, root in [("half-line, root at the end", half, 0), ("line", line, n), ("D_infinity, root at a leaf", dinf, 0)]:
    a = walks(adj, root, K); m = mult(a)
    print(f"  {name}: a_k = {a[:7]}, m_j = {m[:8]}, m_l - m_(l-1) for l >= 2: {[m[l] - m[l - 1] for l in range(2, 8)]}")

# ---------------------------------------------------------------- the spaces W_m
rng = np.random.default_rng(7)

def nullspace(A, tol=1e-9):
    u, s, vh = np.linalg.svd(A, full_matrices=True)
    r = int((s > tol * max(1.0, s[0])).sum()) if s.size else 0
    return vh[r:].conj().T

def tower(l, mmax):
    """orthonormal bases B[m] of W_m, from W_(m+1) = {x in W_m (x) E : last contraction = 0}"""
    B = {0: np.ones((1, 1)), 1: np.eye(l)}
    for m in range(1, mmax):
        Bm = B[m]; d = Bm.shape[1]
        T = Bm.reshape([l ** (m - 1), l, d])
        C = np.einsum('prc->pcr', T).reshape(l ** (m - 1), d * l)
        Kc = nullspace(C)
        X = np.einsum('xc,crk->xrk', Bm, Kc.reshape(d, l, -1)).reshape(l ** (m + 1), -1)
        q, _ = np.linalg.qr(X)
        B[m + 1] = q
    return B

def fusion(l, mmax):
    d = [1, l]
    for m in range(1, mmax): d.append(l * d[-1] - d[-2])
    return d

def contractions_vanish(l, m, Bm):
    X = Bm.reshape([l] * m + [-1])
    return all(np.abs(np.trace(X, axis1=j, axis2=j + 1)).max() < 1e-9 for j in range(m - 1))

def word_rank(l, m, Bm):
    """rank of random words a_1 (x) ... (x) a_m with a_j^t a_(j+1) = 0, and membership in W_m"""
    rows = []
    for _ in range(3 * Bm.shape[1] + 5):
        a = rng.normal(size=l) + 1j * rng.normal(size=l); t = a.copy()
        for j in range(m - 1):
            Nb = nullspace(a.reshape(1, l))                     # all b with a^t b = 0
            b = Nb @ (rng.normal(size=Nb.shape[1]) + 1j * rng.normal(size=Nb.shape[1]))
            t = np.kron(t, b); a = b
        rows.append(t)
    M = np.array(rows)
    inside = np.linalg.norm(M.T - Bm @ (Bm.conj().T @ M.T)) < 1e-7 * np.linalg.norm(M)
    return np.linalg.matrix_rank(M, tol=1e-8), inside

print("Part 4. Lemma 8.3: dim W_m / rank of the words, for m = 1, 2, ...")
towers = {}
for l, mmax in [(2, 8), (3, 8), (4, 6), (5, 5)]:
    B = tower(l, mmax); towers[l] = B; d = fusion(l, mmax)
    out, good = [], True
    for m in range(1, mmax + 1):
        good &= B[m].shape[1] == d[m] and contractions_vanish(l, m, B[m])
        if l ** m <= 4200:
            r, inside = word_rank(l, m, B[m]); good &= inside and r == d[m]
            out.append(f"{B[m].shape[1]}/{r}")
        else:
            out.append(f"{B[m].shape[1]}/-")
    print(f"  l={l}:", " ".join(out), " fusion rule:", d[1:], " ok:", good)

def raising(l, k, B):
    """ranks of R w = Pi sum_r e_rbar (x) w (x) e_r and S = (Pi (e_ibar (x) w (x) e_j))_ij on W_2k"""
    m = 2 * k
    Bm, Bt = B[m], B[m + 4]
    Tt = Bt.reshape([l, l, l ** m, l, l, -1])
    R = np.einsum('baxabt,xc->tc', Tt.conj(), Bm)
    S = np.einsum('baxcdt,xe->abcdte', Tt.conj(), Bm).reshape(-1, Bm.shape[1])
    return np.linalg.matrix_rank(R, tol=1e-8), np.linalg.matrix_rank(S, tol=1e-8), Bm.shape[1]

print("Part 5. Lemma 8.4: ranks of R and S on W_2k")
for l, ks in [(2, [1, 2]), (3, [1, 2]), (4, [1])]:
    for k in ks:
        r, s, d = raising(l, k, towers[l])
        print(f"  l={l}, k={k}: dim W_2k = {d}, rank R = {r}, rank S = {s}, injective: {r == d and s == d}")

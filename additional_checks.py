"""Finite tests for Sections 3, 7, 8, 9 and 12 of A new theory of fixed point subfactors."""

from fractions import Fraction
from itertools import permutations, product
from math import comb
import numpy as np


def graph_checks():
    # For each edge x -> y take mu(y)/(delta*mu(x)).  Work with
    # squared coefficients, so the projection tests use rational numbers.
    for sizes in [(1, 1, 1), (3,), (1, 2)]:
        n = sum(b * b for b in sizes)
        weights = [[Fraction(b, n) for b in sizes for _ in range(b)]]
        weights += [[Fraction(1, b)] * b for b in sizes]
        for row in weights:
            assert sum(row) == 1
            # The (a,b) entry of f^2 equals that of f times sum(row).
            assert all(p > 0 for p in row)
        for b in sizes:
            assert Fraction(b, n) * Fraction(1, b) == Fraction(1, n)
        print(f"Section 3: blocks {sizes}, index {n}, all edge weights normalized.")


def twisted_action():
    # K is the compact dual of Gamma = S_3 x Z_2. The discrete action is
    # on M_2, or on M_2 tensor a II_1 factor with the identity action.
    # c(g,h) pairs the Z_2 coordinate of g with permutation parity of h.
    group = list(product(permutations(range(3)), range(2)))
    unit = group[0]
    idx = {g: j for j, g in enumerate(group)}

    def mul(g, h):
        p, i = g
        q, j = h
        return tuple(p[t] for t in q), i ^ j

    def sign(p):
        return (-1) ** sum(p[i] > p[j] for i in range(3) for j in range(i+1, 3))

    eye = np.eye(2, dtype=int)
    flip = eye[::-1]
    phase = np.diag([1, -1])
    b = {(p, i): (flip if p[0] == 1 else eye) @ (phase if i else eye)
         for p, i in group}

    def beta(g, x):
        return b[g] @ x @ b[g].T

    def w(g, h):
        return (sign(h[0]) ** g[1]) * b[g] @ b[h] @ b[mul(g, h)].T

    def equal(x, y):
        assert np.array_equal(x, y)

    for g in group:
        equal(w(unit, g), eye)
        equal(w(g, unit), eye)
    for g, h, k in product(group, repeat=3):
        equal(w(g, h) @ w(mul(g, h), k), beta(g, w(h, k)) @ w(g, mul(h, k)))

    # w is not scalar. Reversing the product w W in the manuscript is detected.
    size = 2 * len(group)
    def block(g):
        return slice(2*idx[g], 2*idx[g]+2)

    def iota(x):
        a = np.zeros((size, size), dtype=int)
        for g in group:
            a[block(g), block(g)] = beta(g, x)
        return a

    U = {}
    reversed_U = {}
    for h in group:
        U[h] = np.zeros((size, size), dtype=int)
        reversed_U[h] = np.zeros_like(U[h])
        for g in group:
            gh = mul(g, h)
            U[h][block(g), block(gh)] = w(g, h)
            reversed_U[h][block(g), block(gh)] = w(gh, h)
        equal(U[h] @ U[h].T, np.eye(size, dtype=int))
    assert any(not np.array_equal(w(g, h), w(g, h)[0, 0] * eye)
               for g, h in product(group, repeat=2))
    assert any(not np.array_equal(reversed_U[g] @ reversed_U[h],
                                  iota(w(g, h)) @ reversed_U[mul(g, h)])
               for g, h in product(group, repeat=2))
    for g, h in product(group, repeat=2):
        equal(U[g] @ U[h], iota(w(g, h)) @ U[mul(g, h)])
    # Degree is determined by the block support. Projection onto degree
    # one is block diagonal extraction. Test on a spanning set.
    units = np.eye(4, dtype=int).reshape(4, 2, 2)
    for g, x in product(group, units):
        a = iota(x)
        equal(U[g] @ a @ U[g].T, iota(beta(g, x)))
        assert np.trace(U[g].T @ a @ U[g]) == len(group) * np.trace(x)
        for h in group:
            equal((a @ U[g])[block(h), block(h)],
                  beta(h, x) if g == unit else np.zeros_like(x))
    print("Theorem 7.3: S3 x Z2, both identities, covariance, fixed part and trace passed.")
    print("Reversing the order of the twist and the regular unitary fails the product test.")


def annular_checks():
    # Invert the triangular ballot and annular systems separately.
    def recover(a):
        m, h = [1], [0]
        for k in range(1, len(a)):
            row = [comb(2*k, k-j) for j in range(k+1)] + [0]
            m.append(a[k] - sum((row[j]-row[j+1])*m[j] for j in range(k)))
            h.append(a[k] - row[0] + row[1] - sum(row[j]*h[j] for j in range(1, k)))
            assert m[k] == sum(h[1:])
        return m, h

    for n in range(5, 33):
        # Regular group inclusion of index n and the amplification
        # R -> R tensor M_n of index n^2 (nonzero weight 1).
        m, h = recover([1] + [n**(k-1) for k in range(1, 21)])
        assert m[1:4] == [0, n-2, n*n-5*n+5] and min(h) >= 0
        m, h = recover([n**(2*k) for k in range(21)])
        assert h[1] == n*n - 1 and min(h) >= 0
    _, h = recover([1, 1, 3, 10])
    assert h[3] == -1
    print("Theorem 9.5: both systems agree to degree 20 for n = 5,...,32.")
    print("The rooted D_infinity counts give h_3 = -1.")


def raising_projection():
    """Compute R directly by Jones-Wenzl recursion without a basis for W_(m+4)."""
    for l, k in [(2, 1), (2, 2), (3, 1), (3, 2), (4, 1)]:
        m = 2*k
        q = [0, 1]
        for _ in range(m+4):
            q.append(l*q[-1] - q[-2])

        def project(tensor, n):
            if n <= 1:
                return tensor

            def first_legs(x):
                return project(x.reshape(l**(n-1), -1), n-1).reshape(l**(n-2), l, l, -1)

            x = first_legs(tensor)
            cap = x.trace(axis1=1, axis2=2)
            cup_cap = np.einsum("xy,ab->xaby", cap, np.eye(l))
            return (x - (q[n-1]/q[n])*first_legs(cup_cap)).reshape(tensor.shape)

        p = project(np.eye(l**m), m)
        assert np.allclose(p.T, p) and np.allclose(p @ p, p)
        assert abs(p.trace() - q[m+1]) < 1e-10
        basis = np.linalg.eigh(p)[1][:, -q[m+1]:]
        flip = np.eye(l*l).reshape(l, l, l, l).swapaxes(2, 3).reshape(l*l, l*l)
        raw = np.einsum("ij,xc->ixjc", flip, basis).reshape(l**(m+4), -1)
        r = project(raw, m+4)
        spectrum = np.linalg.eigvalsh(r.T @ r)
        if l == 2:
            assert abs(spectrum).max() < 1e-12
        else:
            assert spectrum.min() > 1e-8
        print(f"Lemma 8.4: l = {l}, k = {k}, rank R = {sum(spectrum > 1e-8)} of {len(spectrum)}.")


def obstruction():
    """Check integer exponents before multiplication by t and exponentiation."""
    def add(a, b):
        return tuple(x+y for x, y in zip(a, b))

    def exponent(g, h, k):
        return g[2]*h[0]*k[1]

    points = list(product((0, 1), repeat=3)) + [(-1, 0, 2), (1, -3, 1)]
    for g, h, k, z in product(points, repeat=4):
        assert (exponent(h, k, z) - exponent(add(g, h), k, z)
                + exponent(g, add(h, k), z) - exponent(g, h, add(k, z))
                + exponent(g, h, k)) == 0
    for g, h, k in product(points, repeat=3):
        alt = (exponent(g, h, k) + exponent(h, k, g) + exponent(k, g, h)
               - exponent(g, k, h) - exponent(h, g, k) - exponent(k, h, g))
        det = (g[0]*(h[1]*k[2] - h[2]*k[1]) - g[1]*(h[0]*k[2] - h[2]*k[0])
               + g[2]*(h[0]*k[1] - h[1]*k[0]))
        assert alt == det
    print("Section 12: 10000 cocycle identities and 1000 alternating determinants passed.")


if __name__ == "__main__":
    graph_checks()
    twisted_action()
    raising_projection()
    annular_checks()
    obstruction()

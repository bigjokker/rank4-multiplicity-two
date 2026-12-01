"""Exact tools for positive definite integral lattices (Python standard library only).

Conventions used throughout the packet
  * A lattice is given by a symmetric integer Gram matrix G; the squared length of the integer column vector x
    is x^T G x.  All Gram matrices in the packet are even, and the theta series is sum_x q^(x^T G x / 2).
  * Basis changes act on columns: if the columns of U are vectors of the lattice of G, their Gram is U^T G U.
  * Every enumeration is exact: pruning uses rational arithmetic (fractions.Fraction), never floating point.
"""
from fractions import Fraction
from math import gcd, isqrt


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return [list(r) for r in zip(*a)]


def matmul(a, b):
    bt = list(zip(*b))
    return [[sum(x * y for x, y in zip(r, c)) for c in bt] for r in a]


def congr(u, g):
    """U^T G U."""
    return matmul(matmul(transpose(u), g), u)


def apply(a, x):
    return tuple(sum(t * u for t, u in zip(r, x)) for r in a)


def inner(g, x, y):
    return sum(x[i] * g[i][j] * y[j] for i in range(len(x)) for j in range(len(y)))


def det(m):
    n = len(m)
    a = [[Fraction(x) for x in r] for r in m]
    d = Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if a[r][c] != 0), None)
        if p is None:
            return 0
        if p != c:
            a[c], a[p] = a[p], a[c]
            d = -d
        d *= a[c][c]
        for r in range(c + 1, n):
            f = a[r][c] / a[c][c]
            if f:
                for k in range(c, n):
                    a[r][k] -= f * a[c][k]
    return int(d) if d.denominator == 1 else d


def inverse(m):
    n = len(m)
    a = [[Fraction(x) for x in r] + [Fraction(int(i == j)) for j in range(n)] for i, r in enumerate(m)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        piv = a[c][c]
        a[c] = [x / piv for x in a[c]]
        for r in range(n):
            if r != c and a[r][c]:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [r[n:] for r in a]


def is_positive_definite(g):
    return all(det([r[:k] for r in g[:k]]) > 0 for k in range(1, len(g) + 1))


def content(g):
    """gcd of the entries of the half-integral form x^T G x / 2 (diagonal halved)."""
    n = len(g)
    return gcd(*[g[i][i] // 2 for i in range(n)], *[g[i][j] for i in range(n) for j in range(i + 1, n)])


def level(g):
    """Least N with N G^{-1} even integral (G even)."""
    gi = inverse(g)
    n = len(g)
    out = 1
    for i in range(n):
        for j in range(n):
            q = gi[i][j] / 2 if i == j else gi[i][j]
            out = out * q.denominator // gcd(out, q.denominator)
    return out


def lll(g, delta=Fraction(99, 100)):
    """Exact LLL reduction of a positive definite Gram matrix.  Returns (H, U) with H = U^T G U, U unimodular."""
    n = len(g)
    a = [[Fraction(x) for x in r] for r in g]
    u = identity(n)

    def gso():
        mu = [[Fraction(0)] * n for _ in range(n)]
        bn = [Fraction(0)] * n
        for i in range(n):
            for j in range(i):
                mu[i][j] = (a[i][j] - sum(mu[j][k] * mu[i][k] * bn[k] for k in range(j))) / bn[j]
            bn[i] = a[i][i] - sum(mu[i][k] ** 2 * bn[k] for k in range(i))
        return mu, bn

    def sub(k, j, q):  # b_k <- b_k - q b_j
        for c in range(n):
            a[k][c] -= q * a[j][c]
        for r in range(n):
            a[r][k] -= q * a[r][j]
        for r in range(n):
            u[r][k] -= q * u[r][j]

    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            mu, _ = gso()
            q = round(mu[k][j])
            if q:
                sub(k, j, q)
        mu, bn = gso()
        if bn[k] >= (delta - mu[k][k - 1] ** 2) * bn[k - 1]:
            k += 1
        else:
            a[k], a[k - 1] = a[k - 1], a[k]
            for r in a:
                r[k], r[k - 1] = r[k - 1], r[k]
            for r in u:
                r[k], r[k - 1] = r[k - 1], r[k]
            k = max(k - 1, 1)
    h = [[int(x) for x in r] for r in a]
    assert congr(u, g) == h and abs(det(u)) == 1
    return h, u


def _decomposition(g):
    """q(x) = sum_i d_i (x_i + sum_{j>i} m[i][j] x_j)^2, exact."""
    n = len(g)
    g = [[Fraction(x) for x in r] for r in g]
    d = [Fraction(0)] * n
    m = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        d[i] = g[i][i] - sum(d[k] * m[k][i] ** 2 for k in range(i))
        for j in range(i + 1, n):
            m[i][j] = (g[i][j] - sum(d[k] * m[k][i] * m[k][j] for k in range(i))) / d[i]
    return d, m


def _floor_sqrt_fraction(t):
    """Largest integer s >= 0 with s^2 <= t (t a nonnegative Fraction)."""
    return isqrt(t.numerator // t.denominator) if t >= 0 else -1


def vectors(g, bound):
    """All nonzero integer x with x^T G x <= bound, as a dict norm -> list (both x and -x listed).  Exact."""
    n = len(g)
    d, m = _decomposition(g)
    out = {}
    x = [0] * n

    def rec(i, rem):
        c = sum(m[i][j] * x[j] for j in range(i + 1, n))
        t = rem / d[i]                      # need (x_i + c)^2 <= t
        s = _floor_sqrt_fraction(t) + 1     # |x_i + c| <= s is a safe superset
        lo = int(-c - s) - 1
        hi = int(-c + s) + 1
        for v in range(lo, hi + 1):
            y = (v + c) ** 2 * d[i]
            if y <= rem:
                x[i] = v
                if i == 0:
                    if any(x):
                        nrm = inner(g, x, x)
                        out.setdefault(nrm, []).append(tuple(x))
                else:
                    rec(i - 1, rem - y)
        x[i] = 0

    rec(n - 1, Fraction(bound))
    return out


def theta(g, nmax, reduced=False):
    """[r(0), ..., r(nmax)] with r(n) = #{x : x^T G x = 2n}; G even."""
    if not reduced:
        g, _ = lll(g)
    sv = vectors(g, 2 * nmax)
    return [1] + [len(sv.get(2 * k, ())) for k in range(1, nmax + 1)]


def maps(g, h, scale2=1, first_only=False, sv=None):
    """All integer matrices N (columns = images of basis vectors) with N^T G N = scale2 * H."""
    n = len(g)
    need = max(scale2 * h[j][j] for j in range(n))
    if sv is None or max(sv) < need:
        sv = vectors(g, need)
    cand = [sv.get(scale2 * h[j][j], []) for j in range(n)]
    gx = {}  # cache G x for candidates

    def gvec(x):
        r = gx.get(x)
        if r is None:
            r = gx[x] = apply(g, x)
        return r

    found = []
    chosen = []

    def rec(j):
        if j == n:
            found.append([list(r) for r in zip(*chosen)])
            return first_only
        for x in cand[j]:
            gxx = gvec(x)
            if all(sum(a * b for a, b in zip(gxx, y)) == scale2 * h[i][j] for i, y in enumerate(chosen)):
                chosen.append(x)
                if rec(j + 1):
                    return True
                chosen.pop()
        return False

    rec(0)
    return found


def isometric(g, h):
    """Exact isometry test (same determinant assumed checked by caller or here)."""
    if det(g) != det(h):
        return False
    gr, _ = lll(g)
    hr, _ = lll(h)
    return bool(maps(gr, hr, first_only=True))


def aut_order(g):
    gr, _ = lll(g)
    return len(maps(gr, gr))


def hnf_rows(gens, n=None):
    """Canonical (row) Hermite normal form of the Z-span of integer vectors; returns a tuple of basis rows,
    upper triangular with positive pivots and reduced entries above each pivot."""
    rows = [list(v) for v in gens if any(v)]
    n = n or (len(rows[0]) if rows else 0)
    basis = []
    col = 0
    while rows and col < n:
        nz = [r for r in rows if r[col]]
        rest = [r for r in rows if not r[col]]
        while len(nz) > 1:
            nz.sort(key=lambda r: abs(r[col]))
            p = nz[0]
            new = [p]
            for r in nz[1:]:
                q = r[col] // p[col]
                r = [a - q * b for a, b in zip(r, p)]
                (new if r[col] else rest).append(r)
            nz = new
        if nz:
            p = nz[0]
            if p[col] < 0:
                p = [-a for a in p]
            basis.append(p)
        rows = [r for r in rest if any(r)]
        col += 1
    for i, p in enumerate(basis):
        c = next(k for k in range(n) if p[k])
        for j in range(i):
            q = basis[j][c] // p[c]
            if q:
                basis[j] = [a - q * b for a, b in zip(basis[j], p)]
    return tuple(tuple(r) for r in basis)


def is_even(g):
    return all(g[i][i] % 2 == 0 for i in range(len(g)))

"""R136 L-Opus review: an independent scalar reader for the {3,19} pencil (written from the problem statement only).

At t = j/i the scaled native Gram is T = i*A0 + j*A1 (even integral).  Any real competitor with the native ordinary theta
series has rank 4, all norms in the native value set (so its scaled Gram is even integral) and det = det T.
Successive minima v1..v4 of the competitor: the span of v1..vk is saturated for k <= 3 and has index 1 or 2 at k = 4
(INVERSE_SPECTRUM.md bound (r/4 + 1/m^2)|y|^2).  v_{k+1} has norm = least n with N_T(n) > N_{S_k}(n) and
|B(v_{k+1}, v_s)| <= Q(v_s)/2.  Pruning (sound): v_{k+1} +- v_s norms occur in T; theta(S_{k+1}) <= theta(T) to a bound.
Rank 4: det S4 = det T (L = S4) or 4 det T (all integral even index-2 overlattices).  Each candidate: theta(L) vs
theta(T) to the bound X, then an isometry search against i*A(t) and i*B(t).
Standard library only.  Usage: reader136r.py OUT.json  t1 t2 ...   (or a file @list.txt of rationals)
"""
import json
import math
import sys
import time
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path

A0 = [[14, 7, 0, 4], [7, 14, 0, 5], [0, 0, 0, 0], [4, 5, 0, 2]]
A1 = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 126, 33], [0, 0, 33, 10]]
B0 = [[14, 7, 0, 4], [7, 14, 0, 5], [0, 0, 0, 0], [4, 5, 0, 2]]
B1 = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 126, 75], [0, 0, 75, 46]]
XU = 120          # unscaled norm bound for all theta comparisons (scaled bound X = XU * i)


def det(M):
    M = [list(map(F, r)) for r in M]
    n = len(M)
    d = F(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c]), None)
        if p is None:
            return 0
        if p != c:
            M[c], M[p] = M[p], M[c]
            d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            if f:
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return int(d) if d.denominator == 1 else d


def posdef(M):
    return all(det([r[:k] for r in M[:k]]) > 0 for k in range(1, len(M) + 1))


def short(G, X):
    """All nonzero integer vectors x (both signs) with x^T G x <= X; returns list of (x, norm). Exact norms."""
    n = len(G)
    # LDL^T (float) for bounds
    L = [[0.0] * n for _ in range(n)]
    D = [0.0] * n
    for i in range(n):
        for j in range(i + 1):
            s = G[i][j] - sum(L[i][k] * L[j][k] * D[k] for k in range(j))
            if i == j:
                D[i] = s
                L[i][i] = 1.0
            else:
                L[i][j] = s / D[j]
    # Q(x) = sum_k D_k (x_k + sum_{i>k} L[i][k] x_i)^2 ; enumerate from last coordinate
    out = []
    x = [0] * n
    eps = 1e-7 * (X + 1)

    def rec(k, rem):
        c = sum(L[i][k] * x[i] for i in range(k + 1, n))
        r = math.sqrt(max(rem, 0.0) / D[k])
        lo = math.ceil(-c - r - 1e-9)
        hi = math.floor(-c + r + 1e-9)
        for v in range(lo, hi + 1):
            x[k] = v
            nr = rem - D[k] * (v + c) ** 2
            if nr < -eps:
                continue
            if k == 0:
                if any(x):
                    q = sum(G[a][b] * x[a] * x[b] for a in range(n) for b in range(n))
                    if q <= X:
                        out.append((tuple(x), q))
            else:
                rec(k - 1, nr)
        x[k] = 0

    rec(n - 1, X + eps)
    return out


def theta(G, X):
    return Counter(q for _, q in short(G, X))


def isometric(G, H):
    """Exhaustive search for integer C with C^T H C = G (G, H 4x4 positive definite, equal det)."""
    n = len(G)
    bound = max(G[k][k] for k in range(n))
    vs = short(H, bound)
    byn = {}
    for v, q in vs:
        byn.setdefault(q, []).append(v)
    Hb = lambda u, w: sum(H[a][b] * u[a] * w[b] for a in range(n) for b in range(n))
    img = []

    def rec(k):
        if k == n:
            return True
        for w in byn.get(G[k][k], []):
            if all(Hb(img[s], w) == G[s][k] for s in range(k)):
                img.append(w)
                if rec(k + 1):
                    return True
                img.pop()
        return False

    return rec(0)


def reduce_basis(G):
    """Simple pairwise (Lagrange/Minkowski-style) size reduction + sort by norm, returning an equivalent Gram."""
    G = [r[:] for r in G]
    n = len(G)
    changed = True
    while changed:
        changed = False
        order = sorted(range(n), key=lambda k: G[k][k])
        P = [[1 if order[c] == r else 0 for c in range(n)] for r in range(n)]
        G = [[G[order[a]][order[b]] for b in range(n)] for a in range(n)]
        for a in range(n):
            for b in range(n):
                if a == b:
                    continue
                # replace v_b by v_b - k v_a if it shortens
                k = round(G[a][b] / G[a][a])
                if k and G[b][b] - 2 * k * G[a][b] + k * k * G[a][a] < G[b][b]:
                    # column/row operation
                    for r in range(n):
                        G[r][b] -= k * G[r][a]
                    for c in range(n):
                        G[b][c] -= k * G[a][c]
                    changed = True
    return G


def read(t):
    t = F(t)
    j, i = t.numerator, t.denominator
    T = [[i * A0[a][b] + j * A1[a][b] for b in range(4)] for a in range(4)]
    TB = [[i * B0[a][b] + j * B1[a][b] for b in range(4)] for a in range(4)]
    X = XU * i
    NT = theta(T, X)
    assert NT == theta(TB, X), "native thetas differ?"
    vals = set(NT)
    DT = det(T)
    stats = Counter()
    cands = []

    def nextnorm(S):
        NS = theta(S, X) if S else Counter()
        for n in sorted(NT):
            if NT[n] > NS.get(n, 0):
                return n
        return None

    def grow(S):
        k = len(S)
        lam = nextnorm(S)
        if lam is None:
            stats["no_next"] += 1
            return
        if k == 0:
            grow([[lam]])
            return
        ranges = [range(-(S[s][s] // 2), S[s][s] // 2 + 1) for s in range(k)]

        def rec(s, c):
            if s == k:
                Sp = [S[a] + [c[a]] for a in range(k)] + [c + [lam]]
                dS = det(Sp)                      # S is positive definite, so Sp is iff det > 0
                if dS <= 0:
                    stats["not_posdef"] += 1
                    return
                if k + 1 == 4 and dS not in (DT, 4 * DT):
                    stats["det_mismatch"] += 1
                    return
                if k + 1 < 4:
                    NS = theta(Sp, X)
                    if any(NS[n] > NT.get(n, 0) for n in NS):
                        stats[f"D1_rank{k + 1}"] += 1
                        return
                    stats[f"alive_rank{k + 1}"] += 1
                    grow(Sp)
                else:
                    finish(Sp)
                return
            for v in ranges[s]:
                qp, qm = lam + 2 * v + S[s][s], lam - 2 * v + S[s][s]
                if (qp <= X and qp not in vals) or (qm <= X and qm not in vals):
                    continue
                rec(s + 1, c + [v])

        rec(0, [])

    def finish(S4):
        d = det(S4)
        Ls = []
        if d == DT:
            Ls.append((1, S4))
        elif d == 4 * DT:
            for eps in product(range(2), repeat=4):
                if not any(eps):
                    continue
                Se = [sum(S4[a][b] * eps[b] for b in range(4)) for a in range(4)]
                if any(x % 2 for x in Se):
                    continue
                qn = sum(Se[a] * eps[a] for a in range(4))
                if qn % 8:
                    continue          # scaled norm q/4 must be even
                r = max(a for a in range(4) if eps[a])
                # basis: replace v_r by w = (sum eps v)/2
                Cm = [[1 if a == b else 0 for b in range(4)] for a in range(4)]
                Cm = [[F(x) for x in row] for row in Cm]
                for a in range(4):
                    Cm[a][r] = F(eps[a], 2)
                G2 = [[sum(Cm[a][x] * S4[a][b] * Cm[b][y] for a in range(4) for b in range(4)) for y in range(4)] for x in range(4)]
                assert all(v.denominator == 1 for row in G2 for v in row)
                Ls.append((2, [[int(v) for v in row] for row in G2]))
        else:
            stats["det_mismatch"] += 1
            return
        for idx, Lg in Ls:
            stats[f"rank4_index{idx}"] += 1
            NL = theta(Lg, X)
            if NL != NT:
                first = min(n for n in set(NL) | set(NT) if NL.get(n, 0) != NT.get(n, 0))
                stats["theta_differs"] += 1
                continue
            Lr = reduce_basis(Lg)
            cls = "A" if isometric(Lr, T) else ("B" if isometric(Lr, TB) else "UNRESOLVED")
            if cls == "UNRESOLVED":
                # extend the theta comparison to 4X before declaring a survivor
                if "NT4" not in cache:
                    cache["NT4"] = theta(T, 4 * X)
                NL4 = theta(Lr, 4 * X)
                diff = sorted(n for n in set(NL4) | set(cache["NT4"]) if NL4.get(n, 0) != cache["NT4"].get(n, 0))
                if diff:
                    stats["theta_differs_beyond_X"] += 1
                    late.append(dict(gram=Lr, first_difference=[diff[0], NL4.get(diff[0], 0), cache["NT4"].get(diff[0], 0)]))
                    continue
            stats[f"class_{cls}"] += 1
            cands.append(dict(index=idx, gram=Lr, cls=cls))

    t0 = time.time()
    cache, late = {}, []
    grow([])
    classes = sorted(set(c["cls"] for c in cands))
    unresolved = [c for c in cands if c["cls"] == "UNRESOLVED"]
    late_firsts = sorted({tuple(x["first_difference"]) for x in late})
    return dict(t=str(t), classes=classes, ok=classes == ["A", "B"], stats=dict(stats),
                unresolved=unresolved, late_first_differences=[list(x) for x in late_firsts],
                seconds=round(time.time() - t0, 2), theta_bound_unscaled=XU)


def main():
    out = sys.argv[1]
    args = sys.argv[2:]
    if len(args) == 1 and args[0].startswith("@"):
        args = [l.strip() for l in Path(args[0][1:]).read_text().split() if l.strip()]
    rows = []
    for a in args:
        r = read(a)
        rows.append(r)
        print(r["t"], r["classes"], r["seconds"], {k: v for k, v in r["stats"].items() if k.startswith(("class", "rank4", "theta"))}, flush=True)
    res = dict(n=len(rows), all_ok=all(r["ok"] for r in rows), not_ok=[r["t"] for r in rows if not r["ok"]], rows=rows)
    Path(out).write_text(json.dumps(res, indent=0) + "\n")
    print("all_ok", res["all_ok"], "n", len(rows), "not_ok", res["not_ok"])


if __name__ == "__main__":
    main()

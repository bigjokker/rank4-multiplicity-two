"""R134 lead item 3: genus of the level-1197 example by p-neighbour closure (p = 2 and p = 5, both prime to det).

Classes are LLL-reduced even Gram matrices; isometry and automorphism orders by exact backtracking (lat134.maps).
Usage: gen134.py OUT.json [p ...]   (default primes 2 5).  Standard library only.
"""
import json
import os
import sys
import time
from fractions import Fraction as F
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lat134 as L  # noqa: E402

A = [[14, 7, 0, 4], [7, 14, 0, 5], [0, 0, 126, 33], [4, 5, 33, 12]]
B = [[14, 7, 0, 4], [7, 14, 0, 5], [0, 0, 126, 75], [4, 5, 75, 48]]
INV_N = 40          # theta invariant through q^40 (norms <= 80) for bucketing only


def hnf_basis(gens, n=4):
    """Z-basis (columns) of the span of integer vectors gens (full rank n)."""
    rows = L.hnf_rows(gens, n)
    assert len(rows) == n
    return [list(c) for c in zip(*rows)]   # columns = basis vectors


def neighbours(G, p):
    """All p-neighbours of the even lattice G (p odd or p = 2, p prime to det G).
    For an isotropic line <v> mod p (v.v = 0 mod 2p, i.e. Q(v) = v.v/2 = 0 mod p), lift v so that v.v = 0 mod 2p^2,
    then L' = L_v + Z v/p with L_v = {x : x.v = 0 mod p}.  Returns list of (Gram, v)."""
    n = len(G)
    out = []
    seen = set()
    for v in product(range(p), repeat=n):
        if not any(v):
            continue
        # projective normalisation: first nonzero coordinate = 1
        fnz = next(c for c in v if c)
        if fnz != 1:
            continue
        vv = L.inner(G, v, v)
        if vv % (2 * p):
            continue
        v = list(v)
        # lift: find w with v.w != 0 mod p and adjust v -> v + p*w*c so that v.v = 0 mod 2p^2
        Gv = L.apply(G, v)
        if vv % (2 * p * p):
            j = next(i for i in range(n) if Gv[i] % p)
            # (v + p c e_j).(v + p c e_j) = vv + 2 p c Gv_j + p^2 c^2 G_jj ; need = 0 mod 2p^2
            for c in range(2 * p):
                w = list(v); w[j] += p * c
                if L.inner(G, w, w) % (2 * p * p) == 0:
                    v = w
                    break
            else:
                raise RuntimeError('no lift')
        Gv = L.apply(G, v)
        # L_v basis: kernel of x -> x.v mod p
        gens = []
        for i in range(n):
            e = [0] * n; e[i] = p
            gens.append([p * x for x in e])  # p*(p e_i)  (scaled by p)
        # x in L_v: use e_i - (Gv_i / Gv_j) e_j mod p
        j = next(i for i in range(n) if Gv[i] % p)
        inv = pow(Gv[j], -1, p)
        for i in range(n):
            e = [0] * n
            e[i] = 1
            if i != j:
                e[j] = (-Gv[i] * inv) % p
                gens.append([p * x for x in e])
        gens.append(list(v))   # v/p scaled by p
        U = hnf_basis(gens)    # columns: p * (basis of L')
        Gp = L.congr(U, G)
        assert all(x % (p * p) == 0 for row in Gp for x in row)
        Gp = [[x // (p * p) for x in row] for row in Gp]
        assert all(Gp[i][i] % 2 == 0 for i in range(n)), 'not even'
        assert L.det(Gp) == L.det(G)
        out.append((Gp, v))
    return out


def invariant(Gr):
    return tuple(L.theta(Gr, INV_N, reduced=True))


def main():
    outp = sys.argv[1]
    primes = [int(x) for x in sys.argv[2:]] or [2, 5]
    t0 = time.time()
    classes = []          # dicts: gram, inv, aut, origin
    buckets = {}
    iso_tests = 0

    def find(Gr, inv):
        nonlocal iso_tests
        for idx in buckets.get(inv, []):
            iso_tests += 1
            if L.maps(classes[idx]['gram'], Gr, first_only=True):
                return idx
        return None

    def add(G, origin):
        Gr, _ = L.lll(G)
        inv = invariant(Gr)
        idx = find(Gr, inv)
        if idx is not None:
            return idx, False
        idx = len(classes)
        classes.append({'gram': Gr, 'inv': inv, 'origin': origin})
        buckets.setdefault(inv, []).append(idx)
        return idx, True

    add(A, 'A')
    iB, newB = add(B, 'B')
    edges = {p: [] for p in primes}
    nlines = {}
    for p in primes:
        q = 0
        # closure under p-neighbours (each class processed once per prime)
        processed = set()
        while True:
            todo = [i for i in range(len(classes)) if i not in processed]
            if not todo:
                break
            for i in todo:
                processed.add(i)
                nb = neighbours(classes[i]['gram'], p)
                nlines.setdefault(p, set()).add(len(nb))
                for Gp, v in nb:
                    j, new = add(Gp, '%d-nbr of %d' % (p, i))
                    edges[p].append((i, j))
        # after p-closure, record
    # automorphism orders and mass
    mass = F(0)
    for c in classes:
        c['aut'] = len(L.maps(c['gram'], c['gram']))
        mass += F(1, c['aut'])
    # check genus-level invariants
    for c in classes:
        assert L.det(c['gram']) == 25137 and L.level(c['gram']) == 1197
    res = {'primes': primes, 'n_classes': len(classes), 'mass': str(mass), 'iso_tests': iso_tests,
           'lines_per_class': {str(p): sorted(nlines[p]) for p in primes},
           'B_is_new_class': newB, 'B_index': iB,
           'classes': [{'gram': c['gram'], 'aut': c['aut'], 'origin': c['origin'],
                        'theta40': list(c['inv'])} for c in classes],
           'edges': {str(p): sorted(set(edges[p])) for p in primes},
           'seconds': round(time.time() - t0, 1)}
    # connectivity per prime
    for p in primes:
        adj = {}
        for i, j in edges[p]:
            adj.setdefault(i, set()).add(j); adj.setdefault(j, set()).add(i)
        comp = {}
        for s in range(len(classes)):
            if s in comp:
                continue
            stack = [s]; comp[s] = s
            while stack:
                x = stack.pop()
                for y in adj.get(x, ()):
                    if y not in comp:
                        comp[y] = s; stack.append(y)
        res['components_%d' % p] = len(set(comp.values()))
    with open(outp, 'w', newline='\n') as fh:
        json.dump(res, fh, indent=1)
    print('GEN134', res['n_classes'], 'classes, mass', res['mass'], 'components',
          {p: res['components_%d' % p] for p in primes}, 'lines', res['lines_per_class'], res['seconds'], 's')


if __name__ == '__main__':
    main()

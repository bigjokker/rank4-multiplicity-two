"""R134 lead item 2: denominator-k transports between the pencils A(u) = A0 + u A1 and B(u) = B0 + u B1 on a closed
interval [l, h] (0 < l <= h).

A transport is an integer matrix M with M^T A(u) M = k^2 B(u) for some u in [l, h].  For every column y_j of a basis Y
of Z^4 (reduced for B at the interval's geometric middle), x_j = M y_j satisfies A(l)[x_j] <= k^2 B(h)[y_j], because
A1, B1 are positive semidefinite.  All such x are enumerated exactly; the four diagonal and six bilinear equations are
affine in u, so each either holds identically, pins one rational u (kept only if l <= u <= h), or fails.  Every
solution is recorded with its pinned u (or 'all') and its rank modulo k.

Usage: trans134.py OUT.json K l h [l h ...]   (fractions like 1/63) ;  or  trans134.py OUT.json K --cover l0 h0 ratio
Standard library only."""
import json
import os
import sys
import time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lat134 as L  # noqa: E402

A0 = [[14, 7, 0, 4], [7, 14, 0, 5], [0, 0, 0, 0], [4, 5, 0, 2]]
A1 = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 126, 33], [0, 0, 33, 10]]
B0 = A0
B1 = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 126, 75], [0, 0, 75, 46]]
PAIRS = {'AB': (A0, A1, B0, B1), 'AA': (A0, A1, A0, A1), 'BB': (B0, B1, B0, B1)}


def mv(G, x):
    return [sum(G[i][j] * x[j] for j in range(4)) for i in range(4)]


def dot(a, b):
    return sum(p * q for p, q in zip(a, b))


def rank_mod(M, p):
    m = [[x % p for x in r] for r in M]
    rk = 0
    rows, cols = len(m), len(m[0])
    for c in range(cols):
        piv = next((r for r in range(rk, rows) if m[r][c] % p), None)
        if piv is None:
            continue
        m[rk], m[piv] = m[piv], m[rk]
        inv = pow(m[rk][c], -1, p)
        m[rk] = [(v * inv) % p for v in m[rk]]
        for r in range(rows):
            if r != rk and m[r][c]:
                f = m[r][c]
                m[r] = [(v - f * w) % p for v, w in zip(m[r], m[rk])]
        rk += 1
    return rk


def pencil(G0, G1, u):
    return [[G0[i][j] + u * G1[i][j] for j in range(4)] for i in range(4)]


def int_scaled(G0, G1, u):
    """(q*G(u)) as integers for u = p/q."""
    u = F(u)
    return [[u.denominator * G0[i][j] + u.numerator * G1[i][j] for j in range(4)] for i in range(4)], u.denominator


def ellipsoid(G0, G1, l, bound):
    """All integer x != 0 with G(l)[x] <= bound (exact)."""
    g, q = int_scaled(G0, G1, l)
    gr, U = L.lll(g)
    sv = L.vectors(gr, F(bound) * q)
    out = []
    for nrm, vs in sv.items():
        for z in vs:
            out.append(tuple(sum(U[i][j] * z[j] for j in range(4)) for i in range(4)))
    return out


def search(pair, k, l, h, max_keep=50):
    a0, a1, b0, b1 = PAIRS[pair]
    l, h = F(l), F(h)
    k2 = k * k
    # basis of the target lattice reduced at the geometric middle (any rational point works)
    m = (l + h) / 2
    gB, _ = int_scaled(b0, b1, m)
    _, Y = L.lll(gB)
    ys = [tuple(Y[i][j] for i in range(4)) for j in range(4)]
    cols = []
    for y in ys:
        Bh = sum(y[i] * (b0[i][j] + h * b1[i][j]) * y[j] for i in range(4) for j in range(4))
        cand = ellipsoid(a0, a1, l, k2 * Bh)
        yb0 = dot(y, mv(b0, y)); yb1 = dot(y, mv(b1, y))
        free, pinned = [], {}
        data = []
        for x in cand:
            A0x, A1x = mv(a0, x), mv(a1, x)
            al = dot(x, A0x) - k2 * yb0
            be = dot(x, A1x) - k2 * yb1
            idx = len(data)
            data.append((x, A0x, A1x))
            if be == 0:
                if al == 0:
                    free.append(idx)
            else:
                u = F(-al, be)
                if l <= u <= h:
                    pinned.setdefault(u, []).append(idx)
        cols.append({'y': y, 'bound': str(k2 * Bh), 'n_cand': len(cand), 'data': data, 'free': free,
                     'pinned': pinned, 'n_free': len(free), 'n_pinned': sum(map(len, pinned.values()))})
    order = sorted(range(4), key=lambda j: cols[j]['n_free'] + cols[j]['n_pinned'])
    # bilinear targets
    yB0 = [[dot(ys[i], mv(b0, ys[j])) for j in range(4)] for i in range(4)]
    yB1 = [[dot(ys[i], mv(b1, ys[j])) for j in range(4)] for i in range(4)]
    sols = []
    counts = {}
    nodes = [0]

    def rec(t, state, chosen):
        nodes[0] += 1
        if t == 4:
            X = [None] * 4
            for j, idx in chosen:
                X[j] = cols[j]['data'][idx][0]
            Xm = [[X[j][i] for j in range(4)] for i in range(4)]          # columns x_j
            Yinv = L.inverse(Y)
            M = L.matmul([[F(v) for v in r] for r in Xm], Yinv)
            assert all(v.denominator == 1 for r in M for v in r)
            M = [[int(v) for v in r] for r in M]
            # exact verification
            if state is None:
                ok = (L.congr(M, a0) == [[k2 * v for v in r] for r in b0] and
                      L.congr(M, a1) == [[k2 * v for v in r] for r in b1])
            else:
                ok = L.congr(M, pencil(a0, a1, state)) == [[k2 * v for v in r] for r in pencil(b0, b1, state)]
            assert ok
            rk = rank_mod(M, k) if k > 1 else 0
            key = ('all' if state is None else str(state), rk)
            counts[key] = counts.get(key, 0) + 1
            if len(sols) < max_keep:
                sols.append({'u': 'all' if state is None else str(state), 'rank_mod_k': rk, 'M': M})
            return
        j = order[t]
        c = cols[j]
        if state is None:
            pool = list(c['free']) + [i for v in c['pinned'].values() for i in v]
        else:
            pool = list(c['free']) + c['pinned'].get(state, [])
        for idx in pool:
            x, A0x, A1x = c['data'][idx]
            # own diagonal
            st = state
            al = dot(x, A0x) - k2 * dot(c['y'], mv(b0, c['y']))
            be = dot(x, A1x) - k2 * dot(c['y'], mv(b1, c['y']))
            st = upd(st, al, be, l, h)
            if st is False:
                continue
            good = True
            for (i, jdx) in chosen:
                xi = cols[i]['data'][jdx][0]
                al = dot(xi, A0x) - k2 * yB0[i][j]
                be = dot(xi, A1x) - k2 * yB1[i][j]
                st = upd(st, al, be, l, h)
                if st is False:
                    good = False
                    break
            if good:
                chosen.append((j, idx))
                rec(t + 1, st, chosen)
                chosen.pop()

    rec(0, None, [])
    return {'pair': pair, 'k': k, 'l': str(l), 'h': str(h), 'Y': [list(y) for y in ys],
            'columns': [{'y': list(c['y']), 'bound': c['bound'], 'n_cand': c['n_cand'], 'n_free': c['n_free'],
                         'n_pinned': c['n_pinned'], 'n_pin_values': len(c['pinned'])} for c in cols],
            'nodes': nodes[0], 'solutions_by_u_rank': {'%s|%d' % kk: v for kk, v in sorted(counts.items())},
            'n_solutions': sum(counts.values()), 'kept': sols}


def upd(st, al, be, l, h):
    if be == 0:
        return st if al == 0 else False
    u = F(-al, be)
    if not (l <= u <= h):
        return False
    if st is None:
        return u
    return st if st == u else False


def main():
    outp = sys.argv[1]
    k = int(sys.argv[2])
    pair = 'AB'
    args = sys.argv[3:]
    if args and args[0].startswith('--pair='):
        pair = args[0].split('=')[1]
        args = args[1:]
    if args[0] == '--cover':
        l0, h0, ratio = F(args[1]), F(args[2]), F(args[3])
        ivs = []
        a = l0
        while a < h0:
            b = min(a * ratio, h0)
            ivs.append((a, b))
            a = b
    else:
        ivs = [(F(args[i]), F(args[i + 1])) for i in range(0, len(args), 2)]
    t0 = time.time()
    res = {'k': k, 'pair': pair, 'intervals': []}
    for l, h in ivs:
        t1 = time.time()
        r = search(pair, k, l, h)
        r['seconds'] = round(time.time() - t1, 2)
        res['intervals'].append(r)
        print('k=%d [%s, %s] cand %s nodes %d sols %s %.1fs' % (k, l, h, [c['n_cand'] for c in r['columns']],
              r['nodes'], r['solutions_by_u_rank'], r['seconds']), flush=True)
    # contiguity of the cover
    res['cover'] = [str(ivs[0][0]), str(ivs[-1][1])]
    res['contiguous'] = all(ivs[i][1] == ivs[i + 1][0] for i in range(len(ivs) - 1))
    res['seconds'] = round(time.time() - t0, 1)
    with open(outp, 'w', newline='\n') as fh:
        json.dump(res, fh, indent=1)
    print('TRANS134 done', res['cover'], 'contiguous', res['contiguous'], res['seconds'], 's')


if __name__ == '__main__':
    main()

"""Referee check for the manuscript (the {3,19} family). Standard library only; exact arithmetic.

Run from this folder or anywhere:  python -I -B check_paper2.py [--quick] [--out RESULT.json]
Inputs (literal copies, sha256 recorded in ../SHA256SUMS): inputs/FLIPS.json, FINITE.json, EXCEPTIONS.json,
R137_POINT_E.json, R137_POINT_B.json, FAM134.json.

Norm convention: Q[x] = x^T G x; all lattices here are even; theta exponent = Q/2.
Member X in {A, B} at coprime positive integers (i, j): Gram G = i*X0 + j*X1, ratio t = j/i.
"""
import json, os, sys, time, itertools
from fractions import Fraction as Fr
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from p2lib import (F, T, mul, madd, scal, ident, det, inv, rank, denom_lcm, vp, ppart, module_hnf,
                   same_module, comp_isometry, plain_isometry, theta_counts, theta2_counts, level, qf)

QUICK = '--quick' in sys.argv
OUT = sys.argv[sys.argv.index('--out') + 1] if '--out' in sys.argv else os.path.join(HERE, 'RESULT_check_paper2.json')
INP = os.path.join(HERE, 'inputs')

X0 = F([[14, 7, 0, 4], [7, 14, 0, 5], [0, 0, 0, 0], [4, 5, 0, 2]])
X1 = {'A': F([[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 126, 33], [0, 0, 33, 10]]),
      'B': F([[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 126, 75], [0, 0, 75, 46]])}
OTHER = {'A': 'B', 'B': 'A'}

checks = []   # (name, ok, detail)
timing = {}


def check(name, ok, detail=None):
    checks.append({'name': name, 'ok': bool(ok), 'detail': detail})
    print(('PASS ' if ok else 'FAIL ') + name + ('' if detail is None else '  ' + json.dumps(detail, default=str)[:300]),
          flush=True)


def G(X, i, j):
    return madd(scal(i, X0), scal(j, X1[X]))


def load(name):
    with open(os.path.join(INP, name), encoding='utf-8') as f:
        return json.load(f)


# ---------------------------------------------------------------- S1 native data
def s1():
    t0 = time.time()
    A, B = G('A', 1, 1), G('B', 1, 1)
    fam = load('FAM134.json')
    check('S1.grams_match_FAM134', A == F(fam['A']) and B == F(fam['B']) and X0 == F(fam['A0']) == F(fam['B0'])
          and X1['A'] == F(fam['A1']) and X1['B'] == F(fam['B1']))
    check('S1.det_A_B_25137', det(A) == 25137 and det(B) == 25137, [str(det(A)), str(det(B))])
    ok = all(det(G(X, i, j)) == 25137 * (i * j) ** 2 for X in 'AB' for i in range(6) for j in range(6))
    check('S1.det_polynomial_25137_(ij)^2_grid_0..5', ok)
    check('S1.level_1197', level(A) == 1197 and level(B) == 1197, [level(A), level(B)])
    check('S1.even_semidefinite_components', all(M[k][k] % 2 == 0 for M in (X0, X1['A'], X1['B']) for k in range(4))
          and rank(X0) == 2 and rank(X1['A']) == 2 and rank(X1['B']) == 2)
    nmax = 120 if QUICK else 340
    ta, tb = theta_counts(A, nmax), theta_counts(B, nmax)
    check('S1.theta_equal_(1,1)_through_q^%d' % nmax, ta == tb, ta[:13])
    R = 400 if QUICK else 1200
    d2a, d2b = theta2_counts(X0, X1['A'], R), theta2_counts(X0, X1['B'], R)
    check('S1.two_variable_counts_equal_total_norm<=%d' % R, d2a == d2b, {'pairs': len(d2a), 'vectors': sum(d2a.values())})
    check('S1.not_isometric_(1,1)', plain_isometry(A, B) == [] and len(plain_isometry(A, A)) == 1)
    nj = {j: (len(plain_isometry(G('A', 1, j), G('B', 1, j))), len(plain_isometry(G('A', 1, j), G('A', 1, j))))
          for j in (2, 3)}
    check('S1.not_isometric_j=2,3', all(v == (0, 1) for v in nj.values()), nj)
    # hand-checkable witness: the norm-12 pair and the norm-20 pair; |inner product| 2 on A, 4 on B
    from p2lib import short_vectors
    wit = {}
    for X, GX in (('A', A), ('B', B)):
        sv = short_vectors(GX, 20)
        v12 = [v for v, n in sv if n == 12]
        v20 = [v for v, n in sv if n == 20]
        wit[X] = {'n12': len(v12), 'n20': len(v20), 'v12': v12[:1], 'v20': v20[:1],
                  'abs_inner': sorted({abs(qf(GX, list(a), list(b))) for a in v12 for b in v20})}
    check('S1.witness_norm12_norm20_inner_2_vs_4', wit['A']['abs_inner'] == [2] and wit['B']['abs_inner'] == [4]
          and wit['A']['n12'] == wit['B']['n12'] == 2 and wit['A']['n20'] == wit['B']['n20'] == 2, wit)
    # index-three placement valid at every ratio: (M3/3) carries both components of B onto those of A
    M3 = F([[3, 0, 0, 0], [0, 3, 0, 0], [0, 0, 3, 1], [0, 0, 0, 3]])
    comp = mul(mul(T(M3), X0), M3) == scal(9, X0) and mul(mul(T(M3), X1['A']), M3) == scal(9, X1['B'])
    phi = scal(Fr(1, 3), M3)
    # intersection Z^4 ∩ phi Z^4: x = phi y integral <=> M3 y = 0 mod 3; index in each = 3
    sub = [y for y in itertools.product(range(3), repeat=4) if all(sum(M3[r][c] * y[c] for c in range(4)) % 3 == 0 for r in range(4))]
    idx_phi = 81 // len(sub)          # [phi Z^4 : Z^4 ∩ phi Z^4]
    idx_Z = idx_phi if abs(det(phi)) == 1 else None  # equal covolumes: the two indices agree
    check('S1.index3_placement_all_ratios', comp and abs(det(phi)) == 1 and idx_phi == 3 and idx_Z == 3,
          {'componentwise': comp, '|det phi|': str(abs(det(phi))), 'index': [idx_phi, idx_Z]})
    # glue index: [G : H + K] = 7 where H = span(e1,e2) (Gram [[14,7],[7,14]]), K = ker X0 ∩ Z^4
    Kb = [[0, 1], [0, 2], [1, 0], [0, -7]]  # columns e3 and (1,2,0,-7)
    for X in 'AB':
        GX = G(X, 1, 1)
        HK = det([[14, 7], [7, 14]]) * det(mul(mul(T(F(Kb)), GX), F(Kb)))
        check('S1.%s_glue_index_7' % X, HK == 49 * 25137, str(HK))
    timing['S1'] = round(time.time() - t0, 2)


# ---------------------------------------------------------------- flip rule (F2 table) and partial duals
def flip_rule(X, i, j, p):
    """Predicted (member, a0, a1): the unscaled partial dual D_p of G(X,i,j) in the fixed metric has
    component forms a0*Y0 and a1*Y1 (Y0 = X0) up to a simultaneous integral isometry."""
    ip, jp = ppart(i, p), ppart(j, p)
    if p == 3:
        return OTHER[X], Fr(i, 3 * ip * ip), Fr(j, 9 * jp * jp)
    if p == 19:
        return OTHER[X], Fr(i, ip * ip), Fr(j, 19 * jp * jp)
    if p == 7:
        return X, Fr(i, 7 * ip * ip), Fr(j, 7 * jp * jp)
    return X, Fr(i, ip * ip), Fr(j, jp * jp)


def partial_dual_basis(Gm, primes):
    """Basis (columns) of L^# ∩ L[1/P] for L = Z^n with integral Gram Gm, P = product of primes:
    L + d' L^#, d' = part of det prime to the primes."""
    n = len(Gm)
    d = abs(det(Gm))
    d = d.numerator
    dprime = d
    for p in primes:
        dprime //= ppart(d, p)
    Gi = inv(Gm)
    allcols = [[Fr(int(r == c)) for c in range(n)] + [dprime * Gi[r][c] for c in range(n)] for r in range(n)]
    dd, H = module_hnf(allcols)
    basis = T([[Fr(x, dd) for x in row] for row in H])
    return basis


def forms_on(basis, i, j, X):
    Bf = basis
    return (mul(mul(T(Bf), scal(i, X0)), Bf), mul(mul(T(Bf), scal(j, X1[X])), Bf))


def s2_witnesses():
    t0 = time.time()
    fl = load('FLIPS.json')['bases']
    cfac = {3: (Fr(1, 3), Fr(1, 9)), 7: (Fr(1, 7), Fr(1, 7)), 19: (Fr(1), Fr(1, 19))}
    for key, rec in sorted(fl.items()):
        X, p = key.split('_')
        p = int(p)
        Tm = [[Fr(x, rec['den']) for x in row] for row in rec['num']]
        Y = rec['target']
        c0, c1 = cfac[p]
        Xg = G(X, 1, 1)
        e0 = mul(mul(T(Tm), X0), Tm) == scal(c0, X0)
        e1 = mul(mul(T(Tm), X1[X]), Tm) == scal(c1, X1[Y])
        dens = {x.denominator for r in Tm for x in r}
        pden = all(ppart(dn, p) == dn for dn in dens)
        integ = all(x.denominator == 1 for r in mul(Xg, Tm) for x in r)
        dT = abs(det(Tm))
        dpart = ppart(25137, p)
        detok = dT == Fr(1, dpart)
        mod = same_module(Tm, partial_dual_basis(Xg, [p]))
        pred = flip_rule(X, 1, 1, p)
        rule = (pred[0] == Y and pred[1] == c0 and pred[2] == c1)
        check('S2.witness_%s' % key, e0 and e1 and pden and integ and detok and mod and rule,
              {'target': Y, 'c0': str(c0), 'c1': str(c1), 'X0': e0, 'X1': e1, 'p_power_den': pden, 'XT_integral': integ,
               '|detT|=1/(det X)_p': detok, 'module=L#∩L[1/p]': mod, 'matches_F2_table': rule})
    # damaged controls: a sign and a denominator changed in A_3 must fail
    rec = fl['A_3']
    bad1 = [[Fr(x, rec['den']) for x in row] for row in rec['num']]
    bad1[2][3] = -bad1[2][3]
    bad2 = [[Fr(x, 3 * rec['den']) for x in row] for row in rec['num']]
    ok1 = mul(mul(T(bad1), X1['A']), bad1) != scal(Fr(1, 9), X1['B']) or not same_module(bad1, partial_dual_basis(G('A', 1, 1), [3]))
    ok2 = not same_module(bad2, partial_dual_basis(G('A', 1, 1), [3]))
    check('S2.damaged_witness_rejected(sign,denominator)', ok1 and ok2)
    timing['S2'] = round(time.time() - t0, 2)


def p_matrix(X):
    Xg = G(X, 1, 1)
    return mul(inv(Xg), X0)


AUT_H = None


def cert_route(X, i, j, p, basis, Y):
    """Transport route: D_p L(i,j) = C^{-1} T R Z^4, C = i_p P + j_p (1-P), R = hexagon automorphism on the
    P_Y-plane and +-1 on the complementary plane. Returns the (index of R, sign) that works, or None."""
    fl = load('FLIPS.json')['bases']
    key = '%s_%d' % (X, p)
    Tm = [[Fr(x, fl[key]['den']) for x in row] for row in fl[key]['num']] if key in fl else ident(4)
    P = p_matrix(X)
    I4 = ident(4)
    ip, jp = ppart(i, p), ppart(j, p)
    Cinv = madd(scal(Fr(1, ip), P), scal(Fr(1, jp), madd(I4, P, 1, -1)))
    PY = p_matrix(Y)
    for k, M in enumerate(AUT_H):
        Mt = [[Fr(M[0][0]), Fr(M[0][1]), 0, 0], [Fr(M[1][0]), Fr(M[1][1]), 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
        for eps in (1, -1):
            R = madd(mul(Mt, PY), madd(I4, PY, 1, -1), 1, eps)
            S = mul(mul(Cinv, Tm), R)
            if same_module(S, basis):
                f0, f1 = forms_on(S, i, j, X)
                return (k, eps, f0, f1)
    return None


def flip_rows():
    rows = []
    caps = {2: 5, 3: 4, 5: 3, 7: 3, 11: 2, 19: 2}
    others = [1, 2, 3, 5, 7, 10, 13, 19, 21]
    for p, emax in caps.items():
        for e in range(1, emax + 1):
            for o in others:
                if o % p == 0:
                    continue
                for (i, j) in ((p ** e, o), (o, p ** e)):
                    if gcd(i, j) == 1 and max(i, j) / min(i, j) <= 6000:
                        rows.append((i, j, p))
    rows = sorted(set(rows))
    if QUICK:
        rows = rows[::6]
    return rows


def s3_flip_rows():
    global AUT_H
    t0 = time.time()
    fam = load('FAM134.json')
    AUT_H = [a['M'] for a in fam['A2_automorphisms']]
    Hg = F([[14, 7], [7, 14]])
    check('S3.hexagon_automorphisms_12', len(AUT_H) == 12 and all(mul(mul(T(F(M)), Hg), F(M)) == Hg for M in AUT_H))
    rows = flip_rows()
    res = []
    nbad = 0
    for X in 'AB':
        for (i, j, p) in rows:
            Y, a0, a1 = flip_rule(X, i, j, p)
            basis = partial_dual_basis(G(X, i, j), [p])
            f0, f1 = forms_on(basis, i, j, X)
            sols, _ = comp_isometry(f0, f1, scal(a0, X0), scal(a1, X1[Y]))
            wrong, _ = comp_isometry(f0, f1, scal(a0, X0), scal(a1, X1[OTHER[Y]]))
            cr = cert_route(X, i, j, p, basis, Y)
            crok = cr is not None and cr[2] == scal(a0, X0) and cr[3] == scal(a1, X1[Y])
            ok = bool(sols) and not wrong and crok
            nbad += not ok
            res.append({'X': X, 'i': i, 'j': j, 'p': p, 'pred': [Y, str(a0), str(a1)], 'found': bool(sols),
                        'other_member': bool(wrong), 'cert_route': None if cr is None else [cr[0], cr[1]], 'ok': ok})
    nneg = sum(1 for r in res if r['i'] % r['p'] == 0)
    n7 = sum(1 for r in res if r['p'] == 7)
    check('S3.flip_rows_identified', nbad == 0, {'rows': len(res), 'failures': nbad, 'rows_with_p|i (negative valuation)': nneg,
                                               'rows_at_p=7': n7})
    timing['S3'] = round(time.time() - t0, 2)
    return res


# ---------------------------------------------------------------- S4 composite and tail controls
def s4_controls():
    t0 = time.time()
    # mixed denominator: t = 11/84 on member A, all three flips at once (L^# ∩ L[1/42]) -> B at 308
    basis = partial_dual_basis(G('A', 84, 11), [2, 3, 7])
    f0, f1 = forms_on(basis, 84, 11, 'A')
    a0, a1 = Fr(1, 1764), Fr(11, 63)
    sols, _ = comp_isometry(f0, f1, scal(a0, X0), scal(a1, X1['B']))
    wrong, _ = comp_isometry(f0, f1, scal(a0, X0), scal(a1, X1['A']))
    # in the rescaled even form: 1764 * forms = (X0, 308 X1[B])
    check('S4.mixed_denominator_11/84_A_to_B(1,308)', bool(sols) and not wrong,
          {'forms': [str(a0), str(a1)], 'ratio': str(a1 / a0), 'rescaled_even': '1764 -> (1, 308)'})
    # upper-tail prime power: j = 3^7 on member A, flip at 3 -> B at ratio 3^-8
    Y, a0, a1 = flip_rule('A', 1, 2187, 3)
    basis = partial_dual_basis(G('A', 1, 2187), [3])
    f0, f1 = forms_on(basis, 1, 2187, 'A')
    sols, _ = comp_isometry(f0, f1, scal(a0, X0), scal(a1, X1[Y]))
    check('S4.upper_tail_3^7_flip_at_3', bool(sols) and Y == 'B' and a1 / a0 == Fr(1, 3 ** 8), [Y, str(a0), str(a1)])
    # full dual reciprocity t -> 1/(57 t): all primes of 57*i*j at once
    for (i, j) in [(1, 1), (2, 5), (7, 3)]:
        primes = sorted({q for q in (2, 3, 5, 7, 19) if (57 * i * j) % q == 0})
        basis = partial_dual_basis(G('A', i, j), primes)
        f0, f1 = forms_on(basis, i, j, 'A')
        # predicted by composing the table
        X, a, b = 'A', Fr(i), Fr(j)
        for q in primes:
            ii, jj = a, b
            ipp, jpp = ppart(ii, q), ppart(jj, q)
            if q == 3:
                X, a, b = OTHER[X], ii / (3 * ipp * ipp), jj / (9 * jpp * jpp)
            elif q == 19:
                X, a, b = OTHER[X], ii / (ipp * ipp), jj / (19 * jpp * jpp)
            elif q == 7:
                a, b = ii / (7 * ipp * ipp), jj / (7 * jpp * jpp)
            else:
                a, b = ii / (ipp * ipp), jj / (jpp * jpp)
        sols, _ = comp_isometry(f0, f1, scal(a, X0), scal(b, X1[X]))
        check('S4.full_dual_(%d,%d)' % (i, j), bool(sols) and X == 'A' and (b / a) == 1 / (57 * Fr(j, i)),
              [X, str(a), str(b), 'ratio', str(b / a)])
    timing['S4'] = round(time.time() - t0, 2)


# ---------------------------------------------------------------- S5 coset table of H = A2(7), minor
def s5_cosets():
    t0 = time.time()
    DMAX = 400
    classes = [(x, y) for x in range(21) for y in range(21) if (x - y) % 3 == 0]
    ser = {c: [0] * (DMAX + 1) for c in classes}
    B = 80
    for u in range(-B, B + 1):
        for v in range(-B, B + 1):
            if (u - v) % 3:
                continue
            n2 = u * u + u * v + v * v
            if n2 <= 3 * DMAX:
                ser[(u % 21, v % 21)][n2 // 3] += 1
    # completeness of the box: u^2+uv+v^2 >= (3/4) max(|u|,|v|)^2, so |u|,|v| <= 40 suffice for n2 <= 1200
    fam = load('FAM134.json')
    auts = [a['M'] for a in fam['A2_automorphisms']]
    orbit = {}
    for c in classes:
        orb = frozenset(((M[0][0] * c[0] + M[0][1] * c[1]) % 21, (M[1][0] * c[0] + M[1][1] * c[1]) % 21) for M in auts)
        orbit[c] = orb
    orbits = sorted(set(orbit.values()), key=lambda o: (len(o), min(o)))
    byser = {}
    for c in classes:
        byser.setdefault(tuple(ser[c]), []).append(c)
    parts = sorted((frozenset(v) for v in byser.values()), key=lambda o: (len(o), min(o)))
    check('S5.147_classes_20_series_equal_20_orbits', len(classes) == 147 and len(parts) == 20 and set(parts) == set(orbits),
          {'orbit_sizes': [len(o) for o in orbits]})
    reps = [min(o) for o in orbits]
    fin = load('FINITE.json')
    check('S5.orbit_sizes_match_FINITE', sorted(len(o) for o in orbits) == sorted(fin['orbits']))
    rows = [ser[r][:50] for r in reps]
    r49 = rank(rows)
    r48 = rank([r[:49] for r in rows])
    check('S5.rank_20_on_degrees_0..49', r49 == 20, {'rank_0..49': r49, 'rank_0..48': r48})
    piv = fin['pivot_degrees']
    minor = det([[ser[tuple(rr)][d] for d in piv] for rr in fin['row_reps']])
    myminor = det([[ser[r][d] for d in piv] for r in reps])
    check('S5.recorded_rows_minor_|det|=24', abs(minor) == 24 and abs(myminor) == 24 and max(piv) == 49,
          {'det_recorded_rows': str(minor), 'det_my_rows': str(myminor), 'pivots': piv})
    # glue classes: g = (h1+2h2)/7 = (3,6)/21; its six multiples and the mirror line
    g = (3, 6)
    line = {((k * g[0]) % 21, (k * g[1]) % 21) for k in range(1, 7)}
    mirror = {(b, a) for (a, b) in line}  # reflection h1 <-> h2
    gser = tuple(ser[g])
    same = {c for c in classes if tuple(ser[c]) == gser}
    fglue = {tuple(c) for c in fin['glue']}
    lead = [d for d in range(DMAX + 1) if gser[d]][:4]
    check('S5.glue_series_shared_by_exactly_two_punctured_lines', same == line | mirror and len(same) == 12 and same == fglue,
          {'first_degrees_units_2/21': lead, 'norms': [str(Fr(2 * d, 21)) for d in lead]})
    check('S5.glue_series_begins_q21+q63+q84+q147', lead == [21, 63, 84, 147] and all(gser[d] == 1 for d in lead))
    zero_unique = [c for c in classes if tuple(ser[c]) == tuple(ser[(0, 0)])] == [(0, 0)]
    check('S5.zero_class_series_unique', zero_unique)
    timing['S5'] = round(time.time() - t0, 2)
    return {'rank49': r49, 'rank48': r48, 'minor_recorded_rows': str(minor), 'minor_my_rows': str(myminor)}


# ---------------------------------------------------------------- S6 binary flags
def red_form(Gm):
    """Reduced binary form (a, b, c) of a positive binary Gram [[a, b/2],[b/2, c]] up to GL2(Z) (|b| <= a <= c, b >= 0)."""
    a, h, c = Gm[0][0], Gm[0][1], Gm[1][1]
    while True:
        if abs(2 * h) > a:
            q = round(h / a)
            c = c - 2 * q * h + q * q * a
            h = h - q * a
        if a > c:
            a, c = c, a
            continue
        if abs(2 * h) <= a <= c:
            return (a, abs(2 * h), c)


def s6_flags():
    t0 = time.time()
    out = {}
    Pb = {X: [[X1[X][2][2], X1[X][2][3]], [X1[X][3][2], X1[X][3][3]]] for X in 'AB'}
    for X in 'AB':
        P = Pb[X]
        subs = []
        for line in [(1, k) for k in range(7)] + [(0, 1)]:
            # sublattice {x : line . x = 0 mod 7} with line = (a,b): basis via HNF
            a, b = line
            # vectors (x3,x4) with a*x3 + b*x4 = 0 mod 7
            v = [1, (-a * pow(b, -1, 7)) % 7] if b % 7 else [0, 1]
            cols = T(F([[7, 0], [0, 7], v]))
            _, Hn = module_hnf(cols)
            Bs = T(F(Hn))
            Gs = mul(mul(T(Bs), P), Bs)
            assert det(Bs) in (7, -7)
            subs.append((line, red_form(Gs)))
        out[X] = subs
    K = red_form(mul(mul(T(F([[1, 0], [0, 7]])), Pb['A']), F([[1, 0], [0, 7]])))
    for X in 'AB':
        forms = [f for _, f in out[X]]
        nK = sum(1 for f in forms if f == K)
        check('S6.%s_exactly_two_of_eight_index7_sublattices_have_kernel_form' % X, nK == 2 and len(set(forms)) == 7,
              {'kernel_form': K, 'forms': forms})
    fin = load('FINITE.json')
    check('S6.flag_forms_match_FINITE(halved)', sorted(f for _, f in out['A']) == sorted(tuple(2 * x for x in f) for f in fin['binary_flags']))
    check('S6.reduced_projection_(10,6,18)_and_kernel_(70,42,126)',
          red_form(Pb['A']) == (10, 6, 18) and red_form(Pb['B']) == (10, 6, 18) and K == (70, 42, 126))
    # automorphisms of the projection: only +-1; isometries A-projection -> B-projection: two (+-M1);
    autA = plain_isometry(Pb['A'], Pb['A'], limit=10)
    isoAB = plain_isometry(Pb['A'], Pb['B'], limit=10)
    # native kernels: {7 | x4} in both coordinate systems; an isometry carries K_A to a flag of B different from K_B
    KA = F([[1, 0], [0, 7]])
    rng = range(-80, 81)
    vs = [[x, y] for x in rng for y in rng if qf(Pb['A'], [x, y]) == Pb['B'][0][0]]
    ws = [[x, y] for x in rng for y in rng if qf(Pb['A'], [x, y]) == Pb['B'][1][1]]
    Ms = [[[v[0], w[0]], [v[1], w[1]]] for v in vs for w in ws
          if qf(Pb['A'], v, w) == Pb['B'][0][1] and abs(v[0] * w[1] - v[1] * w[0]) == 1]
    images_ok = True
    for M in Ms:
        # M maps B-coordinates to A-coordinates; K_B = {7 | x4} in B-coordinates; its image vs K_A
        KBimg = mul(F(M), KA)
        images_ok &= not same_module(KBimg, KA)
    check('S6.flags_not_exchanged_by_Aut(+-1)_and_members_are_the_two_flags',
          len(autA) == 2 and len(Ms) == 2 and images_ok, {'aut_proj': len(autA), 'iso_proj_A_B': len(Ms), 'maps': Ms})
    timing['S6'] = round(time.time() - t0, 2)
    return out


# ---------------------------------------------------------------- S7 exceptional set and its two recorded covers
def Nj(j):
    a, c = vp(j, 3), vp(j, 7)
    jp = j // (3 ** a * 7 ** c)
    return jp * (3 ** (a + 1) if a >= 2 else 1) * 7 ** c


def flip_images(t):
    """All flip images (ratio, swapped?) of a positive rational t under subsets of single-prime flips."""
    primes = sorted({q for q in range(2, 200) if all(q % r for r in range(2, int(q ** .5) + 1))
                     and (t.numerator * t.denominator * 57) % q == 0})
    out = []
    for k in range(len(primes) + 1):
        for S in itertools.combinations(primes, k):
            u, sw = t, False
            for q in S:
                v = vp(u, q)
                if q in (3, 19):
                    u = u * Fr(q) ** (-1 - 2 * v)
                    sw = not sw
                else:
                    u = u * Fr(q) ** (-2 * v)
            out.append((u, sw, S))
    return out


def s7_exceptions():
    t0 = time.time()
    LIM = 21609  # = 49 * 9 * 49 bounds every j with N(j) <= 49 (j' <= 49, a <= 2, c <= 2)
    E = [j for j in range(1, LIM + 1) if Nj(j) <= 49]
    check('S7.exceptional_set_67_max_147', len(E) == 67 and max(E) == 147, {'E': E})
    ex = load('EXCEPTIONS.json')
    pe = load('R137_POINT_E.json')
    # program II: decision at a flip image in [1/456, 8]
    ok_a, ok_f, ok_i = True, True, True
    det_a = []
    for r in ex:
        j, t = r['j'], Fr(r['t'])
        u, sw = Fr(j), False
        for q in r['flips']:
            v = vp(u, q)
            u = u * Fr(q) ** ((-1 - 2 * v) if q in (3, 19) else (-2 * v))
        br = r['branches']
        cls = sorted(k for k in br if k.startswith('class_'))
        good = (u == t and Fr(1, 456) <= t <= 8 and cls == ['class_A', 'class_B'] and br['class_A'] > 0 and br['class_B'] > 0)
        ok_a &= good
        if not good:
            det_a.append(r['j'])
    check('S7.program_II_67_flip_images_in_[1/456,8]_two_classes', ok_a and sorted(r['j'] for r in ex) == E, {'bad': det_a})
    bad_f = [r['j'] for r in pe if not (r['i'] == 1 and sorted(r['counts']) == ['A', 'B'] and r['counts']['A'] > 0
                                         and r['counts']['B'] > 0 and r['unresolved'] == [])]
    check('S7.program_I_67_direct_readings_two_classes', not bad_f and sorted(r['j'] for r in pe) == E, {'bad': bad_f})
    # every exception has a flip image in the closed interval [1/456, 8]
    noimg = [j for j in E if not any(Fr(1, 456) <= u <= 8 for u, _, _ in flip_images(Fr(j)))]
    in_half = [j for j in E if any(Fr(1, 2) <= u <= 2 for u, _, _ in flip_images(Fr(j)))]
    check('S7.every_exception_has_flip_image_in_[1/456,8]', not noimg, {'missing': noimg, 'with_image_in_[1/2,2]': len(in_half)})
    pb = load('R137_POINT_B.json')
    tails = sorted((r['j'], r['i']) for r in pb)
    okb = all(sorted(r['counts']) == ['A', 'B'] and r['unresolved'] == [] for r in pb)
    check('S7.program_I_13_tail_readings_two_classes', okb and len(pb) == 13, {'(j,i)': tails})
    timing['S7'] = round(time.time() - t0, 2)
    return E


def invariant_factors(Gm):
    """Smith invariant factors of an integer matrix via determinantal divisors."""
    from math import gcd as g2
    n = len(Gm)
    dk = [1]
    for k in range(1, n + 1):
        g = 0
        for rows in itertools.combinations(range(n), k):
            for cols in itertools.combinations(range(n), k):
                g = g2(g, abs(int(det([[Gm[r][c] for c in cols] for r in rows]))))
        dk.append(g)
    return [dk[k] // dk[k - 1] for k in range(1, n + 1)]


def s8_native_scales():
    """Native odd Jordan scales of A(j) (= valuations of invariant factors) against the formulas of Section 6."""
    t0 = time.time()
    bad = []
    samples = [5, 25, 19, 361, 9, 27, 81, 7, 49, 343, 63, 10, 98, 171, 2 * 3 ** 3 * 7 ** 2]
    for j in samples:
        for X in 'AB':
            inv_f = invariant_factors(G(X, 1, j))
            for P in (3, 5, 7, 19):
                sc = sorted(vp(s, P) for s in inv_f)
                v = vp(j, P)
                if P == 3:
                    exp = sorted([0, 1, v, v + 2])
                elif P == 7:
                    exp = sorted([0, 0, v + 1, v + 1])
                elif P == 19:
                    exp = sorted([0, 0, v, v + 1])
                else:
                    exp = sorted([0, 0, v, v])
                if sc != exp:
                    bad.append((X, j, P, sc, exp))
    check('S8.native_odd_scales_match_section6', not bad, {'samples': samples, 'bad': bad})
    timing['S8'] = round(time.time() - t0, 2)


def main():
    t0 = time.time()
    info = {}
    s1()
    s2_witnesses()
    info['flip_rows'] = s3_flip_rows()
    s4_controls()
    info['cosets'] = s5_cosets()
    s6_flags()
    info['E'] = s7_exceptions()
    s8_native_scales()
    timing['total'] = round(time.time() - t0, 2)
    nf = sum(1 for c in checks if not c['ok'])
    out = {'script': 'check_paper2.py', 'quick': QUICK, 'n_checks': len(checks), 'n_fail': nf, 'checks': checks,
           'timing_seconds': timing, 'python': sys.version.split()[0], 'info': info}
    try:
        import ctypes
        out['console_window'] = ctypes.windll.kernel32.GetConsoleWindow()
    except Exception:
        out['console_window'] = None
    with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        json.dump(out, f, indent=1, default=str)
    print('CHECKS %d  FAIL %d  seconds %.1f' % (len(checks), nf, timing['total']))
    sys.exit(1 if nf else 0)


if __name__ == '__main__':
    main()

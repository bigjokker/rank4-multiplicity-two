"""Relative index one and two at every ratio: exact replay of the argument of Appendix C of the paper.

    python -I -B check_index_two.py                      # all checks, a few seconds
    python -I -B check_index_two.py --out RESULT.json    # write the result elsewhere
    python -I -B check_index_two.py --damaged            # negative control: X_B replaced by X_A; must FAIL (exit 1)

A transport of denominator k is an integer matrix M with M^T A(u) M = k^2 B(u) for some real u > 0, where
A(u) = X_0 + u X_A and B(u) = X_0 + u X_B.  A placement of B(u) on A(u) of relative index 2 gives such an M with
k = 2 and rank(M mod 2) = 1; index 1 gives k = 1.  The paper's Appendix C proves that every transport with k <= 2
would have to occur for u in [1/63, 7] (k = 1) or [1/252, 28] (k = 2), or preserve X_0 and X_A separately (then it
works at u = 1).  This script checks the finite facts used by that reduction and runs the exact interval search
(trans134.search) on closed covers of the two middle ranges, with positive controls.

Standard library only.  Exit code 0 iff every check passes.  The engine files lib/lat134.py and lib/trans134.py are
byte copies of the engine used for the original computation (SHA-256 in ../SHA256SUMS)."""
import json
import os
import sys
import time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'lib'))
import lat134 as L  # noqa: E402
import trans134  # noqa: E402

OUT = sys.argv[sys.argv.index('--out') + 1] if '--out' in sys.argv else os.path.join(HERE, 'RESULT_index_two.json')
DAMAGED = '--damaged' in sys.argv
RESULTS = []

X0 = [[14, 7, 0, 4], [7, 14, 0, 5], [0, 0, 0, 0], [4, 5, 0, 2]]
XA = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 126, 33], [0, 0, 33, 10]]
XB = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 126, 75], [0, 0, 75, 46]]
M3 = [[3, 0, 0, 0], [0, 3, 0, 0], [0, 0, 3, 1], [0, 0, 0, 3]]


def check(name, cond, detail=''):
    RESULTS.append({'check': name, 'pass': bool(cond), 'detail': detail})
    print('%-4s %s %s' % ('PASS' if cond else 'FAIL', name, detail), flush=True)


def norm(G, v):
    return sum(v[i] * G[i][j] * v[j] for i in range(4) for j in range(4))


def kills(G, v):
    return all(sum(G[i][j] * v[j] for j in range(4)) == 0 for i in range(4))


def psd_even(G):
    from itertools import combinations
    minors = all(L.det([[G[i][j] for j in S] for i in S]) >= 0 for r in range(1, 5)
                 for S in combinations(range(4), r))
    return minors and all(G[i][i] % 2 == 0 for i in range(4)) and all(G[i][j] == G[j][i] for i in range(4)
                                                                         for j in range(4))


def cover(l0, h0):
    ivs, a = [], F(l0)
    while a < F(h0):
        b = min(a * F(3, 2), F(h0))
        ivs.append((a, b))
        a = b
    return ivs


def run(pair, k, l0, h0):
    agg, n = {}, 0
    for l, h in cover(l0, h0):
        r = trans134.search(pair, k, l, h)
        n += 1
        for key, v in r['solutions_by_u_rank'].items():
            agg[key] = agg.get(key, 0) + v
    return agg, n


def main():
    t0 = time.time()
    if DAMAGED:
        # negative control: the second member is replaced by the first, so transports exist and the
        # no-transport checks below must fail
        trans134.PAIRS['AB'] = (X0, XA, X0, XA)
        print('NOTE --damaged: X_B replaced by X_A in the A-versus-B search (this run must FAIL)', flush=True)
    check('engine data equal the paper (X_0, X_A, X_B)',
          (trans134.A0, trans134.A1, trans134.B0, trans134.B1) == (X0, XA, X0, XB))
    check('X_0, X_A, X_B even, integral, symmetric, positive semidefinite',
          psd_even(X0) and psd_even(XA) and psd_even(XB))
    # kernels used by the tail arguments (C.3, C.4)
    kB0 = [[0, 0, 1, 0], [1, 2, 4, -7]]
    kB1 = [[1, 0, 0, 0], [0, 1, 0, 0]]
    span = L.det([kB0[0], kB0[1], kB1[0], kB1[1]])
    check('ker X_0 = span{(0,0,1,0), (1,2,4,-7)}, ker X_A = ker X_B = span{e1, e2}, complementary',
          all(kills(X0, y) for y in kB0) and all(kills(XA, y) and kills(XB, y) for y in kB1) and span != 0,
          'det of the four vectors %d' % span)
    nB1 = [norm(XB, y) for y in kB0]
    nB0 = [norm(X0, y) for y in kB1]
    check('tail norms: X_B on ker X_0 = 126, 70; X_0 on ker X_B = 14, 14', nB1 == [126, 70] and nB0 == [14, 14],
          '%s %s' % (nB1, nB0))
    small = {k: F(2, max(nB1) * k * k) for k in (1, 2)}
    large = {k: F(max(nB0) * k * k, 2) for k in (1, 2)}
    check('tail thresholds: small u < 2/(126 k^2), large u > 14 k^2/2', small == {1: F(1, 63), 2: F(1, 252)} and
          large == {1: F(7), 2: F(28)}, 'small %s large %s' % ({k: str(v) for k, v in small.items()},
                                                              {k: str(v) for k, v in large.items()}))
    # separate preservation: complete fixed-scale lists at u = 1
    A = [[X0[i][j] + XA[i][j] for j in range(4)] for i in range(4)]
    B = [[X0[i][j] + XB[i][j] for j in range(4)] for i in range(4)]
    n = [len(L.maps(A, B, scale2=k * k)) for k in (1, 2, 3)]
    check('u = 1, complete lists of M with M^T A(1) M = k^2 B(1): k=1 none, k=2 none, k=3 four', n == [0, 0, 4],
          str(n))
    check('M3 = 3*phi preserves X_0 and X_A -> X_B separately (factor 9), rank 1 mod 3',
          L.congr(M3, X0) == [[9 * v for v in r] for r in X0] and L.congr(M3, XA) == [[9 * v for v in r] for r in XB]
          and trans134.rank_mod(M3, 3) == 1)
    # the two closed middle ranges
    c1 = cover('1/63', 7)
    c2 = cover('1/252', 28)
    check('covers: ratio 3/2, contiguous, endpoints included (16 and 22 closed intervals)',
          len(c1) == 16 and len(c2) == 22 and c1[0][0] == F(1, 63) and c1[-1][1] == 7 and c2[0][0] == F(1, 252)
          and c2[-1][1] == 28 and all(c[i][1] == c[i + 1][0] for c in (c1, c2) for i in range(len(c) - 1)))
    r1, n1 = run('AB', 1, '1/63', 7)
    check('k=1 on [1/63, 7]: no transport (no placement of relative index one)', r1 == {}, '%d intervals %s' % (n1, r1))
    r2, n2 = run('AB', 2, '1/252', 28)
    check('k=2 on [1/252, 28]: no transport of any rank mod 2 (no placement of relative index two)', r2 == {},
          '%d intervals %s' % (n2, r2))
    # positive controls on the same covers
    a1, _ = run('AA', 1, '1/63', 7)
    check('control A vs A, k=1: exactly +-I on each of the 16 intervals', a1 == {'all|0': 32}, str(a1))
    a2, _ = run('AA', 2, '1/252', 28)
    check('control A vs A, k=2: exactly +-2I on each of the 22 intervals', a2 == {'all|0': 44}, str(a2))
    a3, _ = run('AB', 3, '1/63', 7)
    if DAMAGED:
        check('control A vs B, k=3 (skipped under --damaged)', True)
    else:
        check('control A vs B, k=3: +-M3 on every interval; rank-2 maps pinned only at u = 1/9, 1/3, 1, 3',
              a3 == {'all|1': 32, '1/9|2': 2, '1/3|2': 2, '1|2': 2, '3|2': 2}, str(a3))
    secs = round(time.time() - t0, 1)
    ok = all(r['pass'] for r in RESULTS)
    res = {'script': 'check_index_two.py', 'damaged_control': DAMAGED,
           'checks': len(RESULTS), 'failures': sum(not r['pass'] for r in RESULTS), 'all_pass': ok,
           'results': RESULTS}
    with open(OUT, 'w', newline='\n') as fh:
        json.dump(res, fh, indent=1)
        fh.write('\n')
    print('%s: %d checks, %d failures, %.1f s' % ('ALL PASS' if ok else 'FAILED', len(RESULTS),
                                                  res['failures'], secs))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())

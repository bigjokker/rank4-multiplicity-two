"""The example i = j = 1 of Section 1.2, checked from the two Gram matrices alone.

    python -I -B check_example.py            # a few seconds; standard library only; exit 0 iff all checks pass

Checks: determinant 25137 = 3^3 7^2 19 and level 1197 for both matrices; equal numbers of vectors of every norm
2n for n <= 340 (beyond the Sturm bound 320 for weight 2 and level 1197); the norm-12 and norm-20 vectors and their
inner products (2 in A, 4 in B, up to sign), which show that A and B are not isometric; an exhaustive search that
finds no integral isometry; and the index-three placement phi of Proposition 1.1(c)."""
import os
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'lib'))
import lat134 as L  # noqa: E402

A = [[14, 7, 0, 4], [7, 14, 0, 5], [0, 0, 126, 33], [4, 5, 33, 12]]
B = [[14, 7, 0, 4], [7, 14, 0, 5], [0, 0, 126, 75], [4, 5, 75, 48]]
OK = True


def check(name, cond, detail=''):
    global OK
    OK = OK and bool(cond)
    print('%-4s %s %s' % ('PASS' if cond else 'FAIL', name, detail), flush=True)


def shell(G, n):
    return sorted(tuple(v) for v in L.vectors(G, n).get(n, []))


def main():
    check('determinants', L.det(A) == L.det(B) == 25137 == 3 ** 3 * 7 ** 2 * 19, '%d %d' % (L.det(A), L.det(B)))
    check('levels', L.level(A) == L.level(B) == 1197 == 3 ** 2 * 7 * 19, '%d %d' % (L.level(A), L.level(B)))
    tA, tB = L.theta(A, 340), L.theta(B, 340)
    check('equal theta series through q^340 (norms <= 680)', tA == tB and len(tA) == 341,
          'first terms ' + ' + '.join('%dq^%d' % (c, n) for n, c in enumerate(tA[:19]) if c and n))
    a12, a20, b12, b20 = shell(A, 12), shell(A, 20), shell(B, 12), shell(B, 20)
    ipA = sorted({abs(L.inner(A, x, y)) for x in a12 for y in a20})
    ipB = sorted({abs(L.inner(B, x, y)) for x in b12 for y in b20})
    check('norm 12 and norm 20 vectors: two of each; |inner product| 2 in A and 4 in B',
          len(a12) == len(a20) == len(b12) == len(b20) == 2 and ipA == [2] and ipB == [4],
          'A: %s %s; B: %s %s' % (a12, a20, b12, b20))
    check('no integral isometry between A and B (exhaustive search)', not L.isometric(A, B))
    phi = [[F(3, 3), 0, 0, 0], [0, F(3, 3), 0, 0], [0, 0, F(3, 3), F(1, 3)], [0, 0, 0, F(3, 3)]]
    congr = [[sum(phi[k][i] * A[k][l] * phi[l][j] for k in range(4) for l in range(4)) for j in range(4)]
             for i in range(4)]
    check('phi^T A phi = B for phi = (1/3)[[3,0,0,0],[0,3,0,0],[0,0,3,1],[0,0,0,3]] (index-three placement)',
          congr == B)
    print('ALL PASS' if OK else 'FAILED')
    return 0 if OK else 1


if __name__ == '__main__':
    sys.exit(main())

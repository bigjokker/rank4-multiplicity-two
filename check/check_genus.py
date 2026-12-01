"""The genus of A(1,1): 90 classes, and A(1,1), B(1,1) are its only pair with equal theta series (Remark 2.1).

    python -I -B check_genus.py                     # about ten seconds on one core
    python -I -B check_genus.py --out RESULT.json   # write the result elsewhere
    python -I -B check_genus.py --damaged           # negative control: one class dropped; must FAIL (exit 1)

Input: inputs/GENUS.json, 90 even Gram matrices with their automorphism group orders.  The script checks that every
matrix is even with determinant 25137 and level 1197, that classes 0 and 1 are isometric to A(1,1) and B(1,1),
recomputes every automorphism group order, checks that the sum of 1/|Aut| equals 28, checks that the set is closed
under 2-neighbours (9 per class) and connected, and compares all theta series through q^336 (the Sturm bound for
weight 2 and level 1197 is 320).  The mass 28 of the genus is taken from the Smith-Minkowski-Siegel mass formula
(computed with SageMath, see the paper); with that value the sum of 1/|Aut| proves that the list is complete.

Standard library only.  Exit code 0 iff every check passes."""
import json
import os
import sys
import time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'lib'))
import lat134 as L  # noqa: E402
import gen134  # noqa: E402

OUT = sys.argv[sys.argv.index('--out') + 1] if '--out' in sys.argv else os.path.join(HERE, 'RESULT_genus.json')
DAMAGED = '--damaged' in sys.argv
RESULTS = []
A11 = [[14, 7, 0, 4], [7, 14, 0, 5], [0, 0, 126, 33], [4, 5, 33, 12]]
B11 = [[14, 7, 0, 4], [7, 14, 0, 5], [0, 0, 126, 75], [4, 5, 75, 48]]


def check(name, cond, detail=''):
    RESULTS.append({'check': name, 'pass': bool(cond), 'detail': detail})
    print('%-4s %s %s' % ('PASS' if cond else 'FAIL', name, detail), flush=True)


def main():
    t0 = time.time()
    g = json.load(open(os.path.join(HERE, 'inputs', 'GENUS.json'), encoding='utf-8'))
    classes = g['classes']
    if DAMAGED:
        classes = classes[:-1]
        print('NOTE --damaged: the last class is dropped (this run must FAIL)', flush=True)
    cls = [c['gram'] for c in classes]
    check('native Grams in the input equal A(1,1), B(1,1)', g['native_A'] == A11 and g['native_B'] == B11)
    check('90 Grams, all even, determinant 25137, level 1197', len(cls) == 90 and all(
        L.is_even(G) and L.det(G) == 25137 and L.level(G) == 1197 for G in cls), '%d Grams' % len(cls))
    check('class 0 is isometric to A(1,1), class 1 to B(1,1)', L.isometric(cls[0], A11) and L.isometric(cls[1], B11))
    auts = [len(L.maps(G, G)) for G in cls]
    check('automorphism group orders recomputed = recorded', auts == [c['aut'] for c in classes])
    mass = sum(F(1, a) for a in auts)
    check('sum of 1/|Aut| = 28 (the mass of the genus)', mass == 28, str(mass))
    inv = [gen134.invariant(G) for G in cls]
    closed, edges = True, set()
    for i, G in enumerate(cls):
        nb = gen134.neighbours(G, 2)
        if len(nb) != 9:
            closed = False
        for Gp, _v in nb:
            Gr, _ = L.lll(Gp)
            iv = gen134.invariant(Gr)
            hit = [j for j in range(len(cls)) if inv[j] == iv and L.maps(cls[j], Gr, first_only=True)]
            if len(hit) != 1:
                closed = False
            else:
                edges.add((i, hit[0]))
    comp, grow = {0}, True
    while grow:
        grow = False
        for a, b in edges:
            if (a in comp) != (b in comp):
                comp |= {a, b}
                grow = True
    check('closed under 2-neighbours (9 per class) and connected', closed and len(comp) == len(cls) == 90)
    th = [L.theta(G, 336, reduced=True) for G in cls]
    groups = {}
    for i, t in enumerate(th):
        groups.setdefault(tuple(t), []).append(i)
    rep = [v for v in groups.values() if len(v) > 1]
    check('89 distinct theta series through q^336; the only repeat is {A, B} = classes {0, 1}',
          len(groups) == 89 and rep == [[0, 1]], '%d series, repeats %s' % (len(groups), rep))
    ok = all(r['pass'] for r in RESULTS)
    res = {'script': 'check_genus.py', 'damaged_control': DAMAGED, 'checks': len(RESULTS),
           'failures': sum(not r['pass'] for r in RESULTS), 'all_pass': ok, 'results': RESULTS}
    with open(OUT, 'w', newline='\n') as fh:
        json.dump(res, fh, indent=1)
        fh.write('\n')
    print('%s: %d checks, %d failures, %.1f s' % ('ALL PASS' if ok else 'FAILED', len(RESULTS), res['failures'],
                                                  time.time() - t0))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())

"""Flip images (Paper 2, Section 4): explicit partial duals along each of the 67 flip chains used by route II.

New code (R141, regular L-Fable).  Route II reads the fibre at a flip image t* of each exceptional j; Corollary 3.5
(cor:fibre: D_p is a bijection Fib(L) -> Fib(D_p L)) and Theorem 4.1 (thm:F2: the action of D_p on the family) give
m(j) = m(t*).  The paper checks Theorem 4.1 on six base matrices and 556 transport cases (referee checks S2, S3); here
the actual chains are computed directly, without the formula:

  L_0 = A(1, j);  for each flip prime p (Appendix E):  L <- D_p L = L^# cap L[1/p] = L + m L^#,
  m = prime-to-p part of det L; then rescale to the primitive even integral Gram (multiplicity is scale invariant).

The result must be isometric, by an explicit integral certificate, to the primitive member Y(i*, j*) at t* = j*/i*,
with Y = A after an even number of flips at 3 and 19 and Y = B after an odd number, and must not be isometric to the
other member (exhaustive search).  Each step also checks [D_p L : L] = p^{v_p(det L)} and D_p L subset L^#.
"""
import argparse
import json
import sys
from fractions import Fraction
from math import gcd
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as cm  # noqa: E402
import route2  # noqa: E402  (Appendix E table parser)

LAT = "claude/r134/lead/eng/lat134.py"
FAM = "claude/r134/lead/out/FAM134.json"


def vp(n, p):
    n, k = abs(Fraction(n)), 0
    num, den = n.numerator, n.denominator
    while num % p == 0:
        num //= p
        k += 1
    while den % p == 0:
        den //= p
        k -= 1
    return k


def span_basis(gens, n):
    """A basis (rows) of the Z-span of integer row vectors gens of length n, by integer row reduction."""
    rows = [list(r) for r in gens if any(r)]
    basis = []
    for col in range(n):
        while sum(1 for r in rows if r[col] != 0) > 1:
            rows.sort(key=lambda r: (r[col] == 0, abs(r[col])))
            piv = rows[0]
            for r in rows[1:]:
                if r[col]:
                    q = r[col] // piv[col]
                    for k in range(n):
                        r[k] -= q * piv[k]
            rows = [r for r in rows if any(r)]
        piv = next((r for r in rows if r[col] != 0), None)
        if piv is not None:
            basis.append(piv)
            rows.remove(piv)
    cm.require(not rows and len(basis) == n, "span_basis: not of full rank n")
    return basis


def partial_dual(G, p):
    """Gram of D_p L for the integral lattice with Gram G (basis columns of the returned B in L-coordinates)."""
    n = len(G)
    d = cm.det(G)
    cm.require(d > 0 and d.denominator == 1, "partial_dual needs a positive definite integral Gram")
    v = vp(d, p)
    m = int(d) // p ** v
    Gi = cm.inverse(G)
    gens = [[Fraction(int(i == k)) for k in range(n)] for i in range(n)]           # L
    gens += [[m * Gi[k][i] for k in range(n)] for i in range(n)]                     # m L^#  (columns of m G^-1)
    D = 1
    for r in gens:
        for x in r:
            D = D * x.denominator // gcd(D, x.denominator)
    cm.require(D == p ** vp(D, p), "denominators of m G^-1 are not powers of p")
    rows = span_basis([[int(x * D) for x in r] for r in gens], n)
    B = cm.transpose([[Fraction(x, D) for x in r] for r in rows])                  # basis columns
    H = cm.congr(B, G)
    index = 1 / abs(cm.det(B))
    ok = (index == p ** v and cm.is_int_matrix(cm.matmul(G, B)))                    # [D_pL : L] = p^v, D_pL in L^#
    return H, ok, v


def primitive_even(H):
    """The positive multiple of the rational Gram H that is integral, even and primitive among even multiples."""
    den = 1
    for r in H:
        for x in r:
            den = den * Fraction(x).denominator // gcd(den, Fraction(x).denominator)
    M = [[int(Fraction(x) * den) for x in r] for r in H]
    g = 0
    for r in M:
        for x in r:
            g = gcd(g, x)
    M = [[x // g for x in r] for r in M]
    if any(M[k][k] % 2 for k in range(len(M))):
        M = [[2 * x for x in r] for r in M]
    return M


def run(outdir, control=None):
    timer = cm.Timer()
    lat = cm.load_original(LAT, "lat134_flips")
    fam = json.loads((cm.ORIG / FAM).read_bytes())
    table = route2.appendix_table()
    E = cm.exceptional_set()
    cm.require(sorted(table) == E, "Appendix E table does not list exactly the 67 integers")
    rows, failures = [], []
    for j in E:
        flips, t = table[j]
        G = [[a + j * b for a, b in zip(r0, r1)] for r0, r1 in zip(fam["A0"], fam["A1"])]
        steps = []
        for p in flips:
            H, ok, v = partial_dual(G, p)
            G = primitive_even(H)
            steps.append(dict(p=p, v_p_det=v, index_and_dual_ok=ok, gram=G))
        exch = sum(1 for p in flips if p in (3, 19)) % 2
        if control == "wrong-member":
            exch = 1 - exch
        Y, Yo = ("B", "A") if exch else ("A", "B")
        i_s, j_s = t.denominator, t.numerator
        target = [[i_s * a + j_s * b for a, b in zip(r0, r1)] for r0, r1 in zip(fam[Y + "0"], fam[Y + "1"])]
        other = [[i_s * a + j_s * b for a, b in zip(r0, r1)] for r0, r1 in zip(fam[Yo + "0"], fam[Yo + "1"])]
        C = cm.certificate(lat, G, target)          # C^T G C = target
        not_other = not lat.isometric(G, other)
        checks = dict(steps_ok=all(s["index_and_dual_ok"] for s in steps),
                      isometric_to_expected_member=C is not None, not_isometric_to_other_member=not_other,
                      target_primitive=primitive_even(target) == target)
        ok = all(checks.values())
        if not ok:
            failures.append(dict(j=j, checks=checks))
        rows.append(dict(j=j, flips=flips, t=str(t), member=Y, steps=steps, final_gram=G, member_gram=target,
                         C=C, checks=checks, ok=ok))
        print("flips j=%-4d flips=%-7s t*=%-7s member=%s ok=%s" % (j, ",".join(map(str, flips)) or "-", t, Y, ok),
              flush=True)
    result = dict(check="flip chains of the 67 exceptional integers (explicit partial duals)", control=control,
                  rows=rows, all_ok=not failures and len(rows) == 67, failures=failures,
                  members_at_t_star={k: sum(1 for r in rows if r["member"] == k) for k in "AB"})
    stats = dict(check="flips", seconds=timer.seconds(), peak_memory_bytes=cm.peak_memory_bytes(),
                 environment=cm.environment())
    if outdir is not None:
        cm.write_out(outdir, "FLIPS.json", result)
        cm.write_out(outdir, "FLIPS_RUNTIME.json", stats)
    print("flips: %d chains, all ok %s, failures %d, %.1f s" % (len(rows), result["all_ok"], len(failures),
                                                              stats["seconds"]), flush=True)
    return result


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(cm.PKG / "out"))
    ap.add_argument("--control", choices=["wrong-member"])
    ap.add_argument("--skip-manifest", action="store_true", help="only for the damaged-input control")
    a = ap.parse_args(argv)
    if not a.skip_manifest:
        cm.verify_manifest()
    res = run(Path(a.out), a.control)
    return 0 if res["all_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())

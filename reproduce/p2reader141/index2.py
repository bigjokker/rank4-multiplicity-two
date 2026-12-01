"""Positive control for the index-two step of both readers (Paper 2, completeness proposition, rank three -> four).

New code (R141, regular L-Fable).  At the 67 exceptional integers neither reader ever meets a rank-four Gram of
determinant 4d (counters in ROUTE1.json / ROUTE2.json).  The step is nevertheless redundant, not untested:

  Lemma (index two is never needed).  In the one-step lemma at r = 3, index m = 2 forces equality in
  Q[z'] <= (3/4 + 1/4) Q[y], where z' is the nearest-plane reduction of a generator z of the saturation.  Since
  z' lies in Lambda minus L and y is shortest there, Q[z'] = Q[y]; so z' is itself a shortest vector of Lambda
  minus L, and L + Z z' is saturated.  Hence every lattice is reached along a greedy path with m = 1 at every step.

This file checks the code of the index-two step on inputs where it is used:
  (a) route I, Astra's sat2 (orig/bot_work/round136/astra/lead/inverse.py): for native forms N and the D4-type form
      G4, every one of the 15 index-two sublattices S of N (kernels of x -> c.x mod 2) is given to sat2 in a basis
      obtained by integer row reduction; one output must be isometric to N (explicit certificate) and every output
      must be an even overlattice of determinant det(S)/4;
  (b) route II, L-Opus's reader136r.read with its family constants replaced by G4 = Gram of 2Z^4 + Z(1,1,1,1)
      (similar to D4) and zero second forms: the reader must take the index-two branch (stats rank4_index2 > 0) and
      return the class of G4 with nothing unresolved; with the branch disabled it must still return the class (the
      lemma above, seen on an example where m = 2 occurs: e1, e2, e3, 2e4 orthogonal of norm 4).
"""
import argparse
import itertools
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as cm  # noqa: E402
import flips  # noqa: E402  (span_basis)

INVERSE = "bot_work/round136/astra/lead/inverse.py"
READER = "opus/r136/review/code/reader136r.py"
SHELL = "bot_work/round137/astra/exact_shell.py"
LAT = "claude/r134/lead/eng/lat134.py"
FAM = "claude/r134/lead/out/FAM134.json"
G4 = [[4, 0, 0, 2], [0, 4, 0, 2], [0, 0, 4, 2], [2, 2, 2, 4]]
ZERO = [[0] * 4 for _ in range(4)]


def index_two_sublattices(N):
    """The 15 sublattices {x : c.x = 0 mod 2} of Z^4 (Gram N), each as (c, basis columns U, Gram U^T N U)."""
    out = []
    for c in itertools.product(range(2), repeat=4):
        if not any(c):
            continue
        gens = [[2 * int(i == k) for k in range(4)] for i in range(4)]
        gens += [[int(i == k) + (int(a == k) if (c[i] and c[a] and a != i) else 0) for k in range(4)]
                 for i in range(4) for a in range(4) if c[i] and c[a] and a != i]
        gens += [[int(i == k) for k in range(4)] for i in range(4) if not c[i]]
        rows = flips.span_basis(gens, 4)
        U = cm.transpose(rows)
        cm.require(all(sum(ci * x for ci, x in zip(c, r)) % 2 == 0 for r in rows), "basis outside the sublattice")
        cm.require(abs(cm.det(U)) == 2, "not of index two")
        out.append((list(c), U, cm.congr(U, N)))
    return out


def part_a(inv, lat, forms):
    res = []
    for name, N in forms:
        d = cm.det(N)
        for c, U, S in index_two_sublattices(N):
            outs = list(inv.sat2(S))
            dets_ok = all(cm.det(g) == d and all(g[k][k] % 2 == 0 for k in range(4)) for g in outs)
            hit = None
            for g in outs:
                C = cm.certificate(lat, N, g)
                if C is not None:
                    hit = dict(gram=g, C=C)
                    break
            res.append(dict(form=name, c=c, outputs=len(outs), all_outputs_even_det_d=dets_ok,
                            recovers_N=hit is not None, ok=dets_ok and hit is not None))
    return res


def part_b(ind, shell):
    ind.short = shell.short
    saved = (ind.A0, ind.A1, ind.B0, ind.B1, ind.XU, ind.product)
    out = {}
    try:
        ind.A0, ind.B0, ind.A1, ind.B1 = G4, G4, ZERO, ZERO
        ind.XU = 120
        row = ind.read("1")
        out["with_index_two"] = dict(classes=row["classes"], stats=row["stats"], unresolved=len(row["unresolved"]))
        ind.product = lambda *a, **k: iter(())          # disable the index-two branch
        row2 = ind.read("1")
        out["index_two_disabled"] = dict(classes=row2["classes"], stats=row2["stats"],
                                         unresolved=len(row2["unresolved"]))
    finally:
        ind.A0, ind.A1, ind.B0, ind.B1, ind.XU, ind.product = saved
    w, n = out["with_index_two"], out["index_two_disabled"]
    out["ok"] = (w["stats"].get("rank4_index2", 0) > 0 and w["classes"] == ["A"] and w["unresolved"] == 0
                 and n["classes"] == ["A"] and n["unresolved"] == 0 and not n["stats"].get("rank4_index2", 0))
    return out


def run(outdir):
    timer = cm.Timer()
    cm.install_sympy_standin()
    inv = cm.load_original(INVERSE, "astra_inverse136_idx2")
    ind = cm.load_original(READER, "reader136r_idx2")
    shell = cm.load_original(SHELL, "exact_shell_idx2")
    lat = cm.load_original(LAT, "lat134_idx2")
    fam = json.loads((cm.ORIG / FAM).read_bytes())
    forms = [("G4", G4)]
    for j in (1, 2, 3, 147):
        for Y in "AB":
            forms.append(("%s(1,%d)" % (Y, j), lat.lll([[a + j * b for a, b in zip(r0, r1)]
                                                        for r0, r1 in zip(fam[Y + "0"], fam[Y + "1"])])[0]))
    a = part_a(inv, lat, forms)
    b = part_b(ind, shell)
    ok = all(r["ok"] for r in a) and len(a) == 15 * len(forms) and b["ok"]
    result = dict(check="index-two step: positive control", sat2_cases=a, reader136r_on_G4=b, all_ok=ok,
                  lemma="at r = 3, m = 2 forces Q[z'] = Q[y]; z' is a shortest choice with m = 1")
    stats = dict(check="index2", seconds=timer.seconds(), peak_memory_bytes=cm.peak_memory_bytes(),
                 environment=cm.environment())
    if outdir is not None:
        cm.write_out(outdir, "INDEX2.json", result)
        cm.write_out(outdir, "INDEX2_RUNTIME.json", stats)
    print("index2: sat2 cases %d (all ok %s); reader136r on G4: index-two lattices %s, classes %s; disabled: %s; "
          "all ok %s, %.1f s" % (len(a), all(r["ok"] for r in a), b["with_index_two"]["stats"].get("rank4_index2"),
                                 b["with_index_two"]["classes"], b["index_two_disabled"]["classes"], ok,
                                 stats["seconds"]), flush=True)
    return result


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(cm.PKG / "out"))
    ap.add_argument("--skip-manifest", action="store_true")
    a = ap.parse_args(argv)
    if not a.skip_manifest:
        cm.verify_manifest()
    res = run(Path(a.out))
    return 0 if res["all_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())

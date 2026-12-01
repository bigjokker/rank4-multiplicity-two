"""Irrational ratios (Paper 2, Section 7, Theorem 7.1): the two ten-vector systems and their determinants.

Original: Astra's Round-136 orig/bot_work/round136/astra/lead/irrational.py, record inputs/IRRATIONAL.json.  The
original uses SymPy (Matrix.rank, inv, det); this file re-implements those three steps with exact Fractions and runs
the same selection rule with the literal lat134 helpers (lll, congr, vectors, inner), so the shells are visited in
the same order and the same ten vectors are chosen.

For each member Y in {A, B} at t = 1 (native Gram X0 + X_Y, second form X_Y):
  1. G, T = lll(X0 + X_Y), part = T^T X_Y T; compare G, T, part with the record (the two native bases);
  2. walk the shells of G up to norm 200 in increasing norm; keep a shell only if X_Y-value b is the same for all its
     vectors; add a vector if its coefficient row (x_i x_j, doubled off the diagonal) raises the rank; stop at ten;
     compare the ten (norm, b, x, row, shell size) with the record (the actual rows);
  3. the 10 x 10 matrix M of the rows: exact determinant (record: 64), and the unique solution of M v = b equals the
     upper triangle of part (the native second form);
  4. independently of lat134, enumerate every vector on each pivot shell in the native coordinates with Astra's exact
     ellipsoid walk (orig/bot_work/round137/astra/exact_shell.py) and check that X_Y takes one value b there, the same
     b on both members, with equal shell sizes;
  5. the hypotheses of Section 7: X0, X_A, X_B are even integral and positive semidefinite (all principal minors).
Sharpness (reported, not required): the rank of all singleton-shell rows below each pivot norm.
"""
import argparse
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as cm  # noqa: E402

LAT = "claude/r134/lead/eng/lat134.py"
SHELL = "bot_work/round137/astra/exact_shell.py"
FAM = "claude/r134/lead/out/FAM134.json"
RECORD = "IRRATIONAL.json"


def coeff(x):
    """irrational.py's coefficient row: x^T V x = row . (V_ij, i <= j)."""
    return [x[i] * x[j] * (1 if i == j else 2) for i in range(4) for j in range(i, 4)]


def solve(m, b):
    """Unique solution of the square system m v = b (exact), or None if singular."""
    n = len(m)
    a = [[Fraction(x) for x in r] + [Fraction(y)] for r, y in zip(m, b)]
    for c in range(n):
        p = next((r for r in range(c, n) if a[r][c] != 0), None)
        if p is None:
            return None
        a[c], a[p] = a[p], a[c]
        for r in range(n):
            if r != c and a[r][c] != 0:
                f = a[r][c] / a[c][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [a[i][n] / a[i][i] for i in range(n)]


def psd_even(m):
    n = len(m)
    minors = [cm.det([[m[i][j] for j in s] for i in s]) for k in range(1, n + 1)
              for s in itertools.combinations(range(n), k)]
    return (min(minors) >= 0 and all(m[i][i] % 2 == 0 for i in range(n))
            and all(m[i][j] == m[j][i] and isinstance(m[i][j], int) for i in range(n) for j in range(n)))


def run(outdir, control=None):
    timer = cm.Timer()
    lat = cm.load_original(LAT, "lat134_tenvec")
    shell = cm.load_original(SHELL, "exact_shell_tenvec")
    fam = json.loads((cm.ORIG / FAM).read_bytes())
    rec = json.loads((cm.INPUTS / RECORD).read_text(encoding="utf-8"))
    if control == "damaged-b":          # damage one recorded right-hand side (norm-30 pivot of member A)
        piv = next(p for p in rec["A"]["pivots"] if p["n"] == 30)
        piv["b"] += 2
    failures, members = [], {}
    X0 = fam["A0"]
    cm.require(fam["B0"] == X0, "the two members must share X0")
    hyp = dict(X0=psd_even(X0), XA=psd_even(fam["A1"]), XB=psd_even(fam["B1"]),
               native_A_is_X0_plus_XA=fam["A"] == [[a + b for a, b in zip(r, s)] for r, s in zip(X0, fam["A1"])],
               native_B_is_X0_plus_XB=fam["B"] == [[a + b for a, b in zip(r, s)] for r, s in zip(X0, fam["B1"])])
    if not all(hyp.values()):
        failures.append(dict(error="hypotheses of Section 7", checks=hyp))
    shells = {}
    for s in "AB":
        native, second = fam[s], fam[s + "1"]
        G, T = lat.lll(native)
        part = lat.congr(T, second)
        points = lat.vectors(G, 200)
        chosen = []
        for n, vs in sorted(points.items()):
            bset = {lat.inner(part, x, x) for x in vs}
            if len(bset) != 1:
                continue
            for x in vs:
                row = coeff(x)
                if cm.rank([c["row"] for c in chosen] + [row]) > len(chosen):
                    chosen.append(dict(n=n, b=next(iter(bset)), x=list(x), row=row, count=len(vs)))
            if len(chosen) == 10:
                break
        M = [c["row"] for c in chosen]
        d = cm.det(M)
        r = rec[s]
        rhs = [c["b"] for c in r["pivots"]]           # the record's right-hand sides (damaged under the control)
        v = solve([c["row"] for c in r["pivots"]], rhs)
        upper = [part[i][j] for i in range(4) for j in range(i, 4)]
        # sharpness: rank of all singleton-shell rows below each pivot norm
        sing = [(n, coeff(x)) for n, vs in sorted(points.items()) if n <= 32
                and len({lat.inner(part, y, y) for y in vs}) == 1 for x in vs]
        rank_through = {n: cm.rank([row for m, row in sing if m <= n]) for n in sorted({c["n"] for c in chosen})}
        # The same system in native coordinates (request of L-Claude, R141): v = T x, so (X0 + X_Y)[v] = n and
        # X_Y[v] = b; rows are the coefficients of V11, V12, V13, V14, V22, ..., V44 in V[v].
        native_vectors = []
        for c in r["pivots"]:
            vv = [sum(T[a][k] * c["x"][k] for k in range(4)) for a in range(4)]
            native_vectors.append(dict(n=c["n"], b=c["b"], v=vv, row=coeff(vv),
                                       native_norm=lat.inner(native, vv, vv), second_form=lat.inner(second, vv, vv)))
        Mn = [e["row"] for e in native_vectors]
        dn = cm.det(Mn)
        vn = solve(Mn, [e["b"] for e in native_vectors])
        upper_native = [second[i][j] for i in range(4) for j in range(i, 4)]
        checks = dict(
            T_unimodular=abs(cm.det(T)) == 1,
            G_equals_T_native_T=lat.congr(T, native) == G,
            bases_equal_record=(G == r["G"] and T == r["T"] and part == r["part"]),
            rows_equal_record=json.loads(json.dumps(chosen)) == r["pivots"],
            ten_vectors=len(chosen) == 10,
            det_equals_record=d == r["det"] and d != 0,
            unique_solution_is_native_second_form=v is not None and v == upper,
            native_vectors_on_their_shells=all(e["native_norm"] == e["n"] and e["second_form"] == e["b"]
                                               for e in native_vectors),
            native_system_det_pm64=abs(dn) == 64,
            native_unique_solution_is_X_Y=vn is not None and vn == upper_native,
        )
        members[s] = dict(G=G, T=T, part=part, pivots=chosen, det=int(d), rank_by_pivot_norm=rank_through,
                          native_vectors=native_vectors, native_system_det=int(dn), checks=checks)
        if not all(checks.values()):
            failures.append(dict(member=s, error="ten-vector checks", checks=checks))
        # step 4: every vector of each pivot shell, in native coordinates, by exact_shell.short
        allv = shell.short(native, 32)
        by_n = {}
        for x, n in allv:
            by_n.setdefault(n, []).append(x)
        shells[s] = {n: dict(size=len(by_n.get(n, [])),
                             b=sorted({sum(second[i][k] * x[i] * x[k] for i in range(4) for k in range(4))
                                       for x in by_n.get(n, [])}))
                     for n in sorted({c["n"] for c in chosen})}
    shell_ok = (shells["A"] == shells["B"]
                and all(len(v["b"]) == 1 for s in "AB" for v in shells[s].values())
                and all(shells[s][c["n"]]["b"] == [c["b"]] and shells[s][c["n"]]["size"] == c["count"]
                        for s in "AB" for c in members[s]["pivots"]))
    if not shell_ok:
        failures.append(dict(error="pivot shells: X_Y not constant, or members differ", shells=shells))
    result = dict(check="irrational ratios: ten-vector systems", control=control, hypotheses=hyp,
                  members=members, native_pivot_shells={s: {str(n): v for n, v in shells[s].items()} for s in "AB"},
                  pivot_shells_singleton_and_equal_on_both_members=shell_ok,
                  determinants={s: members[s]["det"] for s in "AB"}, all_ok=not failures, failures=failures)
    stats = dict(check="tenvec", seconds=timer.seconds(), peak_memory_bytes=cm.peak_memory_bytes(),
                 environment=cm.environment())
    if outdir is not None:
        cm.write_out(outdir, "TENVEC.json", result)
        cm.write_out(outdir, "TENVEC_RUNTIME.json", stats)
    print("tenvec: det A %s, det B %s, shells singleton+equal %s, all ok %s, %.1f s" % (
        members["A"]["det"], members["B"]["det"], shell_ok, result["all_ok"], stats["seconds"]), flush=True)
    return result


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(cm.PKG / "out"))
    ap.add_argument("--control", choices=["damaged-b"])
    ap.add_argument("--skip-manifest", action="store_true", help="only for the damaged-input control")
    a = ap.parse_args(argv)
    if not a.skip_manifest:
        cm.verify_manifest()
    res = run(Path(a.out), a.control)
    return 0 if res["all_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())

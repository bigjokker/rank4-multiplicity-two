"""Route I (Paper 2, Section 6, program I): direct scalar reading at the 67 exceptional integers.

Decision code: Astra's Round-136 scalar inverse reader orig/bot_work/round136/astra/lead/inverse.py (function run),
with L-Claude's Round-134 exact lattice helpers orig/claude/r134/lead/eng/lat134.py and the family data
orig/claude/r134/lead/out/FAM134.json, all literal copies, executed unchanged.  The driver logic follows Fable522's
Round-137 orig/fable522/r137/r137_point.py, which ran inverse.run(1, j) for each j and recorded
dict(i, j, cut, branches, counts, unresolved, seconds); the record is inputs/R137_POINT_E.json.

This driver (new code) adds: the exceptional set from its definition, an exact comparison of every regenerated row
with the record (all fields except seconds), explicit integral isometry certificates C (C^T native C = found) for
every Gram matrix that the reader classified as A or B, and an exhaustive non-isometry test of the two native
members at each j.
"""
import argparse
import itertools
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as cm  # noqa: E402

INVERSE = "bot_work/round136/astra/lead/inverse.py"
LAT = "claude/r134/lead/eng/lat134.py"
FAM = "claude/r134/lead/out/FAM134.json"
RECORD = "R137_POINT_E.json"


def drop_negative_last(*args, **kw):
    """Control 'missing-branch': a defective itertools.product for inverse.py that drops every inner-product tuple
    whose last entry is negative (the theta and saturation loops, which pass ranges, are left intact)."""
    if kw or not args or not all(isinstance(a, list) for a in args):
        return itertools.product(*args, **kw)
    return (p for p in itertools.product(*args) if p[-1] >= 0)


def run(outdir, js=None, control=None):
    timer = cm.Timer()
    cm.install_sympy_standin()
    imported, used = cm.sympy_names_reached(cm.ORIG / INVERSE)
    cm.require(imported == {"sp": ""} and used == [],
               "inverse.py: expected only an unused `import sympy as sp`, found %s / used %s" % (imported, used))
    inv = cm.load_original(INVERSE, "astra_inverse136")
    L = inv.L
    cm.require(Path(L.__file__).resolve() == (cm.ORIG / LAT).resolve(), "lat134 was not loaded from orig/")
    cm.require(inv.ROOT.resolve() == cm.ORIG.resolve(), "inverse.py ROOT is not orig/")
    if control == "missing-branch":
        inv.product = drop_negative_last
    # Count the index-two step: inverse.py calls sat2(G1) only for a rank-four bordered Gram of determinant 4d.
    sat2_orig, idx2 = inv.sat2, {"bordered_det_4d": 0, "even_overlattices": 0}

    def counting_sat2(g):
        idx2["bordered_det_4d"] += 1
        for G in sat2_orig(g):
            idx2["even_overlattices"] += 1
            yield G

    inv.sat2 = counting_sat2

    fam = json.loads((cm.ORIG / FAM).read_bytes())
    record = json.loads((cm.INPUTS / RECORD).read_text(encoding="utf-8"))
    rec_by_j = {(r["i"], r["j"]): r for r in record}
    E = cm.exceptional_set()
    cm.require(sorted(j for (i, j) in rec_by_j if i == 1) == E and len(record) == 67,
               "record R137_POINT_E.json does not cover exactly the 67 exceptional integers at i = 1")
    if js is not None:
        E = [j for j in E if j in js]

    orig_iso = L.isometric
    calls = []

    def recording_isometric(g, h):
        r = orig_iso(g, h)
        calls.append((g, h, r))
        return r

    L.isometric = recording_isometric
    rows, failures = [], []
    for j in E:
        i = 1
        calls.clear()
        idx2.update(bordered_det_4d=0, even_overlattices=0)
        t = cm.Timer()
        try:
            r = inv.run(i, j)
        except Exception as exc:   # the reader raises when a native class is missing or a cutoff is exhausted
            failures.append(dict(j=j, error="%s: %s" % (type(exc).__name__, exc)))
            continue
        rec = dict(i=r["i"], j=r["j"], cut=r["cut"], branches=r["branches"], counts=dict(r["counts"]),
                   unresolved=r["unresolved"])
        want = {k: v for k, v in rec_by_j[(i, j)].items() if k != "seconds"}
        same = json.loads(json.dumps(rec)) == want
        # native forms exactly as inverse.run builds them
        A = L.lll([[i * x + j * y for x, y in zip(a, b)] for a, b in zip(fam["A0"], fam["A1"])])[0]
        B = L.lll([[i * x + j * y for x, y in zip(a, b)] for a, b in zip(fam["B0"], fam["B1"])])[0]
        certs = {"A": [], "B": []}
        for g, h, ok in calls:
            if not ok:
                continue
            cls = "A" if h == A else ("B" if h == B else None)
            cm.require(cls is not None, "j=%d: isometry call against a non-native form" % j)
            c = cm.certificate(L, h, g)
            cm.require(c is not None, "j=%d: reader said isometric but no certificate exists" % j)
            certs[cls].append(dict(gram=g, C=c))
        n_cls = {k: len(v) for k, v in certs.items()}
        distinct = not orig_iso(A, B)
        row = dict(j=j, i=i, cut=rec["cut"], branches=rec["branches"], counts=rec["counts"],
                   unresolved=len(rec["unresolved"]), classes_found=sorted(k for k, v in n_cls.items() if v),
                   certified=n_cls, native_A_not_isometric_to_B=distinct, equals_record=same,
                   index_two_step=dict(idx2),
                   native_A=A, native_B=B, certificates=certs, seconds=t.seconds())
        ok = (same and row["classes_found"] == ["A", "B"] and row["unresolved"] == 0 and distinct
              and n_cls == {k: rec["counts"].get(k, 0) for k in "AB"} and set(rec["counts"]) == {"A", "B"})
        row["ok"] = ok
        if not ok:
            failures.append(dict(j=j, error="row check failed", equals_record=same, classes=row["classes_found"]))
        rows.append(row)
        print("route1 j=%-4d cut=%-5d A=%d B=%d unresolved=%d record=%s ok=%s %.1fs" % (
            j, rec["cut"], n_cls["A"], n_cls["B"], row["unresolved"], same, ok, row["seconds"]), flush=True)
    L.isometric = orig_iso

    complete = js is None
    result = dict(
        route="I", program="Astra R136 inverse.py run(1, j), unchanged (driver after Fable522 r137_point.py)",
        exceptional_integers=len(cm.exceptional_set()), integers_run=len(rows) + len([f for f in failures
                                                                                    if "row" not in f["error"]]),
        complete_run=complete, control=control,
        all_rows_equal_record=all(r["equals_record"] for r in rows) and len(rows) == len(E),
        all_ok=not failures and len(rows) == len(E),
        unresolved_total=sum(r["unresolved"] for r in rows), failures=failures,
        index_two_step_total={k: sum(r["index_two_step"][k] for r in rows) for k in ("bordered_det_4d", "even_overlattices")},
        rows=[{k: v for k, v in r.items() if k != "seconds"} for r in rows])
    stats = dict(route="I", seconds=timer.seconds(), per_j_seconds={r["j"]: r["seconds"] for r in rows},
                 peak_memory_bytes=cm.peak_memory_bytes(), environment=cm.environment())
    if outdir is not None:
        cm.write_out(outdir, "ROUTE1.json", result)
        cm.write_out(outdir, "ROUTE1_RUNTIME.json", stats)
    print("route1: rows %d, all equal to record %s, all ok %s, failures %d, %.1f s" % (
        len(rows), result["all_rows_equal_record"], result["all_ok"], len(failures), stats["seconds"]), flush=True)
    return result


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(cm.PKG / "out"))
    ap.add_argument("--j", type=int, nargs="*", help="restrict to these exceptional integers (diagnostic)")
    ap.add_argument("--control", choices=["missing-branch"])
    ap.add_argument("--skip-manifest", action="store_true", help="only for the damaged-input control")
    a = ap.parse_args(argv)
    if not a.skip_manifest:
        cm.verify_manifest()
    res = run(Path(a.out), a.j, a.control)
    return 0 if res["all_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())

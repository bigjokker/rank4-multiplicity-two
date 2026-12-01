"""Route II (Paper 2, Section 6, program II): independent branching reader at a flip image of each exceptional j.

Decision code, literal copies executed unchanged:
  orig/bot_work/round137/astra/finite.py, function exceptions() (Astra, Round 137): chooses for each j in E the flip
      image t* in [1/456, 8] (least max(t, 1/t) over subsets of the flip primes), sets the theta bound and calls
  orig/opus/r136/review/code/reader136r.py, function read() (L-Opus, Round 136; standard library), with its
      floating enumerator replaced by
  orig/bot_work/round137/astra/exact_shell.py, function short() (Astra, Round 137; exact integer ellipsoid walk).
finite.py imports `from sympy import Matrix, factorint`; an AST check shows that exceptions() reaches only factorint,
which the stand-in supplies by exact trial division (Matrix raises if touched).  The record is inputs/EXCEPTIONS.json.

This driver (new code) adds: the exceptional set from its definition, an exact comparison of every regenerated row
with the record, a comparison of (j, flips, t*) with the paper's Appendix E table, a check of each read row
(both classes, no unresolved Gram, no exhausted cutoff, no late theta difference), explicit integral isometry
certificates for every Gram that the reader classified A or B, and an exhaustive non-isometry test of the two
native members at each t*.
"""
import argparse
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as cm  # noqa: E402

FINITE = "bot_work/round137/astra/finite.py"
READER = "opus/r136/review/code/reader136r.py"
SHELL = "bot_work/round137/astra/exact_shell.py"
LAT = "claude/r134/lead/eng/lat134.py"
RECORD = "EXCEPTIONS.json"
TABLE = "paper2_appendixE_exceptions.tex"


def appendix_table():
    """(j, flips, t*) triples from the paper's Appendix E table (inputs/paper2_appendixE_exceptions.tex)."""
    text = (cm.INPUTS / TABLE).read_text(encoding="utf-8")
    out = {}
    for line in text.splitlines():
        if "&" not in line or line.lstrip().startswith("$j$"):
            continue
        cells = [c.strip() for c in line.replace("\\\\", "").split("&")]
        for k in range(0, len(cells) - 2, 3):
            j, fl, t = cells[k:k + 3]
            if not j:
                continue
            m = re.fullmatch(r"\$(\d+)(?:/(\d+))?\$", t)
            cm.require(m is not None, "cannot parse t* cell %r" % t)
            tv = Fraction(int(m.group(1)), int(m.group(2) or 1))
            flips = [] if fl in ("--", "") else [int(x) for x in fl.split(",")]
            out[int(j)] = (flips, tv)
    return out


def run(outdir, js=None, control=None):
    timer = cm.Timer()
    cm.install_sympy_standin()
    imported, used = cm.sympy_names_reached(cm.ORIG / FINITE, functions=["exceptions"])
    cm.require(imported == {"Matrix": "Matrix", "factorint": "factorint"} and used == ["factorint"],
               "finite.py: unexpected sympy use %s / %s" % (imported, used))
    fin = cm.load_original(FINITE, "astra_finite137")
    ind = fin.independent
    cm.require(Path(ind.__file__).resolve() == (cm.ORIG / READER).resolve(), "reader136r not loaded from orig/")
    cm.require(Path(fin.short.__code__.co_filename).resolve() == (cm.ORIG / SHELL).resolve(),
               "exact_shell not loaded from orig/")
    lat = cm.load_original(LAT, "lat134_certificates")
    if control == "missing-branch":
        orig_rec_range = range

        class Truncated:     # defective inner-product range: drops the most negative value -(Q[v]/2)
            def __call__(self, *a):
                if len(a) == 2 and isinstance(a[0], int) and isinstance(a[1], int) and a[0] < 0 and a[1] == 1 - a[0]:
                    return orig_rec_range(a[0] + 1, a[1])
                return orig_rec_range(*a)
        ind.range = Truncated()

    record = json.loads((cm.INPUTS / RECORD).read_text(encoding="utf-8"))
    rec_by_j = {r["j"]: r for r in record}
    E = cm.exceptional_set()
    cm.require(sorted(rec_by_j) == E and len(record) == 67, "record EXCEPTIONS.json does not cover the 67 integers")
    table = appendix_table()
    cm.require(sorted(table) == E, "Appendix E table does not list exactly the 67 integers")
    selected = set(E if js is None else [j for j in E if j in js])

    # Wrap read() and isometric() of reader136r to see each decision (the decisions themselves are unchanged).
    orig_read, orig_iso = ind.read, ind.isometric
    per_t, calls = {}, []

    def recording_isometric(G, H):
        r = orig_iso(G, H)
        calls.append((G, H, r))
        return r

    def recording_read(t):
        tv = Fraction(t)
        if js is not None and tv not in {table[j][1] for j in selected}:
            return dict(t=str(tv), classes=["A", "B"], ok=True, stats={}, unresolved=[], skipped=True)
        calls.clear()
        idx2["det_4d"] = 0
        tm = cm.Timer()
        row = orig_read(t)
        per_t[tv] = dict(row=row, calls=list(calls), seconds=tm.seconds(), det_4d=idx2["det_4d"])
        print("route2 t*=%-7s classes=%s unresolved=%d %.1fs" % (row["t"], row["classes"], len(row["unresolved"]),
                                                                per_t[tv]["seconds"]), flush=True)
        return row

    # Count the index-two step: reader136r calls product(range(2), repeat=4) only inside finish() for a rank-four
    # Gram of determinant 4 det T.
    orig_product, idx2 = ind.product, {"det_4d": 0}

    def counting_product(*a, **k):
        idx2["det_4d"] += 1
        return orig_product(*a, **k)

    ind.product = counting_product
    ind.read, ind.isometric = recording_read, recording_isometric
    failures = []
    try:
        results = fin.exceptions()     # Astra's literal loop with its own assertions
    except AssertionError as exc:
        results = None
        failures.append(dict(error="finite.exceptions() assertion: %s" % (str(exc)[:500],)))
    ind.read, ind.isometric, ind.product = orig_read, orig_iso, orig_product

    rows = []
    for j in sorted(selected):
        flips_t, t_t = table[j]
        rec = rec_by_j[j]
        got = next((r for r in results or [] if r["j"] == j), None)
        tv = t_t
        info = per_t.get(tv)
        if got is None or info is None:
            failures.append(dict(j=j, error="no regenerated reading"))
            continue
        row = info["row"]
        same = json.loads(json.dumps(got)) == rec
        num, den = tv.numerator, tv.denominator
        T = [[den * a + num * b for a, b in zip(r0, r1)] for r0, r1 in zip(ind.A0, ind.A1)]
        TB = [[den * a + num * b for a, b in zip(r0, r1)] for r0, r1 in zip(ind.B0, ind.B1)]
        certs = {"A": [], "B": []}
        for G, H, ok in info["calls"]:
            if not ok:
                continue
            cls = "A" if H == T else ("B" if H == TB else None)
            cm.require(cls is not None, "j=%d: isometry call against a non-native form" % j)
            c = cm.certificate(lat, H, G)
            cm.require(c is not None, "j=%d: reader said isometric but no certificate exists" % j)
            certs[cls].append(dict(gram=G, C=c))
        n_cls = {k: len(v) for k, v in certs.items()}
        stats = row["stats"]
        distinct = not lat.isometric(T, TB)
        # Boundary cases: Grams whose theta agrees with the native one through the bound X but that are isometric
        # to neither member.  reader136r extends the comparison to 4X and records the first difference.  Verify
        # each one here with the literal lat134 enumerator: equal counts below the first differing norm n, and the
        # recorded counts (candidate, native) at n.
        seq, late_occurrences, k = info["calls"], [], 0
        while k < len(seq):            # reader136r calls isometric(G, T) and, if False, isometric(G, TB)
            G, H, ok = seq[k]
            cm.require(H == T, "j=%d: unexpected isometry call order" % j)
            if ok:
                k += 1
                continue
            G2, H2, ok2 = seq[k + 1]
            cm.require(G2 == G and H2 == TB, "j=%d: unexpected isometry call order" % j)
            if not ok2:
                late_occurrences.append(G)
            k += 2
        late_grams = [json.loads(g) for g in sorted({json.dumps(G) for G in late_occurrences})]
        late_firsts = {tuple(x) for x in row["late_first_differences"]}
        late_checked = []
        for G in late_grams:
            nmax = max(n for n, _, _ in late_firsts)
            vg, vt = lat.vectors(G, nmax), lat.vectors(T, nmax)
            diff = sorted(n for n in set(vg) | set(vt) if len(vg.get(n, ())) != len(vt.get(n, ())))
            first = (diff[0], len(vg.get(diff[0], ())), len(vt.get(diff[0], ()))) if diff else None
            late_checked.append(first in late_firsts and first[0] > got["cut"])
        checks = dict(
            equals_record=same,
            equals_appendix_table=(got["flips"] == flips_t and Fraction(got["t"]) == t_t),
            t_in_interval=Fraction(1, 456) <= tv <= 8,
            classes_A_and_B=row["classes"] == ["A", "B"] and row["ok"],
            no_unresolved=not row["unresolved"],
            no_exhausted_cutoff=not stats.get("no_next", 0),
            late_candidates_differ_beyond_cut=(len(late_occurrences) == stats.get("theta_differs_beyond_X", 0)
                                               and all(late_checked)),
            certified_counts=(n_cls["A"] == stats.get("class_A", 0) and n_cls["B"] == stats.get("class_B", 0)
                              and min(n_cls.values()) > 0),
            native_A_not_isometric_to_B=distinct,
            cut_is_bound_times_denominator=got["cut"] == max(120, 48 * (num // den + 1)) * den)
        ok = all(checks.values())
        if not ok:
            failures.append(dict(j=j, error="row check failed", checks=checks))
        rows.append(dict(j=j, t=str(tv), flips=got["flips"], denominator=den, scaled_gram_A=T, scaled_gram_B=TB,
                         cut=got["cut"], branches=got["branches"], classes=row["classes"],
                         unresolved=len(row["unresolved"]), late_first_differences=row["late_first_differences"],
                         late_candidates=late_grams,
                         index_two_step=dict(det_4d=info["det_4d"], index2_lattices=stats.get("rank4_index2", 0)),
                         certified=n_cls, certificates=certs, checks=checks, ok=ok, seconds=info["seconds"]))
    result = dict(
        route="II",
        program="Astra R137 finite.exceptions() + L-Opus R136 reader136r.read with Astra R137 exact_shell.short",
        complete_run=js is None, control=control, integers_run=len(rows),
        all_rows_equal_record=all(r["checks"]["equals_record"] for r in rows) and len(rows) == len(selected),
        all_ok=not failures and len(rows) == len(selected),
        unresolved_total=sum(r["unresolved"] for r in rows), failures=failures,
        index_two_step_total={k: sum(r["index_two_step"][k] for r in rows) for k in ("det_4d", "index2_lattices")},
        rows=[{k: v for k, v in r.items() if k != "seconds"} for r in rows])
    stats = dict(route="II", seconds=timer.seconds(), per_j_seconds={r["j"]: r["seconds"] for r in rows},
                 peak_memory_bytes=cm.peak_memory_bytes(), environment=cm.environment())
    if outdir is not None:
        cm.write_out(outdir, "ROUTE2.json", result)
        cm.write_out(outdir, "ROUTE2_RUNTIME.json", stats)
    print("route2: rows %d, all equal to record %s, all ok %s, failures %d, %.1f s" % (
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

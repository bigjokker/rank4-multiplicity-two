"""Portable reader for the exceptional and irrational cases of Paper 2: run every check (exit 0 = all pass).

  python -I -B run_all.py                      manifest, route1, route2, flips, tenvec, index2; compare with expected/
  python -I -B run_all.py --quick              the same, but route1 and route2 only at j in {1, 3, 49, 147}
  python -I -B run_all.py --control NAME       run one defect control; exit 0 iff the defect is DETECTED
  python -I -B run_all.py --controls           run all defect controls; exit 0 iff every defect is detected
  options: --out DIR (default out/)

Python 3 standard library only; run from any directory (all paths are relative to this file's folder).  The main
outputs out/*.json are deterministic and contain no timing; out/*_RUNTIME.json hold times, peak memory and the
interpreter version.  A full run compares each main output byte for byte with expected/.
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as cm  # noqa: E402

CHECKS = ["route1", "route2", "flips", "tenvec", "index2"]
OUTPUT = {"route1": "ROUTE1.json", "route2": "ROUTE2.json", "flips": "FLIPS.json", "tenvec": "TENVEC.json",
          "index2": "INDEX2.json"}
QUICK_J = [1, 3, 49, 147]

# name -> (description, [(command relative to the package, expected exit code, text that must appear)], copy?)
CONTROLS = {
    "damaged-input": (
        "one entry of the family data (X_B[3][4] = 75 in FAM134.json) changed in a copy of the package: the manifest "
        "check must fail, and with the manifest check skipped route I and the ten-vector check must fail",
        [(["run_all.py", "--quick"], 1, "manifest check failed"),
         (["route1.py", "--skip-manifest", "--j", "1"], 1, "route1: rows 0"),
         (["tenvec.py", "--skip-manifest"], 1, "all ok False"),
         (["flips.py", "--skip-manifest"], 1, "all ok False")], "damage_family"),
    "damaged-record": (
        "the last row (j = 147) removed from copies of both archived records: each route must refuse the record",
        [(["route1.py", "--skip-manifest", "--j", "1"], 1, "does not cover"),
         (["route2.py", "--skip-manifest", "--j", "1"], 1, "does not cover")], "damage_records"),
    "missing-branch": (
        "route I without the inner-product tuples whose last entry is negative, and route II without the extreme value "
        "-Q[v]/2: both readers still return A and B, and only the comparison with the archived branch statistics "
        "detects the defect",
        [(["route1.py", "--control", "missing-branch", "--j", "1", "2", "3"], 1, "all equal to record False"),
         (["route2.py", "--control", "missing-branch", "--j", "1", "3"], 1, "all equal to record False")], None),
    "damaged-b": (
        "the right-hand side b of the norm-30 pivot of member A raised by 2: the ten-vector solution is no longer "
        "the native second form",
        [(["tenvec.py", "--control", "damaged-b"], 1, "all ok False")], None),
    "wrong-member": (
        "the member exchange at the primes 3 and 19 ignored: every flip chain must fail its certificate",
        [(["flips.py", "--control", "wrong-member"], 1, "failures 67")], None),
}


def damage_family(root):
    p = root / "orig" / "claude" / "r134" / "lead" / "out" / "FAM134.json"
    data = json.loads(p.read_bytes())
    data["B1"][2][3] = data["B1"][3][2] = 77
    p.write_bytes(json.dumps(data, indent=1).encode())


def damage_records(root):
    for name in ("R137_POINT_E.json", "EXCEPTIONS.json"):
        p = root / "inputs" / name
        data = json.loads(p.read_bytes())
        p.write_bytes(json.dumps(data[:-1], indent=1).encode())


def run_child(root, args, outdir):
    cmd = [sys.executable, "-I", "-B", str(root / args[0])] + args[1:] + ["--out", str(outdir)]
    flags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
    p = subprocess.run(cmd, cwd=str(root), stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       text=True, creationflags=flags)
    return p.returncode, p.stdout + p.stderr


def run_control(name, outbase):
    desc, steps, damage = CONTROLS[name]
    tmp = Path(tempfile.mkdtemp(prefix="p2reader141_control_"))
    try:
        if damage:
            root = tmp / "pkg"
            shutil.copytree(cm.PKG, root, ignore=lambda d, names: [n for n in names if n == "__pycache__" or
                                                                  (Path(d) == cm.PKG and n == "out")])
            globals()[damage](root)
        else:
            root = cm.PKG
        results = []
        for k, (args, want_code, want_text) in enumerate(steps):
            code, text = run_child(root, args, tmp / ("out%d" % k))
            detected = code == want_code and want_text in text
            results.append(dict(command="python -I -B " + " ".join(args), exit_code=code, expected_exit_code=want_code,
                                expected_text=want_text, text_found=want_text in text, detected=detected))
            print("control %-15s %-62s exit %d  detected %s" % (name, " ".join(args)[:62], code, detected), flush=True)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    rec = dict(control=name, description=desc, steps=results, detected=all(r["detected"] for r in results))
    cm.write_out(outbase, "CONTROL_%s.json" % name, rec)
    return rec


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(cm.PKG / "out"))
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--control", choices=sorted(CONTROLS))
    ap.add_argument("--controls", action="store_true")
    ap.add_argument("--no-compare", action="store_true", help="skip the comparison with expected/ (used once to "
                                                               "create expected/)")
    a = ap.parse_args(argv)
    out = Path(a.out)
    if a.control or a.controls:
        names = sorted(CONTROLS) if a.controls else [a.control]
        recs = [run_control(n, out) for n in names]
        ok = all(r["detected"] for r in recs)
        print("controls: %d run, all detected %s" % (len(recs), ok), flush=True)
        return 0 if ok else 1

    timer = cm.Timer()
    try:
        nfiles = cm.verify_manifest()
    except cm.CheckFailure as exc:
        print("FAIL: %s" % exc, flush=True)
        return 1
    print("manifest: %d files verified" % nfiles, flush=True)
    import route1
    import route2
    import flips
    import tenvec
    import index2
    js = QUICK_J if a.quick else None
    results = dict(route1=route1.run(out, js), route2=route2.run(out, js), flips=flips.run(out),
                   tenvec=tenvec.run(out), index2=index2.run(out))
    expected = cm.PKG / "expected"
    summary = dict(manifest_files=nfiles, quick=a.quick, compared_with_expected=not a.no_compare, checks={})
    for name in CHECKS:
        f = out / OUTPUT[name]
        sha = hashlib.sha256(f.read_bytes()).hexdigest()
        exp = expected / OUTPUT[name]
        compare = not a.no_compare and not (a.quick and name in ("route1", "route2"))
        equal = (exp.is_file() and hashlib.sha256(exp.read_bytes()).hexdigest() == sha) if compare else None
        summary["checks"][name] = dict(all_ok=results[name]["all_ok"], output=OUTPUT[name], sha256=sha,
                                       equals_expected=equal)
    summary["all_ok"] = all(c["all_ok"] and c["equals_expected"] is not False for c in summary["checks"].values())
    cm.write_out(out, "SUMMARY.json", summary)
    cm.write_out(out, "RUNTIME.json", dict(seconds=timer.seconds(), peak_memory_bytes=cm.peak_memory_bytes(),
                                           environment=cm.environment()))
    for name, c in summary["checks"].items():
        print("%-7s all_ok %-5s equals expected %s" % (name, c["all_ok"], c["equals_expected"]), flush=True)
    print("ALL OK" if summary["all_ok"] else "FAILED", "(%.1f s)" % timer.seconds(), flush=True)
    return 0 if summary["all_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())

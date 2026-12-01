"""Shared helpers of the portable Paper 2 reader (R141, regular L-Fable).  Python 3 standard library only.

Everything here is new code written for this package.  The mathematical programs that make the decisions are the
literal original files under orig/ (see PROVENANCE.json); this module only
  * verifies the package manifest (every file's sha256),
  * loads the original programs from the mirrored layout under orig/ without editing them,
  * supplies a stand-in module for the third-party name `sympy` where an original file imports it
    (an AST check first proves which sympy names the executed code can reach),
  * produces explicit integral isometry certificates and verifies them by exact matrix products,
  * records run time and peak memory.
"""
import ast
import hashlib
import importlib.util
import json
import os
import sys
import time
import types
from fractions import Fraction
from pathlib import Path

PKG = Path(__file__).resolve().parent
ORIG = PKG / "orig"
INPUTS = PKG / "inputs"


class CheckFailure(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise CheckFailure(msg)


# ---------------------------------------------------------------- manifest
def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def verify_manifest(root=PKG):
    """Every file listed in MANIFEST.json must exist with the recorded sha256 (paths relative to the package)."""
    man = json.loads((root / "MANIFEST.json").read_text(encoding="utf-8"))
    bad = []
    for rel, want in sorted(man["files"].items()):
        p = root / rel
        if not p.is_file():
            bad.append((rel, "missing"))
        elif sha256_file(p) != want:
            bad.append((rel, "sha256 differs"))
    require(not bad, "manifest check failed: %s" % bad)
    return len(man["files"])


# ---------------------------------------------------------------- sympy stand-in
def factorint_stdlib(n):
    """Prime factorization {p: e} of a positive integer by trial division (stand-in for sympy.factorint)."""
    n = int(n)
    require(n >= 1, "factorint needs a positive integer")
    out, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def _unavailable(name):
    def f(*a, **k):
        raise CheckFailure("sympy.%s is not available in the portable reader" % name)
    return f


def sympy_names_reached(path, functions=None):
    """Names of the module `sympy` that the file can use.  Returns (imported, used) where `used` lists the imported
    names that are loaded anywhere in the module (functions=None) or inside the named functions."""
    tree = ast.parse(Path(path).read_text(encoding="utf-8"))
    imported = {}   # local name -> sympy attribute ('' for the module itself)
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                if a.name == "sympy":
                    imported[a.asname or a.name] = ""
        elif isinstance(node, ast.ImportFrom) and node.module == "sympy":
            for a in node.names:
                imported[a.asname or a.name] = a.name
    scopes = [tree] if functions is None else [n for n in ast.walk(tree)
                                               if isinstance(n, ast.FunctionDef) and n.name in functions]
    if functions is not None:
        require(len(scopes) == len(functions), "function(s) not found in %s" % path)
    used = set()
    for s in scopes:
        for node in ast.walk(s):
            if isinstance(node, ast.Name) and node.id in imported and isinstance(node.ctx, ast.Load):
                used.add(node.id)
    return imported, sorted(used)


def install_sympy_standin():
    """Put a stand-in module named `sympy` in sys.modules (always, so that runs do not depend on whether SymPy is
    installed).  It provides factorint (exact trial division); every other attribute raises CheckFailure."""
    m = types.ModuleType("sympy")
    m.__doc__ = "portable-reader stand-in: only factorint is provided"
    m.factorint = factorint_stdlib
    m.Matrix = _unavailable("Matrix")
    m.__getattr__ = lambda name: _unavailable(name)
    sys.modules["sympy"] = m
    return m


def load_original(relpath, modname):
    """Import a literal original file from orig/<relpath> (its own path logic then finds its neighbours in orig/)."""
    path = ORIG / relpath
    spec = importlib.util.spec_from_file_location(modname, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[modname] = mod
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------- exact matrices and certificates
def matmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]


def transpose(a):
    return [list(r) for r in zip(*a)]


def congr(u, g):
    return matmul(transpose(u), matmul(g, u))


def det(m):
    m = [[Fraction(x) for x in r] for r in m]
    n, d = len(m), Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if m[r][c] != 0), None)
        if p is None:
            return Fraction(0)
        if p != c:
            m[c], m[p] = m[p], m[c]
            d = -d
        d *= m[c][c]
        for r in range(c + 1, n):
            f = m[r][c] / m[c][c]
            if f:
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return d


def inverse(m):
    n = len(m)
    a = [[Fraction(x) for x in r] + [Fraction(int(i == j)) for j in range(n)] for i, r in enumerate(m)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        pv = a[c][c]
        a[c] = [x / pv for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [r[n:] for r in a]


def rank(rows):
    m = [[Fraction(x) for x in r] for r in rows]
    rk, cols = 0, len(m[0]) if m else 0
    for c in range(cols):
        p = next((r for r in range(rk, len(m)) if m[r][c] != 0), None)
        if p is None:
            continue
        m[rk], m[p] = m[p], m[rk]
        for r in range(len(m)):
            if r != rk and m[r][c] != 0:
                f = m[r][c] / m[rk][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[rk])]
        rk += 1
    return rk


def is_int_matrix(m):
    return all(Fraction(x).denominator == 1 for r in m for x in r)


def certificate(lat, g, h):
    """Integral C with C^T g C = h, |det C| = 1, found with the literal lat134 helpers (lll, maps) and verified here
    by exact products; None if no isometry exists."""
    gr, ug = lat.lll(g)
    hr, uh = lat.lll(h)
    found = lat.maps(gr, hr, first_only=True)
    if not found:
        return None
    n_ = found[0]
    c = matmul(matmul(ug, n_), inverse(uh))
    require(is_int_matrix(c), "certificate not integral")
    c = [[int(x) for x in r] for r in c]
    require(congr(c, g) == [list(map(int, r)) for r in h], "certificate fails C^T g C = h")
    require(abs(det(c)) == 1, "certificate not unimodular")
    return c


# ---------------------------------------------------------------- the exceptional set (Paper 2, Lemma 6.1)
def N_of(j):
    """N(j) of Paper 2, Section 5: j = j' 3^a 7^c, gcd(j',21)=1; N = j' 3^(a+1) 7^c if a >= 2 else j' 7^c."""
    a = c = 0
    jp = j
    while jp % 3 == 0:
        jp //= 3
        a += 1
    while jp % 7 == 0:
        jp //= 7
        c += 1
    return jp * 3 ** (a + 1) * 7 ** c if a >= 2 else jp * 7 ** c


def exceptional_set():
    """E = {j : N(j) <= 49}, by enumeration of all j <= 21609 = 49*9*49 (Lemma 6.1 proves none beyond), and the
    closed form M u 3M u {9}; both must agree and have 67 elements."""
    enum = [j for j in range(1, 21610) if N_of(j) <= 49]
    M = {m for m in range(1, 50) if m % 3 and m % 7} | {7, 14, 28, 35, 49}
    closed = sorted(M | {3 * m for m in M} | {9})
    require(enum == closed, "exceptional set: enumeration differs from closed form")
    require(len(enum) == 67 and enum[-1] == 147, "exceptional set: expected 67 integers with maximum 147")
    return enum


# ---------------------------------------------------------------- run records
def peak_memory_bytes():
    try:
        import resource
        r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return int(r) if sys.platform == "darwin" else int(r) * 1024
    except ImportError:
        pass
    try:
        import ctypes
        from ctypes import wintypes

        class PMC(ctypes.Structure):
            _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD),
                        ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                        ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]
        pmc = PMC()
        pmc.cb = ctypes.sizeof(PMC)
        k32 = ctypes.WinDLL("kernel32")
        k32.GetCurrentProcess.restype = wintypes.HANDLE
        fn = k32.K32GetProcessMemoryInfo
        fn.argtypes = [wintypes.HANDLE, ctypes.POINTER(PMC), wintypes.DWORD]
        if fn(k32.GetCurrentProcess(), ctypes.byref(pmc), pmc.cb):
            return int(pmc.PeakWorkingSetSize)
    except Exception:
        pass
    return None


def dump(obj):
    return json.dumps(obj, indent=1, sort_keys=True) + "\n"


def write_out(outdir, name, obj):
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / name).write_text(dump(obj), encoding="utf-8", newline="\n")


class Timer:
    def __init__(self):
        self.t0 = time.perf_counter()

    def seconds(self):
        return round(time.perf_counter() - self.t0, 2)


def environment():
    return dict(python=sys.version.split()[0], implementation=sys.implementation.name, platform=sys.platform,
                isolated=bool(sys.flags.isolated), dont_write_bytecode=bool(sys.dont_write_bytecode))

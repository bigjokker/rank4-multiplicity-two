"""Check the hexagonal discriminant classes, binary flags and 67 scalar exceptions."""
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
import json
import sys

from sympy import Matrix, factorint

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0,str(ROOT / "opus/r136/review/code"))
import reader136r as independent
sys.path.insert(0,str(HERE))
from exact_shell import short
from replay_paths import output


def reduced(a,b,c):
    while True:
        k = (b + a) // (2*a)
        c,b = c - k*b + k*k*a, b - 2*k*a
        if a <= c:
            return [a,abs(b),c]
        a,c = c,a


def finite():
    # Coordinates (m,n)/21 on H in its given basis. Norm in units of 2/21 is
    # (m^2+mn+n^2)/3. A numerator of size >14 cannot occur through degree 49.
    classes = {(m,n) for m,n in product(range(21),repeat=2) if (2*m+n)%3==0 and (m+2*n)%3==0}
    def orbit(c):
        u,v = c
        ans = set()
        for _ in range(6):
            ans.update([(u%21,v%21),(v%21,u%21)])
            u,v = -v,u+v
        return ans
    orbits = {tuple(sorted(orbit(c))) for c in classes}
    tab = {c:[0]*50 for c in classes}
    for m,n in product(range(-14,15),repeat=2):
        d = m*m + m*n + n*n
        if d <= 147 and (m%21,n%21) in classes:
            assert d%3==0
            tab[m%21,n%21][d//3]+=1
    reps=sorted(min(o) for o in orbits)
    assert all(tab[c]==tab[min(o)] for o in orbits for c in o)
    rows=Matrix([tab[c] for c in reps])
    pivots=rows.rref()[1]
    assert len(classes)==147 and len(pivots)==len(orbits)==20
    assert pivots[-1]==49
    glue=orbit((3,6))
    lin=lambda u,v:{((k*u)%21,(k*v)%21) for k in range(1,7)}
    assert len(glue)==12 and glue==lin(3,6)|lin(6,3)
    def q(u,v):
        return 5*u*u+3*u*v+9*v*v
    flags=[]
    for x,y in [((1,0),(0,7))]+[((7,0),(r,1)) for r in range(7)]:
        a,c=q(*x),q(*y)
        flags.append(reduced(a,q(x[0]+y[0],x[1]+y[1])-a-c,c))
    assert flags.count([35,21,63])==2
    return dict(classes=len(classes),orbits=sorted(map(len,orbits)),row_reps=reps,
                pivot_degrees=pivots,minor=int(rows[:,pivots].det()),glue=sorted(glue),binary_flags=flags)


def exceptions():
    independent.short=short
    # For a=0,1 use N=m with gcd(m,3)=1 (this m includes the full 7-part).
    # For a>=2, N=3j. Only j=9 survives.
    candidates=sorted({k*m for k in [1,3] for m in range(1,50) if m%3}|{9})
    assert len(candidates)==67
    results=[]
    for j in candidates:
        factors=factorint(j)
        primes=sorted(set(factors)|{3,19})
        def transformed(subset):
            return Fraction(j)*prod(Fraction(1,p)**(2*factors.get(p,0)+int(p in (3,19))) for p in subset)
        orbits=[(transformed(subset),subset) for subset in ([p for p,k in zip(primes,mask) if k] for mask in product(range(2),repeat=len(primes)))]
        t,flips=min(orbits,key=lambda item:max(item[0],1/item[0]))
        assert Fraction(1,456)<=t<=8
        independent.XU=max(120, 48*(t.numerator//t.denominator+1))
        row=independent.read(str(t))
        assert row["ok"] and not row["stats"].get("no_next",0) and not row["unresolved"], (j,t,row)
        results.append(dict(j=j,t=str(t),flips=list(map(int,flips)),cut=independent.XU*t.denominator,branches=row["stats"]))
    return results


if __name__=="__main__":
    table = finite()
    output("FINITE.json").write_text(json.dumps(table, indent=1)+"\n")
    print("hexagonal pivot degrees",table["pivot_degrees"],"minor",table["minor"],flush=True)
    exc = exceptions()
    output("EXCEPTIONS.json").write_text(json.dumps(exc, indent=1)+"\n")
    print("complete independent scalar reconstructions",len(exc))

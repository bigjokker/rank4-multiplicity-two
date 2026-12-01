"""Exact positive Gram ellipsoid walk using a sum of integer squares with rational weights."""
from fractions import Fraction
from functools import lru_cache
from math import isqrt,lcm


@lru_cache(maxsize=256)
def decompose(g):
    n=len(g)
    residual=[list(map(Fraction,row)) for row in g]
    rows=[]
    weights=[]
    for i in range(n):
        pivot=residual[i][i]
        assert pivot>0
        unit=[residual[i][j]/pivot for j in range(i,n)]
        den=lcm(*(x.denominator for x in unit))
        rows.append([int(den*x) for x in unit])
        weights.append(pivot/den**2)
        for j in range(i+1,n):
            for k in range(i+1,n):
                residual[j][k]-=pivot*unit[j-i]*unit[k-i]
    multiple=lcm(*(x.denominator for x in weights))
    return rows,[int(multiple*x) for x in weights],multiple


def short(g,bound):
    rows,c,d=decompose(tuple(map(tuple,g)))
    v=[0]*len(g)
    found=[]
    def walk(i,remain):
        if i<0:
            if any(v):
                assert remain%d==0
                found.append((tuple(v),bound-remain//d))
            return
        shift=sum(a*x for a,x in zip(rows[i][1:],v[i+1:]))
        step=rows[i][0]
        radius=isqrt(remain//c[i])
        for v[i] in range(-((radius+shift)//step),(radius-shift)//step+1):
            walk(i-1,remain-c[i]*(step*v[i]+shift)**2)
    walk(len(g)-1,d*bound)
    return found

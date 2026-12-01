"""Recover every possible Gram with the target ordinary spectrum at one rational scale."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt,lcm
from pathlib import Path
import json
import sys
import sympy as sp

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
sys.path.insert(0,str(ROOT/'claude/r134/lead/eng'))
import lat134 as L

def det(g):
    if not g:return 1
    if len(g)==1:return g[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in g[1:]]) for j,x in enumerate(g[0]))

def theta(G,H):
    n=len(G)
    if not n:return Counter({0:1})
    d=det(G)
    spans=[range(-w,w+1) for w in (isqrt(2*H*det([[G[i][j] for j in range(n) if j!=k] for i in range(n) if i!=k])//d) for k in range(n))]
    ans=Counter()
    pairs=[(i,j,G[i][j]) for i in range(n) for j in range(i) if G[i][j]]
    for x in product(*spans):
        q=sum(G[i][i]//2 * a*a for i,a in enumerate(x))+sum(c*x[i]*x[j] for i,j,c in pairs)
        if q<=H:ans[q]+=1
    return ans

def sat2(g):
    for v in product(range(2),repeat=4):
        if not any(v):continue
        T=L.identity(4)
        i=v.index(1)
        for j,z in enumerate(v):T[j][i]=Fraction(z,2)
        G=L.congr(T,g)
        if all(Fraction(x).denominator==1 for row in G for x in row):
            G=[list(map(int,row)) for row in G]
            if all(G[j][j]%2==0 for j in range(4)):yield G

def run(i,j):
    f=json.loads((ROOT/'claude/r134/lead/out/FAM134.json').read_bytes())
    def form(s):
        return L.lll([[i*x+j*y for x,y in zip(a,b)] for a,b in zip(f[s+'0'],f[s+'1'])])[0]
    A,B=form('A'),form('B')
    d=det(A);assert d==25137*(i*j)**2
    H=40*max(i,j)
    target=theta(A,4*H)
    work=[[]];counts=[];res=[]
    for r in range(4):
        following=[];keys=set();size=0
        for G in work:
            sub=theta(G,H)
            if any(v>target[k] for k,v in sub.items()):continue
            a=next((k for k in sorted(target) if k<=H and target[k]>sub[k]),None)
            if a is None:raise ValueError(('increase short extension cutoff',i,j,G))
            vals=[]
            for t in range(r):
                b=G[t][t]//2
                # The shortest vector outside the primitive section stays shortest after ±basis translations.
                vals.append([k-a-b for k in target if k<=3*H and abs(k-a-b)<=b and (2*(a+b)-k) in target])
            for inner in product(*vals):
                if next((v for v in inner if v),0)<0:continue
                G1=[row+[v] for row,v in zip(G,inner)]+[list(inner)+[2*a]]
                vol=det(G1)
                if vol<=0:continue
                if r==3 and vol not in (d,4*d):continue
                for g in (sat2(G1) if r==3 and vol==4*d else [G1]):
                    if r==3 and det(g)!=d:continue
                    red=L.lll(g)[0]
                    code=tuple(map(tuple,red))
                    if code in keys:continue
                    keys.add(code);size+=1
                    ts=theta(red,H)
                    if any(v>target[k] for k,v in ts.items()):continue
                    if r==3:
                        if any(k<=H and ts[k]!=v for k,v in target.items()):continue
                        res.append(red)
                    else:following.append(g)
        counts.append([len(work),size,len(res) if r==3 else len(following)])
        work=following
    ids=[];other=[]
    for g in res:
        if L.isometric(g,A):ids.append('A')
        elif L.isometric(g,B):ids.append('B')
        else:
            t=theta(g,4*H)
            if t==target:other.append(g)
            else:ids.append('difference')
    if not {'A','B'}<=set(ids):raise ValueError((i,j,counts,ids))
    print(i,j,counts,dict(Counter(ids)),len(other),flush=True)
    return dict(i=i,j=j,cut=H,branches=counts,counts=Counter(ids),unresolved=other)

if __name__=='__main__':
    out=[]
    for arg in sys.argv[1:]:
        out.append(run(*map(int,arg.split('/'))))
    (HERE/('INVERSE_'+sys.argv[1].replace('/','_')+'.json')).write_text(json.dumps(out,indent=1)+'\n')

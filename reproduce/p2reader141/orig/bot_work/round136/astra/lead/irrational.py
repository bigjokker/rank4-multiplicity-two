"""Recover both component forms from singleton joint shells at the native point."""
from fractions import Fraction
from pathlib import Path
import json
import sys
import sympy as sp

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
sys.path.insert(0,str(ROOT/'claude/r134/lead/eng'))
import lat134 as L
def coeff(x):
    return [x[i]*x[j]*(1 if i==j else 2) for i in range(4) for j in range(i,4)]

def run():
    f=json.loads((ROOT/'claude/r134/lead/out/FAM134.json').read_bytes())
    data={}
    for s in 'AB':
        G,T=L.lll(f[s])
        part=L.congr(T,f[s+'1'])
        points=L.vectors(G,200)
        chosen=[];ranks=[]
        for n,vs in sorted(points.items()):
            b={L.inner(part,x,x) for x in vs}
            if len(b)!=1:continue
            for x in vs:
                row=coeff(x)
                M=sp.Matrix([a['row'] for a in chosen]+[row])
                if M.rank()>len(chosen):
                    chosen.append(dict(n=n,b=next(iter(b)),x=x,row=row,count=len(vs)))
                    ranks.append(n)
            if len(chosen)==10:break
        assert len(chosen)==10
        M=sp.Matrix([a['row'] for a in chosen])
        v=M.inv()*sp.Matrix([a['b'] for a in chosen])
        assert list(v)==[part[i][j] for i in range(4) for j in range(i,4)]
        data[s]=dict(G=G,T=T,part=part,pivots=chosen,det=int(M.det()))
        print(s,ranks,int(M.det()))
    (HERE/'IRRATIONAL.json').write_text(json.dumps(data,indent=1)+'\n')
if __name__=='__main__':run()

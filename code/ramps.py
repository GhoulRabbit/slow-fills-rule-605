"""A two-parameter certificate that uses only the fast-class budget."""
from dataclasses import replace
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
from csv import DictReader,writer
from pathlib import Path
import sys
from sources import L,files,cells,U
from exact import Program,joint
from study import fmt,USD
def ramp(row):
    p,r,s,t=row.prices
    r=max(0,2*r-1);t=2*t+1
    X=sum(row.q[:2])
    M=sum(q*(m+1) for q,m in zip(row.q[:2],row.m))
    best=F(0)
    side=()
    lower=[L[j] for j,b in enumerate(row.b) if b]
    for u,v in combinations(lower,2):
        a=M-u*X+sum(b*max(0,u-l) for b,l in zip(row.b,L))
        c=sum(b*max(0,min(l-u,v-u)) for b,l in zip(row.b,L))
        z=F((r-t)*c-r*a,v-u)
        if z>best:best,side=z,(u,v,c,a)
    return best,side

def pooled(row):
    p,c,s,t=row.prices
    r=max(0,2*c-1);t=2*t+1
    lp=Program()
    cols=[]
    for j,b in enumerate(row.b):
        if not b:continue
        x=lp.variable()
        y=lp.variable(1)
        lp.row([(x,1)],b)
        lp.row([(x,-r),(y,-1)],-(r-t)*b)
        cols.append((x,L[j]))
    lp.row([(x,1) for x,m in cols],sum(row.q[:2]),True)
    lp.row(cols,sum(q*(m+1) for q,m in zip(row.q[:2],row.m)))
    return lp.solve()

def run(f,out):
    month=f.stem[5:]
    with (out/'hierarchy_cells.csv').open(encoding='ascii') as h:
        inputs={(x['symbol'],x['flag'],x['band']):x for x in DictReader(h)
            if x['period']==month}
    counts=Counter()
    best=[]
    for r in cells(f):
        if r.key not in inputs:continue
        a=inputs.pop(r.key)
        z,side=ramp(r)
        assert z==pooled(r)
        q=joint(replace(r,u=(0,sum(r.u[:2]),r.u[2])))
        full=joint(r)
        assert 0<=z<=q<=full
        assert fmt(full,USD,9)==a['best8']
        for tag,v in [('ramp',z),('loss',q),('full',full)]:
            counts[tag,'hit']+=v>0;counts[tag,'equal']+=v==full
            counts[tag,'floor']+=v
        if not side:x=['']*4
        else:
            u,v,c,d=side
            x=[fmt(u,2*U),fmt(v,2*U),fmt(c,(v-u)*U),fmt(d,(v-u)*U)]
        best.append([month,*r.key,*x,fmt(z,USD,9),fmt(q,USD,9),fmt(full,USD,9)])
    assert not inputs
    compare=[]
    for k in ('ramp','loss','full'):
        compare.append([month,k,counts[k,'hit'],counts[k,'equal'],fmt(counts[k,'floor'],USD,9)])
    print(*compare,sep='\n')
    return compare,best
if __name__=='__main__':
    out=Path(sys.argv[2])
    a=['period model hits full_value floor'.split()]
    b=['period symbol flag band start_ms end_ms total_weighted pooled_upper ramp loss full'.split()]
    for f in files(sys.argv[1]):
        x,y=run(f,out)
        a.extend(x);b.extend(y)
    for key,data in [('ramps',a),('ramp_cells',b)]:
        with (out/(key+'.csv')).open('w',encoding='ascii',newline='') as h:
            writer(h,lineterminator='\n').writerows(data)

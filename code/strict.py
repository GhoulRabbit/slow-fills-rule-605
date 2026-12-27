"""Check actual compatibility of zero infima for the main tests."""
from fractions import Fraction as F
from pathlib import Path
from csv import DictReader,writer
from collections import Counter
import sys
from sources import L,H,files,cells
from subsets import partitions
from exact import Program

def slack(row,groups):
    p,r,s,t=row.prices
    p,r,s,t=2*p+1,max(0,2*r-1),max(0,2*s-1),2*t+1
    I,A,W=row.q;J,B,V=row.u
    assert r>t and W and V>W
    bins=[j for j,v in enumerate(row.b) if v]
    lp=Program()
    eps=lp.variable(-1)
    x={}
    for a,q in enumerate(row.q):
        if not q:continue
        x[a]={j:lp.variable() for j in bins}
        for j in bins:
            lp.row([(x[a][j],-1),(eps,1)],0)
        lp.row([(x[a][j],1) for j in bins],q,True)
        lp.row([(x[a][j],L[j]) for j in bins]+[(eps,1)],(row.m[a]+1)*q)
        if not row.b[-1]:
            lp.row([(x[a][j],-H[j]) for j in bins]+[(eps,1)],-max(0,row.m[a]-1)*q)
    for j in bins:
        lp.row([(x[a][j],1) for a in x],row.b[j],True)
    z=[]
    for g in groups:
        loss=[(x[2][j],r) for j in g]+[(eps,1)]
        if J:
            a=lp.variable()
            z.append(a)
            lp.row([(a,-1),(eps,1)],0)
            lp.row([(a,1)]+[(x[0][j],-1) for j in g],0)
            lp.row([(a,s),(eps,1)]+[(x[0][j],-p) for j in g],0)
            loss.append((a,t))
        lp.row(loss,t*sum(row.b[j] for j in g))
    if J:lp.row([(a,1) for a in z],J,True)
    return -lp.solve()

def check(f,out):
    month=f.stem[5:]
    with (out/'hierarchy_cells.csv').open(encoding='ascii') as h:
        sample={(x['symbol'],x['flag'],x['band']):int(x['first_hit']) for x in
                 DictReader(h) if x['period']==month}
    stats=Counter()
    for r in cells(f):
        bins=[j for j,v in enumerate(r.b) if v]
        if not r.q[2] or r.prices[1]<=r.prices[3]+1 or len(bins)<2:
            stats['automatic']+=1
            continue
        k=sample.pop(r.key,None)
        if k is None:
            v=slack(r,[(j,) for j in bins])
            if v<=0:print('boundary-only',month,r.key,v,flush=True)
            stats['strict' if v>0 else 'weak']+=1
        else:
            stats['positive']+=1
            for z in range(2,k):
                for pat in partitions(bins,z):
                    groups=[tuple(j for j,a in zip(bins,pat) if a==b) for b in range(z)]
                    v=slack(r,groups)
                    if v<=0:print('group boundary',month,r.key,pat,v,flush=True)
                    stats['k'+str(z) if v>0 else 'weak_partition']+=1
        if (stats['strict']+stats['weak']+stats['positive'])%1000==0:
            print(month,dict(stats),flush=True)
    assert not sample
    print(month,'final',dict(stats),flush=True)
    return [month]+[stats[k] for k in 'automatic strict weak positive k2 k3 weak_partition'.split()]
if __name__=='__main__':
    out=Path(sys.argv[2])
    values=[check(f,out) for f in files(sys.argv[1])]
    with (out/'strict.csv').open('w',newline='',encoding='ascii') as z:
        writer(z,lineterminator='\n').writerows(
            ['period automatic strict weak positive k2 k3 weak_partition'.split()]+values)

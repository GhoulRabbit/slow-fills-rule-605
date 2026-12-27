"""A common time partition across stocks and months.
All 4,140 set partitions of the eight reported bins are evaluated.
Empty bins of a cell have no effect on that cell's discrepancy.
"""
from collections import defaultdict
from csv import DictReader,writer
from fractions import Fraction as F
from pathlib import Path
import sys
from sources import files,cells
from study import fmt,USD
from exact import joint
from subsets import partitions,project
from projections import binary

BINS=tuple(range(8))
PATTERNS={k:tuple(partitions(BINS,k)) for k in range(1,9)}
assert sum(map(len,PATTERNS.values()))==4140

def restrict(p,bins):
    labels={}
    return tuple(labels.setdefault(p[j],len(labels)) for j in bins)

def consecutive(p):
    return all(a<=b for a,b in zip(p,p[1:]))

def encode(p):
    return ''.join(str(x) for x in p)

def evaluate(f,out):
    month=f.stem[5:]
    with (out/'hierarchy_cells.csv').open(encoding='ascii') as h:
        inputs={(x['symbol'],x['flag'],x['band']):x for x in DictReader(h)
                if x['period']==month}
    # Collect exact totals for each partition on each observed support.
    # A zero full discrepancy stays zero after any coarsening.
    values=defaultdict(lambda:defaultdict(lambda:[F(0),0,0]))
    tests=0
    for r in cells(f):
        if r.key not in inputs:continue
        a=inputs.pop(r.key)
        bins=tuple(j for j,b in enumerate(r.b) if b)
        full=joint(r)
        assert full>0 and fmt(full,USD,9)==a['best8']
        for k in range(1,len(bins)+1):
            best=F(0)
            for p in partitions(bins,k):
                groups=[[j for j,z in zip(bins,p) if z==v] for v in range(k)]
                z=full if k==len(bins) else (F(0) if k==1 else joint(r,groups))
                tests+=1
                if k==2:
                    lo,hi,d=project(r,groups[1])
                    assert z==binary(r,lo,hi,d)
                assert 0<=z<=full
                b=values[bins][p]
                b[0]+=z
                b[1]+=int(z>0)
                b[2]+=int(z==full)
                best=max(z,best)
            if k>1:assert fmt(best,USD,9)==a['best'+str(k)]
    assert not inputs
    print(month,'cell patterns',tests,'supports',len(values),flush=True)
    result={}
    for patterns in PATTERNS.values():
        for p in patterns:
            parts=[x[restrict(p,b)] for b,x in values.items()]
            result[p]=tuple(map(sum,zip(*parts)))
    return result

def check_dense_examples():
    """Check the common-partition construction on every pair of up to six bins."""
    from itertools import combinations
    from types import SimpleNamespace
    count=0
    for h in range(2,7):
        m=h*(h-1)//2
        U=64*m*h*h
        for a,b in combinations(range(h),2):
            masses=[1]*h
            masses[a]=masses[b]=U
            i=[0]*h
            i[a]=i[b]=U//8
            w=[0]*h
            w[a]=9*U//16
            w[b]=3*U//8
            q=[i,[v-z-t for v,z,t in zip(masses,i,w)],w]
            r=SimpleNamespace(q=list(map(sum,q)),b=masses,u=(U//32,U//32,sum(masses)-U//16))
            lo=[2*j for j in range(h)]
            hi=[v+2 for v in lo]
            budget=[sum(n*(2*j+int(c!=2)) for j,n in enumerate(row)) for c,row in enumerate(q)]
            clock=lo,hi,[(v,v) for v in budget]
            for pattern in partitions(tuple(range(h)),2):
                groups=[tuple(j for j,t in enumerate(pattern) if t==k) for k in (0,1)]
                z=joint(r,groups,rates=(1,2,1,1),clock=clock)/U
                if pattern[a]==pattern[b]:
                    assert z==0
                else:
                    assert F(1,8)-F(3,64*m)<=z<=F(1,8)
                count+=1
    print(count,'dense two-group example checks',flush=True)

def main(folder,out):
    check_dense_examples()
    out=Path(out)
    months={f.stem[5:]:evaluate(f,out) for f in files(folder)}
    pooled={p:tuple(map(sum,zip(*(x[p] for x in months.values()))))
            for group in PATTERNS.values() for p in group}
    allrows=['groups partition consecutive oct_usd oct_hit oct_sharp nov_usd nov_hit nov_sharp total_usd total_hit total_sharp'.split()]
    choices=['sample groups objective partition usd hit sharp consecutive_partition consecutive_usd consecutive_hit consecutive_sharp oct_usd nov_usd'.split()]
    def brief(x):
        return [fmt(x[0],USD,9),x[1],x[2]]
    for k,group in PATTERNS.items():
        for p in group:
            allrows.append([k,encode(p),int(consecutive(p)),*brief(months['202610'][p]),*brief(months['202611'][p]),*brief(pooled[p])])
        ordered=tuple(filter(consecutive,group))
        assert ordered
        for scope,vals in list(months.items())+[('both',pooled)]:
            for what,a in enumerate(('usd','hit','sharp')):
                def score(p):
                    z=vals[p]
                    return (z[what],z[0],z[1],z[2],int(consecutive(p)))
                best=max(group,key=score)
                best_cut=max(ordered,key=score)
                assert vals[best][what]>=vals[best_cut][what]
                choices.append([scope,k,a,encode(best),*brief(vals[best]),encode(best_cut),*brief(vals[best_cut]),
                     *[fmt(z[best][0],USD,9) for z in months.values()]])
                if scope=='both' and what==0:print(*choices[-1],flush=True)
    for name,rows in [('common',choices),('common_all',allrows)]:
        with (out/(name+'.csv')).open('w',encoding='ascii',newline='') as h:
            writer(h,lineterminator='\n').writerows(rows)

if __name__=='__main__':main(*sys.argv[1:])

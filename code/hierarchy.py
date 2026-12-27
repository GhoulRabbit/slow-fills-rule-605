"""Coarsening the amount test. Timing margins remain at full resolution."""
from collections import Counter
from csv import DictReader,writer
from pathlib import Path
from fractions import Fraction as F
import sys
from study import fmt,USD
from sources import files,cells
from exact import joint
from projections import binary
from subsets import partitions,project

def detail(f,out):
    period=f.stem[5:]
    with (out/'arbitrary_cells.csv').open(encoding='ascii') as h:
        subset={(a['symbol'],a['flag'],a['band']):a for a in DictReader(h)
                if a['period']==period}
    totals=[Counter() for _ in range(2,9)]
    records=[]
    total=Counter()
    for r in cells(f):
        if r.key not in subset:continue
        baseline=subset.pop(r.key)
        bins=[j for j,v in enumerate(r.b) if v]
        n=len(bins)
        goal=joint(r)
        assert goal>0 and fmt(goal,USD,9)==baseline['full']
        best=F(0);cut=F(0)
        seen=[];hit=[];sharp=[];first=None;where=[];attain=None
        for k,agg in enumerate(totals,2):
            assert cut<=best<=goal
            if best<goal or cut<goal:
                for pattern in partitions(bins,k):
                    contig=list(pattern)==sorted(pattern)
                    if not contig and best==goal:continue
                    groups=tuple(tuple(j for j,a in zip(bins,pattern) if a==i) for i in range(k))
                    assert min(map(len,groups))>0
                    if k==2:
                        lo,hi,d=project(r,groups[1])
                        val=binary(r,lo,hi,d)
                    elif k==n:val=goal
                    else:
                        val=joint(r,groups)
                        total['lp']+=1
                    assert 0<=val<=goal
                    if contig:cut=max(cut,val)
                    if val>best:
                        best=val
                        attain=''.join(str(v) for v in pattern)
                        if not first:first=attain
                    if cut==goal:break
            assert k<n or best==cut==goal
            if k==2:
                assert fmt(best,USD,9)==baseline['any'] and fmt(cut,USD,9)==baseline['cut']
            agg['n']+=1
            agg['hit']+=int(best>0);agg['cut_hit']+=int(cut>0)
            agg['sharp']+=int(best==goal);agg['cut_sharp']+=int(cut==goal)
            agg['volume']+=best;agg['ordered']+=cut
            agg['difference']+=int(best>cut)
            where.append(attain or '')
            seen.append(fmt(best,USD,9));hit.append(best>0);sharp.append(best==goal)
        records.append([period,*r.key,n,hit.index(True)+2,sharp.index(True)+2,first,*seen,*where])
        if len(records)%250==0:print(period,'processed',len(records),flush=True)
    assert not subset
    print(period,'distinct interior LPs',total['lp'],flush=True)
    summary=[]
    for k,y in enumerate(totals,2):
        z=[period,k,y['n'],y['hit'],y['cut_hit'],y['sharp'],y['cut_sharp'],y['difference'],
           fmt(y['volume'],USD,9),fmt(y['ordered'],USD,9)]
        print(*z,flush=True)
        summary.append(z)
    return records,summary

def main(folder,dest):
    out=Path(dest)
    d=[('period symbol flag band n_bins first_hit first_sharp witness '+
        'best2 best3 best4 best5 best6 best7 best8 opt2 opt3 opt4 opt5 opt6 opt7 opt8').split()]
    s=['period k n hit ordered_hit sharp ordered_sharp noncontiguous_gain best ordered'.split()]
    for f in files(folder):
        a,b=detail(f,out)
        d.extend(a)
        s.extend(b)
    for key,items in [('hierarchy',s),('hierarchy_cells',d)]:
        with (out/(key+'.csv')).open('w',encoding='ascii',newline='') as h:
            writer(h,lineterminator='\n').writerows(items)
if __name__=='__main__':main(*sys.argv[1:])

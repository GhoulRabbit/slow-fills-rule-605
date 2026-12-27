"""Exhaust all two-group partitions, contiguous or otherwise.
The left side G is a subset of the occupied bins. For each price subset,
enumerate all pairs of supporting lines on G and on its complement.
"""
import sys
from collections import Counter
from fractions import Fraction as F
from csv import writer
from pathlib import Path
from sources import L,H,cells,files
from exact import joint
from projections import projection,binary,DEN
from study import fmt,USD,U

def project(row,G):
    b=row.b
    g=[j for j in range(8) if b[j] and j in G]
    h=[j for j in range(8) if b[j] and j not in G]
    assert g and h
    d=sum(b[j] for j in g)
    e=sum(b[j] for j in h)
    lines=[]
    def cuts(indices,time,sgn):
        a=b0=0
        for j in (indices if sgn==1 else indices[::-1]):
            t=sgn*time[j]
            yield t,a*t-b0
            a+=b[j]
            b0+=b[j]*t
    for time,sgn in [(L,1),(H,-1)]:
        if sgn<0 and b[-1]:continue
        for u,z in cuts(h,time,sgn):
            for v,w in cuts(g,time,sgn):
                scale=DEN//(v-u)
                assert scale*(v-u)==DEN
                lines.append((sgn,u,z+w,scale))
    S=sum(row.q)
    M=sum(v*z for v,z in zip(row.q,row.m))
    M0=sum(v for v,z in zip(row.q,row.m) if not z)
    def interval(q,m,zeros):
        if not q:return (0,0)
        if q==S:return (d*DEN,d*DEN)
        a=max(q-e,0)*DEN
        c=min(q,d)*DEN
        for s,u,z,w in lines:
            B=(s*m+q-(zeros if s<0 else 0)-q*u+z)*w
            if w>0:c=min(c,B)
            else:a=max(a,B)
        return a,c
    lo=[];hi=[]
    # Sum the clipped lower moment budgets over each class subset.
    for v,m in zip(row.q,row.m):
        zeros=v if not m else 0
        x,y=interval(v,m*v,zeros)
        r,t=interval(S-v,M-m*v,M0-zeros)
        lo.append(max(x,d*DEN-t))
        hi.append(min(y,d*DEN-r))
    l=tuple(max(lo[j],d*DEN-sum(hi)+hi[j]) for j in range(3))
    u=tuple(min(hi[j],d*DEN-sum(lo)+lo[j]) for j in range(3))
    return l,u,d*DEN

def partitions(bins,k,first=0):
    if not bins:
        if first==k:yield ()
        return
    for j in range(min(first+1,k)):
        for tail in partitions(bins[1:],k,max(first,j+1)):
            yield (j,)+tail

def run(f,out):
    summary=Counter()
    details=[]
    period=f.stem[5:]
    for r in cells(f):
        bins=[k for k,v in enumerate(r.b) if v]
        if not r.q[2] or r.prices[1]<=r.prices[3]+1 or len(bins)<2:continue
        target=joint(r)
        if target==0:continue
        best=F(0);cut=F(0)
        for pattern in partitions(bins,2):
            G=[j for j,a in zip(bins,pattern) if a]
            lo,hi,d=project(r,G)
            v=binary(r,lo,hi,d)
            assert 0<=v<=target
            summary['tests']+=1
            if v>best:best,which=v,pattern
            if sorted(pattern)==list(pattern):
                assert (lo,hi)==projection(r,G[0])
                cut=max(cut,v)
        summary['full']+=target
        summary['cuts']+=cut
        summary['allpairs']+=best
        summary['gain']+=int(target>best)
        summary['only']+=int(best==0)
        summary['new']+=int(best>cut)
        summary['new_hit']+=int(best>0 and cut==0)
        details.append([period,*r.key,fmt(sum(r.q),U),fmt(target,USD,9),fmt(cut,USD,9),
                    fmt(best,USD,9),''.join(str(b+1) for b,p in zip(bins,which) if p) if best else '',
                    int(target>best),int(best==0)])
    keys='tests gain only new new_hit'.split()
    row=[period]+[summary[k] for k in keys]+[fmt(summary[k],USD,9) for k in ('full','cuts','allpairs')]
    print('partitions',row,flush=True)
    return row,details

def main(raw,out):
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    s=[];a=[]
    for f in files(raw):
        r,z=run(f,out)
        s.append(r);a.extend(z)
    for name,data,header in [
        ('arbitrary',s,'period tests full_increase full_only noncut_increase noncut_only all_floor cut_floor binary_floor'),
        ('arbitrary_cells',a,'period symbol flag band volume full cut any best_bins strictly_larger joint_only')]:
        with (out/(name+'.csv')).open('w',encoding='ascii',newline='') as h:
            writer(h,lineterminator='\n').writerows([header.split()]+data)
if __name__=='__main__':
    main(*sys.argv[1:])

"""Expanded primal audits, independent of the two-hinge formulas.

Six flow variables per occupied bin. Four dollar allocations per pool.
The exact rational simplex checks each primal/dual equality. The optional
SciPy pass solves rescaled systems with HiGHS.
"""
from itertools import chain
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from csv import DictReader,writer
import sys
from sources import cells,files,U,L,H
from study import fmt,USD
from projections import projection,events,binary,DEN,disclosure
from exact import Program,joint

def expand(r,groups,metric=None):
    p,r0,s,t=r.prices
    price=[2*p+1,max(0,2*r0-1),max(0,2*s-1),2*t+1]
    I,A,W=r.q;J,B,V=r.u
    lp=Program()
    bins=[j for j,v in enumerate(r.b) if v]
    # Six arcs in the order IJ IB IV AB AV WV.
    X={j:[lp.variable() for _ in range(6)] for j in bins}
    def pick(Q,classes,c=1):
        return [(X[j][a],c) for j in Q if j in X for a in classes]
    for j in bins:lp.row(pick([j],range(6)),r.b[j],True)
    for q,m,k in zip(r.q,r.m,[(0,1,2),(3,4),(5,)]):
        lp.row(pick(bins,k),q,True)
        if q:
            lp.row(sum((pick([j],k,L[j]) for j in bins),[]),q*(m+1))
            if not r.b[-1]:
                lp.row(sum((pick([j],k,-H[j]) for j in bins),[]),-q*max(0,m-1))
    for q,k in zip(r.u,[(0,),(1,3),(2,4,5)]):
        lp.row(pick(bins,k),q,True)
    if metric is not None:
        late,classes,sign=metric
        for v,c in pick(late,classes,sign):lp.c[v]+=c
        return lp
    sums=[[],[],[],[]]
    for g in groups:
        g=[j for j in g if j in X]
        if not g:continue
        y=[lp.variable() for _ in range(4)]
        lp.row([(y[2],1),(y[0],-1)],0)
        lp.row([(y[1],1),(y[3],-1)],0)
        for a,k in enumerate([(0,1,2),(5,),(0,),(2,4,5)]):
            sums[a].append((y[a],1))
            v=lp.variable(1)
            lp.row([(y[a],1),(v,-1)]+pick(g,k,-price[a]),0)
    for z,q,rate in zip(sums,(I,W,J,V),price):
        lp.row(z,q*rate,True)
    return lp

def hires(lp):
    from scipy.optimize import linprog,OptimizeWarning
    import numpy as np
    import warnings
    def rows(vec):
        A=np.zeros((len(vec),len(lp.c)))
        B=np.zeros(len(vec))
        for j,(a,y) in enumerate(vec):
            d=max(map(abs,a))
            if d==0:d=1
            A[j,:len(a)]=np.asarray(a,dtype=float)/d
            B[j]=y/d
        return A,B
    eq,Y=rows(lp.eq)
    ub,Z=rows(lp.ub)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",OptimizeWarning)
        ans=linprog(lp.c,ub,Z,eq,Y,method='highs',
                    options={'threads':1,'primal_feasibility_tolerance':1e-9,
                             'dual_feasibility_tolerance':1e-9})
    return ans

def check(f,out,scipy=False):
    period=f.stem[5:]
    with (out/'hierarchy_cells.csv').open(encoding='ascii') as h:
        data=[x for x in DictReader(h) if x['period']==period]
    sample={(x['symbol'],x['flag'],x['band']):x for z,x in enumerate(data)
            if z%43==0 or int(x['first_hit'])>2 or int(x['first_sharp'])>4}
    counts=Counter()
    errors=Counter()
    for index,r in enumerate(cells(f)):
        record=sample.pop(r.key,None)
        if not record and index%2429:continue
        counts['rows']+=1
        bins=[j for j,v in enumerate(r.b) if v]
        T=sum(r.b)
        k=min(bins[1:] or [4])
        if len(bins)>2:k=bins[len(bins)//2]
        lo,hi=projection(r,k)
        ref=events(r,k,lo,hi)
        late=list(range(k,8))
        for tag,columns,a,b in [('I',(0,1,2),1,2),('W',(5,),3,4),('V',(2,4,5),5,6),
                               ('R',(2,),7,8),('E',(2,),9,10)]:
            for sign,l in [(1,a),(-1,b)]:
                lp=expand(r,None,(late if tag!='E' else range(k),columns,sign))
                target=lp.solve()
                assert target*DEN==sign*ref[l],(r,tag,sign,target,F(ref[l],DEN))
                counts['time']+=1
                if scipy:
                    # Volumes scaled to one before solving.
                    lp.eq=[(x,F(y,T)) for x,y in lp.eq]
                    lp.ub=[(x,F(y,T)) for x,y in lp.ub]
                    res=hires(lp)
                    assert res.success,(r,res.message)
                    err=abs(res.fun-float(target/T))
                    assert err<1e-6,(r,err)
                    errors['time']=max(errors['time'],err)
        for groups,v in [([(j,) for j in bins],joint(r)),([range(k),late],binary(r,lo,hi,ref[0]))]:
            lp=expand(r,groups)
            target=lp.solve()
            assert v==target,(r.key,k,v,target)
            counts['money']+=1
            if scipy:
                # Rescale currency variables before the independent solve.
                n=6*len(bins)
                d=max(1,max(r.prices)*2+1)
                def scale(rows):
                    return [([z if j<n else z*d for j,z in enumerate(x)],F(y,T)) for x,y in rows]
                lp.eq=scale(lp.eq);lp.ub=scale(lp.ub)
                res=hires(lp)
                assert res.success,(r,res.message)
                err=abs(res.fun-float(target/(T*d)))
                assert err<1e-6,(r,err)
                errors['money']=max(errors['money'],err)
            if groups[0]==(bins[0],) and record:
                assert fmt(v,USD,9)==record['best8']
        if counts['rows']%25==0:print(period,dict(counts),flush=True)
    assert not sample
    print(period,'exact',dict(counts),'HiGHS errors',dict(errors),flush=True)

def design(out):
    with (out/'bands.csv').open(encoding='ascii') as f:
        data=list(DictReader(f))
    with (out/'design.csv').open(encoding='ascii') as f:
        choices=list(DictReader(f))
    with (out/'locations.csv').open(encoding='ascii') as f:
        points=list(DictReader(f))
    for row in choices:
        records=[z for z in data if z['period']==row['period']]
        x=[F(z['radius']) for z in records]
        a=[F(z['cumulative_I']) for z in records]
        k=int(row['k']);eta=int(row['noise'])
        # Independent min-max partition calculation. A group needs
        # a common real scalar or a common prefix. The spare group
        # receives only the anchor at zero.
        bits=(1<<len(x))-1
        F0={0:F(0)};F1={0:F(0)};A={0:F(0)}
        for m in range(1,bits+1):
            j=[i for i in range(len(x)) if m&(1<<i)]
            A[m]=max(x[i]/a[i] for i in j)
            F0[m]=max((abs(x[i]-x[l])+2*eta)/(a[i]+a[l]) for i in j for l in j)
            F1[m]=min(max((abs(x[i]-u)+eta)/a[i] for i in j) for u in x)
        for group,name in [(F0,'optimum_pct'),(F1,'single_pct')]:
            D=A.copy()
            for _ in range(k):
                new=D.copy()
                for m in range(1,bits+1):
                    g=m
                    while g:
                        new[m]=min(new[m],max(group[g],D[m^g]))
                        g=(g-1)&m
                D=new
            assert fmt(100*D[bits],1,9)==row[name]
            if name=='optimum_pct':
                loc=[]
                for u in points:
                    if not all(u[v]==row[v] for v in ('period','noise','k')):continue
                    v=int(u['right_index'])-1
                    z=F(int(u['weight_n']),int(u['weight_d']))
                    assert 0<=z<=1
                    loc.append(z*x[v]+(1-z)*(x[v-1] if v else 0))
                assert len(loc)==int(row['n_points'])<=k
                err=max(min([q]+[abs(q-y)+eta for y in loc])/b for q,b in zip(x,a))
                assert err==D[bits]
    print(len(choices),'noise/budget designs, two classes per design checked by subset DP')
if __name__=='__main__':
    folder,out=sys.argv[1:3]
    out=Path(out)
    for f in files(folder):check(f,out,'--scipy' in sys.argv)
    design(out)

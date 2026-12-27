"""Second formulation, dual prices, scalar score optimization and tests.

The empirical h <= 8 makes exact primal enumeration cheap. Instead of
enumerating six-dimensional hyperplanes, this script obtains prices from
one optimizer of that finite audit and then independently optimizes the
one-dimensional scores at those prices. It checks a second bound and
builds an ordered-up-then-down optimizer. It also exercises the sharp
families from the paper using integral rescalings.
"""
from types import SimpleNamespace
from collections import Counter
from itertools import combinations
from fractions import Fraction as F
from pathlib import Path
from csv import DictReader,writer
import sys
from sources import L,H,files,cells
from exact import Program,joint
from subsets import partitions
from study import fmt,USD

def prepare(row):
    p,r,s,t=row.prices
    rates=(2*p+1,max(0,2*r-1),max(0,2*s-1),2*t+1)
    clock=(L,None if row.b[-1] else H,
       [(q*max(m-1,0),q*(m+1)) for q,m in zip(row.q,row.m)])
    return rates,clock

def solve_prices(row,groups,rates,clock):
    p,r,s,t=rates
    lower,upper,bounds=clock
    assert r>t
    lp=Program()
    lam=lp.variable(-row.u[0])
    # For the segmented I cost, lambda in [0,s+t] suffices.
    lp.row([(lam,1)],s+t)
    prices=[]
    for i,q in enumerate(row.q):
        a,c=bounds[i]
        beta=[] if i==1 else [(lp.variable(q),1),(lp.variable(-q),-1)]
        h=lp.variable(c)
        m=lp.variable(-a) if upper is not None else None
        prices.append((beta,h,m))
    for G in groups:
        v=lp.variable()
        lp.row([(v,1)],1)
        for j in G:
            z=[(lp.variable(-row.b[j]),1),(lp.variable(row.b[j]),-1)]
            def bound(i,m,zv,zl,rhs):
                beta,h,w=prices[i]
                terms=beta+[(h,lower[j])]
                if w is not None:terms.append((w,-upper[j]))
                lp.row([(k,m*x) for k,x in z]+[(k,-m*x) for k,x in terms]+
                       [(v,-zv),(lam,-zl)],rhs)
            bound(1,1,-t,0,0)
            bound(2,1,r-t,0,0)
            bound(0,1,-t,0,0)
            bound(0,1,0,-1,max(0,s-p))
            if s>p:bound(0,s,-(s-p)*t,-p,0)
    value,x=lp.solve(point=True)
    z=x[lam]
    intercept=z*row.u[0]
    weights=[]
    for i,(beta,h,m) in enumerate(prices):
        a,c=bounds[i]
        y=sum(x[k]*s0 for k,s0 in beta)
        hl=x[h];mu=x[m] if m is not None else F(0)
        assert not (hl and mu)
        intercept-=row.q[i]*y+hl*c-mu*a
        weights.append([y+hl*l-(mu*upper[j] if m is not None else 0)
                        for j,l in enumerate(lower)])
    lines={}
    for j,b in enumerate(row.b):
        if not b:continue
        i,a,w=[u[j] for u in weights]
        terms=[(w,r-t),(a,-t),(i,-t),(i+max(0,s-p)-z,0)]
        if s>p:terms.append((i-F(p,s)*z,-F(s-p,s)*t))
        lines[j]=terms
    return -value,intercept,lines

def knots(lines):
    X={F(0),F(1)}
    for terms in lines.values():
        for (a,r),(b,s) in combinations(terms,2):
            if r==s:continue
            z=F(b-a,r-s)
            if 0<z<1:X.add(z)
    return sorted(X)

def score_dp(row,prices,k):
    value,c,lines=prices
    sites=knots(lines)
    V=[[min(a+r*q for a,r in terms) for terms in lines.values()] for q in sites]
    b=[row.b[j] for j in lines]
    n=len(sites)
    previous=[(sum(p*g for p,g in zip(b,x))+c,[j]) for j,x in enumerate(V)]
    result=max(previous)
    arcs={(i,j):sum(p*max(0,y-x) for p,x,y in zip(b,V[i],V[j]))
          for j in range(n) for i in range(j)}
    for size in range(2,min(k,n)+1):
        previous=[max([(previous[i][0]+arcs[i,j],previous[i][1]+[j])
                     for i in range(size-2,j)],default=None) for j in range(n)]
        result=max(result,max(previous[size-1:]))
    target,path=result
    z=0
    pattern=[]
    for h,(j,terms) in enumerate(lines.items()):
        w,m=terms[0]
        choice=0
        for g in range(1,len(path)):
            if min(a+r*sites[path[g]] for a,r in terms[1:])>=w+m*sites[path[g-1]]:
                choice=g
        assert V[path[choice]][h]==max(V[v][h] for v in path)
        z+=b[h]*V[path[choice]][h]
        pattern.append(choice)
    assert target==z+c
    assert all(y>=min(x,w) for x,y,w in combinations(pattern,3))
    return target,pattern,len(sites)

def unpack(row,pattern):
    pts=[j for j,b in enumerate(row.b) if b]
    assert len(pts)==len(pattern)
    return [tuple(j for j,z in zip(pts,pattern) if v==z) for v in sorted(set(pattern))]

def test(row,pattern,k,rates,clock):
    groups=unpack(row,pattern)
    val=joint(row,groups,rates,clock)
    prices=solve_prices(row,groups,rates,clock)
    assert val==prices[0],(row,k,val,prices)
    target,act,n=score_dp(row,prices,k)
    assert val==target,(row,k,val,target)
    assert joint(row,unpack(row,act),rates,clock)==val
    return val,act,n

def ordered_example():
    row=SimpleNamespace(b=[12]*3,q=(12,12,12),u=(3,3,30))
    rates=(1,3,1,2)
    clock=([0,1,2],[1,2,3],[(35,35),(1,1),(18,18)])
    assert joint(row,[(0,),(1,2)],rates,clock)==0
    assert joint(row,[(0,1),(2,)],rates,clock)==0
    v,pat,_=test(row,[0,1,0],2,rates,clock)
    assert v==6 and pat[0]<pat[1]>pat[2]
    print('Three unit bins, best contiguous 0, interval versus outside',v/12)

def separation(h):
    # Mass multiplier M makes all totals and clock budgets integral.
    M=16*h
    I=h*M//8;W=h*M//2-2;J=B=1;V=h*M-2
    A=h*M-I-W
    row=SimpleNamespace(b=[M]*h,q=(I,A,W),u=(J,B,V))
    rates=(1,2,1,1)
    L0=list(range(h))
    U0=list(range(1,h+1))
    S=sum(L0)*M
    timeW=S//2-2*(h-1)-h
    timeI=S//8+I//2
    timeA=S-S//8-timeW+A//2
    clock=(L0,U0,[(u,u) for u in (timeI,timeA,timeW)])
    z,act,n=test(row,list(range(h)),h,rates,clock)
    assert z/M==F(1,8*(h-1)) and len(set(act))==h
    for i,j in combinations(range(h),2):
        groups=[(i,j)]+[(k,) for k in range(h) if k not in (i,j)]
        assert joint(row,groups,rates,clock)==0
    print('h',h,'score',z/M,'knots',n,'all',h*(h-1)//2,'merges zero',flush=True)

def sample(f,out):
    month=f.stem[5:]
    with (out/'hierarchy_cells.csv').open(encoding='ascii') as h:
        inputs=[x for x in DictReader(h) if x['period']==month]
    rows={}
    # Every cell whose optimum needs three or more groups for detection,
    # every cell needing at least four groups for the sharp amount, and
    # a systematic sample over all positive cells.
    sample=[x for z,x in enumerate(inputs) if z%17==0 or int(x['first_hit'])>=3 or int(x['first_sharp'])>=4]
    rows={(x['symbol'],x['flag'],x['band']):x for x in sample}
    ans=[]
    for r in cells(f):
        if r.key not in rows:continue
        q=rows.pop(r.key)
        for k in range(int(q['first_hit']),int(q['first_sharp'])+1):
            val,pat,m=test(r,q['opt'+str(k)],k,*prepare(r))
            assert fmt(val,USD,9)==q['best'+str(k)]
            ans.append([month,*r.key,k,''.join(map(str,pat)),m,val.numerator,val.denominator])
    assert not rows
    print(month,'price checks',len(ans),'rows',len(sample))
    return ans
if __name__=='__main__':
    ordered_example()
    for n in range(2,9):separation(n)
    if len(sys.argv)==3:
        out=Path(sys.argv[2])
        a=['period symbol flag band k pattern sites numerator denominator'.split()]
        for f in files(sys.argv[1]):a.extend(sample(f,out))
        with (out/'score.csv').open('w',newline='',encoding='ascii') as g:
            writer(g,lineterminator='\n').writerows(a)

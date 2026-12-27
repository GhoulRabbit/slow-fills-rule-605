"""Intersect the rounded effective-spread identity with the two-price model.

N = first (NBBO) net amount, N' = second (displayed) net amount, S =
quoted spread total, E = effective spread total. All monetary values in
this module are scaled by 4 * 10^12 so halving preserves integers.
"""
import sys
from pathlib import Path
from collections import Counter
from csv import writer
from sources import cells,files,U
from study import fmt,USD,money
from exact import Program

def envelope(r):
    I,A,W=r.q;J,B,V=r.u;T=sum(r.q)
    p,a,s,t=r.prices
    def line(q,x):return (2*q*max(0,2*x-1),2*q*(2*x+1))
    G,H=line(I,p);L,M=line(W,a);g,h=line(J,s);l,m=line(V,t)
    s0,s1=line(T,r.quote)
    e0,e1=2*T*(2*r.eff-1),2*T*(2*r.eff+1)
    raw_l=max(G,g)-min(M,m)
    raw_u=H-L
    n0=max(raw_l,(s0-e1)//2)
    n1=min(raw_u,(s1-e0)//2)
    if n0>n1:return 'empty',None
    if n0==n1 and not(raw_l==raw_u and s0-e1<2*n0<s1-e0):
        return 'boundary',None
    K=max(0,G-h,l-M)
    R=min(H,h)-max(L,l)
    # The best effective obligation is smallest at the width switch,
    # clipped to the allowed interval for N.
    x=max(n0,min(n1,(s1-e1)//2))
    S=min(s1,2*x+e1)
    assert s0<=S<=s1
    cost=max(0,K-S,x-R-S)
    newmin=g-m;newmax=min(R,n1-K)
    netclipmin=max(newmin,x-S)
    assert n0<=n1 and newmin<=newmax
    return 'strict',(n0,n1,newmin,newmax,cost,netclipmin)

def direct(r):
    I,A,W=r.q;J,B,V=r.u;T=sum(r.q)
    p,a,s,t=r.prices
    y=[]
    for goal in range(6):
        lp=Program()
        # Add a common offset to effective spreads by moving its bounds to the RHS.
        G,L,g,l,Q=[lp.variable() for _ in range(5)]
        for i,z,q in zip((G,L,g,l,Q),(p,a,s,t,r.quote),(I,W,J,V,T)):
            lp.row([(i,-1)],-2*q*max(0,2*z-1))
            lp.row([(i,1)],2*q*(2*z+1))
        lp.row([(g,1),(G,-1)],0)
        lp.row([(L,1),(l,-1)],0)
        for sign in (1,-1):
            lp.row([(Q,sign),(G,-2*sign),(L,2*sign)],2*T*(1+sign*2*r.eff))
        if goal<=3:
            u,v=(G,L) if goal<2 else (g,l)
            lp.c[u]=(-1)**goal
            lp.c[v]=-lp.c[u]
            y.append(lp.solve()*lp.c[u])
        elif goal==4:
            v=lp.variable(1)
            lp.row([(v,-1),(G,1),(L,-1),(g,-1),(l,1),(Q,-1)],0)
            y.append(lp.solve())
        else:
            plus=lp.variable(1);minus=lp.variable(-1)
            for args in [[(g,1),(l,-1)],[(G,1),(L,-1),(Q,-1)]]:
                lp.row([(plus,-1),(minus,1)]+args,0)
            y.append(lp.solve())
    return tuple(y)

def test(f):
    month=f.stem[5:]
    totals={x:Counter() for x in ('all','volume','common','common_cap')}
    counts=Counter()
    for i,r in enumerate(cells(f)):
        a=money(r)
        flag,b=envelope(r)
        counts[flag]+=1
        if b is None:continue
        if i%503==0 or a['gain_out'] or a['loss_out']:
            z=direct(r)
            assert z==b,(r,b,z)
            counts['direct']+=6
        assert b[4]>=2*a['over']
        C=Counter(n=1,T=a['T'],I=a['I'],low=a['low'],high=a['high'],
            n0=b[0],n1=b[1],d0=b[2],d1=b[3],over=b[4],clip=b[5],
            forced=int(b[4]>0),mass=a['T']*int(b[4]>0))
        for label,v in totals.items():
            if label in ('volume','common','common_cap') and a['covered_fail']:continue
            if label in ('common','common_cap') and a['spread_fail']:continue
            if label=='common_cap' and b[4]:continue
            v.update(C)
    print(month,dict(counts),flush=True)
    out=[]
    for tag,z in totals.items():
        out.append([month,tag,counts['empty'],counts['boundary'],z['n'],z['forced']]+
            [fmt(z[k],U) for k in ('T','I','low','high','mass')]+
            [fmt(z[k],2*USD) for k in ('n0','n1','d0','d1','over','clip')])
    return out

if __name__=='__main__':
    out=Path(sys.argv[2])
    z=['period group empty boundary strict_rows over_rows shares I low high affected old_lo old_hi new_lo new_hi excess net_clipped_lo'.split()]
    for f in files(sys.argv[1]):z.extend(test(f))
    with (out/'spread.csv').open('w',encoding='ascii',newline='') as h:
        writer(h,lineterminator='\n').writerows(z)

"""Exact one-horizon projections, binary pressure and disclosure design."""
from fractions import Fraction as F
from math import lcm
from sources import L,H
# A single integer denominator covers all breakpoints of the hinge envelopes.
DEN=lcm(*(b-a for S in (L,H[:-1]) for a in S for b in S if a<b))

def projection(row,k):
    b=row.b
    E,D=sum(b[:k]),sum(b[k:])
    if not D or not E:
        u=tuple(q*DEN if not E else 0 for q in row.q)
        return u,u
    ll=[(L[i],sum(b[j]*(L[i]-L[j]) for j in range(i))) for i in range(k) if b[i]]
    lr=[(L[i],sum(b[j]*(L[i]-L[j]) for j in range(k,i))) for i in range(k,8) if b[i]]
    lower=[(l,p+r,DEN//(m-l)) for l,p in ll for m,r in lr]
    upper=[]
    if not b[-1]:
        ul=[(H[i],sum(b[j]*(H[j]-H[i]) for j in range(i+1,k))) for i in range(k) if b[i]]
        ur=[(H[i],sum(b[j]*(H[j]-H[i]) for j in range(i+1,8))) for i in range(k,8) if b[i]]
        upper=[(u,p+r,DEN//(v-u)) for u,p in ul for v,r in ur]
    memo={}
    def interval(q,a,c):
        h=(q,a,c)
        if h in memo:return memo[h]
        l=max(0,q-E)*DEN
        r=min(q,D)*DEN
        for x,z,d in lower:r=min(r,(c-q*x+z)*d)
        for x,z,d in upper:l=max(l,(a-q*x-z)*d)
        assert l<=r
        memo[h]=(l,r)
        return l,r
    A=[max(0,m-1)*q for m,q in zip(row.m,row.q)]
    B=[(m+1)*q for m,q in zip(row.m,row.q)]
    a,b=sum(A),sum(B)
    lo=[];hi=[]
    for q,x,z in zip(row.q,A,B):
        l,r=interval(q,x,z)
        u,v=interval(D+E-q,a-x,b-z)
        lo.append(max(l,D*DEN-v))
        hi.append(min(r,D*DEN-u))
    lower=tuple(max(l,D*DEN-sum(hi)+hi[i]) for i,l in enumerate(lo))
    upper=tuple(min(r,D*DEN-sum(lo)+lo[i]) for i,r in enumerate(hi))
    assert all(l<=r for l,r in zip(lower,upper))
    assert lower[1]<=D*DEN-lower[0]-upper[2]<=upper[1]
    assert lower[1]<=D*DEN-upper[0]-lower[2]<=upper[1]
    return lower,upper

def binary(row,lo,hi,d):
    """In half trillionths of a dollar. The amount endpoints are favorable
    to equal bin means at the two benchmarks. Counts carry DEN here."""
    if not d or d==sum(row.q)*DEN:return F(0)
    p,r,s,t=row.prices
    p,r,s,t=2*p+1,max(0,2*r-1),max(0,2*s-1),2*t+1
    if not row.q[2] or r<=t:return F(0)
    I,A,W=[v*DEN for v in row.q]
    J=row.u[0]*DEN
    def pressure(i,w,v):
        base=r*w-t*v
        x=max(0,base+t*max(0,J-(I-i)))
        if s<=p:return F(x,DEN)
        y=max(0,s*base+t*max(0,s*J-p*(I-i)))
        return F(min(s,t)*y+max(0,t-s)*s*x,t*s*DEN)
    a=pressure(max(lo[0],d-lo[2]-hi[1]),lo[2],d)
    E=I+A+W-d
    z=pressure(max(I-hi[0],E-(W-hi[2])-(A-lo[1])),W-hi[2],E)
    assert not a or not z
    return a+z

def events(row,k,lo,hi):
    """Return integer counts at a common scale of DEN * 10^6 per share."""
    I,A,W=(v*DEN for v in row.q)
    J,B,V=(v*DEN for v in row.u)
    d=sum(row.b[k:])*DEN
    e=I+A+W-d
    u,v=max(0,I-B-J),min(I-J,V-W)
    i,a,w=lo
    h,_,z=hi
    lR=max(0,u-I+i)
    hR=min(v,h)
    lE=max(0,u-h)
    hE=min(v,I-i)
    lV=max(w,V-e+max(0,J-h))
    hV=min(z+V-W,d-max(0,J-I+i))
    assert 0<=lV<=hV<=d and 0<=lR<=hR<=hV
    assert lE<=hE and u<=lR+hE<=v and u<=hR+lE<=v
    return (d,i,h,w,z,lV,hV,lR,hR,lE,hE)

def cover(x,a,e,eta,discrete=False):
    """Minimum measurements at proposed error e, through interval stabbing.
    x contains the uncertainty radii of cumulative targets.
    a contains the positive normalizing denominators of the targets."""
    intervals=[]
    for j,(v,b) in enumerate(zip(x,a)):
        if v<=b*e:continue
        if b*e<eta:return None
        r=b*e-eta
        intervals.append((v+r,v-r,j))
    points=[]
    for right,left,j in sorted(intervals):
        if points and points[-1]>=left:continue
        points.append(max(v for v in x if v<=right) if discrete else right)
    return points

def disclosure(x,a,k,eta=0,discrete=False):
    """Smallest relative radius and its disclosure locations, exactly."""
    assert len(x)==len(a) and all(z>0 for z in a)
    assert x==sorted(x)
    candidates={F(0)}
    for i,(u,b) in enumerate(zip(x,a)):
        candidates.update((F(u,b),F(eta,b)))
        for j,(v,c) in enumerate(zip(x,a)):
            if discrete:candidates.add(F(abs(u-v)+eta,b))
            elif j<i:candidates.add(F(u-v+2*eta,b+c))
    for e in sorted(candidates):
        z=cover(x,a,e,eta,discrete)
        if z is not None and len(z)<=k:
            return e,z
    raise AssertionError('candidate set exhausted')

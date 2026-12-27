"""Small exact LPs for the common allocation across all timing bins.
A certificate is checked against the original equalities and inequalities.
This generalizes the integer tableau in the v1 replication (audit.py).
"""
from fractions import Fraction
from math import gcd
from sources import L,H

class Program:
    def __init__(self):
        self.eq=[]
        self.ub=[]
        self.c=[]
    def variable(self,cost=0):
        self.c.append(cost)
        return len(self.c)-1
    def row(self,coeffs,limit,eq=False):
        v=[0]*len(self.c)
        for j,a in coeffs:v[j]+=a
        g=abs(limit)
        for a in v:g=gcd(g,a)
        if not g:return
        (self.eq if eq else self.ub).append(([a//g for a in v],limit//g))
    def solve(self,point=False):
        n=len(self.c)
        A=self.eq+self.ub
        m=len(A)
        size=n+len(self.ub)
        tab=[]
        basis=[]
        sign=[]
        for i,(row,b) in enumerate(A):
            s=1 if b>=0 else -1
            sign.append(s)
            col=i-len(self.eq)
            slack=[s*int(j==col) for j in range(len(self.ub))]
            tab.append([s*v for v in row]+[0]*(n-len(row))+slack+
                       [int(i==j) for j in range(m)]+[abs(b)])
            basis.append(n+col if col>=0 and s>0 else size+i)
        den=1
        def pivot(i,k):
            nonlocal den
            p=tab[i]
            t=p[k]
            assert t
            for j,r in enumerate(tab):
                if i==j:continue
                a=r[k]
                if a:
                    tab[j]=[(x*t-a*y)//den for x,y in zip(r,p)]
                elif t!=den:
                    tab[j]=[x*t//den for x in r]
            if t<0:
                for j,r in enumerate(tab):tab[j]=[-x for x in r]
            den=abs(t)
            basis[i]=k

        def optimize(c):
            # Bland's entering and leaving rules in the two phases.
            for _ in range(5000):
                pos=[(c[j],r) for j,r in zip(basis,tab) if c[j]]
                k=next((k for k,v in enumerate(c) if den*v<sum(a*r[k] for a,r in pos)),None)
                if k is None:return
                i=None
                for j,r in enumerate(tab):
                    if r[k]<=0:continue
                    if i is None:i=j;continue
                    delta=r[-1]*tab[i][k]-tab[i][-1]*r[k]
                    if delta<0 or (not delta and basis[j]<basis[i]):i=j
                assert i is not None
                pivot(i,k)
            raise RuntimeError('Pivot limit')

        phase=[0]*size+[1]*m
        # The last m columns keep a copy of the initial identity for
        # dual recovery. They cannot enter in the second phase.
        optimize(phase)
        for i in range(m-1,-1,-1):
            if basis[i]<size:continue
            assert tab[i][-1]==0,'infeasible exact program'
            k=next((k for k in range(size) if tab[i][k]),None)
            if k is None:
                tab.pop(i)
                basis.pop(i)
            else:pivot(i,k)
        c=self.c+[0]*len(self.ub)
        optimize(c)
        x=[0]*n
        for i,j in enumerate(basis):
            if j<n:x[j]=tab[i][-1]
        y=[s*sum(c[k]*r[size+j] for k,r in zip(basis,tab)) for j,s in enumerate(sign)]
        assert all(v>=0 for v in x) and all(v<=0 for v in y[len(self.eq):])
        dual=[0]*n
        for i,(a,b) in enumerate(A):
            slack=b*den-sum(v*w for v,w in zip(a,x))
            assert slack>=0 and (i>=len(self.eq) or not slack)
            for j,v in enumerate(a):dual[j]+=y[i]*v
        assert all(v<=w*den for v,w in zip(dual,self.c))
        obj=sum(v*w for v,w in zip(x,self.c))
        assert obj==sum(v*b for v,(_,b) in zip(y,A))
        if point:return Fraction(obj,den),[Fraction(v,den) for v in x]
        return Fraction(obj,den)

def joint(row,groups=None,rates=None,clock=None):
    """Sharp variation floor. Units are half trillionths of a dollar.
    Assign NBBO shares to all occupied bins. A group can pool several bins.
    Choose J shares from the I shares, paying both positive-part penalties.
    """
    if rates is None:
        p,r,s,t=row.prices
        p,r,s,t=2*p+1,max(2*r-1,0),max(2*s-1,0),2*t+1
    else:p,r,s,t=rates
    if clock is None:
        bounds=[(q*max(0,m-1),q*(m+1)) for q,m in zip(row.q,row.m)]
        lower,upper=L,None if row.b[-1] else H
    else:lower,upper,bounds=clock
    I,A,W=row.q
    J,B,V=row.u
    b=row.b
    bins=[k for k,v in enumerate(b) if v]
    if W==0 or r<=t or len(bins)==1:return Fraction(0)
    if groups is None:groups=[(j,) for j in bins]
    assert sorted(j for g in groups for j in g if b[j])==bins
    lp=Program()
    xi={k:lp.variable() for k in bins}
    xw={k:lp.variable() for k in bins}
    for k in bins:lp.row([(xi[k],1),(xw[k],1)],b[k])
    for arr,q in [(xi,I),(xw,W)]:
        lp.row([(arr[k],1) for k in bins],q,True)
    for v,(q,(low,high)) in enumerate(zip(row.q,bounds)):
        if not q:continue
        for a,sign,target in ((lower,1,high),(upper,-1,-low)):
            if a is None:continue
            vals=[]
            for k in bins:
                coef=sign*a[k]
                if v==1:
                    target-=coef*b[k]
                    vals.extend(((xi[k],-coef),(xw[k],-coef)))
                else:vals.append(((xi[k] if v==0 else xw[k]),coef))
            lp.row(vals,target)
    free=J>0 and I>J and s>p
    # If s<=p there is still a J-capacity constraint across bins.
    z=[]
    for G in groups:
        g=[k for k in G if b[k]]
        if not g:continue
        loss=lp.variable(1)
        vals=[(xw[k],r) for k in g]+[(loss,-1)]
        if J>0:
            if I==J:
                vals+=[(xi[k],t) for k in g]
            else:
                j=lp.variable()
                z.append(j)
                lp.row([(j,1)]+[(xi[k],-1) for k in g],0)
                vals.append((j,t))
                if free:
                    gain=lp.variable(1)
                    lp.row([(j,s),(gain,-1)]+[(xi[k],-p) for k in g],0)
        lp.row(vals,t*sum(b[k] for k in g))
    if z:lp.row([(j,1) for j in z],J,True)
    return lp.solve()

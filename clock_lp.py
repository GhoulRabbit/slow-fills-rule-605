"""Independent LP check for conditional-clock stress at one cutoff.

Variables are unmarked and marked share volumes in all class x time cells.
No ordered-bin costs or subset formulas enter the reference LP. The scale
is one unit for all shares of a reporting cell. See REPLICATION.md.
"""
from pathlib import Path
import argparse
import itertools
import numpy as np
from scipy.optimize import linprog
from clocks import Envelope, reports, DAY
from bounds import L, EPS

def lp(b,q,m,ell,H,k,eta,model,dt):
    h = len(b)
    # [0] unmarked, [1] marked. Index by (flag,class,bin).
    eye = np.eye(6*h).reshape(2,3,h,6*h)
    d = q*eta
    rhs = np.r_[q-d, d, b[:-1]]
    eq = np.vstack([eye.sum(axis=2).reshape(6,-1),eye.sum(axis=(0,1))[:-1]])
    u = np.r_[ell[1:], H]
    # The reported row total can vary over an interval. Its left endpoint is
    # zero on marked mass. The right is H or the actual bin's upper endpoint.
    mins = np.einsum('i,siv->sv',ell,eye[0])
    maxs = np.einsum('i,siv->sv',u,eye[0])
    if model=='replace':
        maxs += H*eye[1].sum(axis=1)
    else:
        maxs += np.einsum('i,siv->sv',u,eye[1])
    a = np.vstack([mins,-maxs])
    z = np.r_[q*(m+dt), -q*np.maximum(0.,m-dt)]
    # Normalize large rows without discarding short-duration coefficients.
    scales = np.sqrt(np.maximum(1.,np.max(np.abs(a),axis=1)))
    a /= scales[:,None]
    z /= scales
    y = eye[:,:,k:].sum(axis=(0,2))
    def solve(weights):
        obj = np.asarray(weights)@y
        res = linprog(obj,A_ub=a,b_ub=z,A_eq=eq,b_eq=rhs,bounds=(0,None),
                      method='highs-ds', options={'dual_feasibility_tolerance':1e-9,
                                                 'primal_feasibility_tolerance':1e-9})
        if not res.success:
            raise ArithmeticError((res.message,b,q,m,eta,k,model))
        return res.fun
    return solve

def check(sample):
    b,q,m,ell,H,k,eta,dt = sample
    T = sum(q)
    q,b=q/T,b/T
    env=Envelope(k,b[None,:],q[None,:],m[None,:],lower=ell,cap=H,dt=dt)
    worst=0.
    runs=0
    for model in ('under','replace'):
        solve = lp(b,q,m,ell,H,k,eta,model,dt)
        lo,hi = env.projected(eta,model)
        lo,hi = lo[0],hi[0]
        tests=[]
        for i,e in enumerate(np.eye(3)):
            tests.extend([(e,lo[i]),(-e,-hi[i])])
        # All six opposite corners, in both directions. Arbitrary linear
        # objectives attain a vertex with a specified min and max class.
        for i,j in itertools.permutations(range(3),2):
            w = np.eye(3)[i]-np.eye(3)[j]
            tests.append((w,lo[i]-hi[j]))
        for w,v in tests:
            got = solve(w)
            err = abs(got-v)
            if err>2e-7: raise AssertionError((got,v,w,model,sample))
            worst=max(worst,err)
            runs+=1
    return worst,runs

def artificial(rng):
    # Opening example, no errors, total replacement, one empty class,
    # coincident moments, all mass on one side, distinct class allowances.
    for eta in (0.,.01,1.,np.array([.1,0.,.8])):
        yield (np.array([1.,.2,1.8]),np.ones(3),np.array([.6,1.4,2.2]),
               np.array([0.,1.,2.]),6.,1,eta,0.)
    for b in ([1.,0.],[0.,1.],[.3,.7]):
        m=.5+b[1]
        yield (np.array(b),np.array([1.,0.,0.]),np.array([m,0.,0.]),
               np.array([0.,1.]),2.,1,.5,0.)
    for t in range(57):
        h = int(rng.integers(2,10))
        k = int(rng.integers(1,h))
        endpoints = np.r_[0.,np.cumsum(rng.uniform(.05,8.,h))]
        x = rng.integers(1,150,(3,h)).astype(float)
        if t%3==1:x[rng.random(x.shape)<.45]=0
        if t%4==2:x[rng.integers(0,3)]=0
        if t%5==3:x[:,rng.integers(0,h)]=0
        if not x.any():x[0,0]=1
        q,b=x.sum(1),x.sum(0)
        times=rng.uniform(endpoints[:-1],endpoints[1:],x.shape)
        m=(times*x).sum(1)/np.where(q==0,1.,q)
        eta=(rng.random(),np.array([0.,1.,.05]),rng.random(3))[t%3]
        yield b,q,m,endpoints[:-1],endpoints[-1],k,eta,[0.,.25][t%2]

def observed(raw,rng):
    for name,_,data in reports(raw):
        d = data[(data[:,4:8].sum(1)>0)&(data[:,:4].sum(1)>0)&
                 ((data[:,8:11]>0).sum(1)>=2)]
        selected=[]
        # Force examples with and without the nominally open time bin.
        for block in (d[d[:,7]==0],d[d[:,7]>0]):
            selected.extend(block[rng.choice(len(block),size=8,replace=False)])
        for i,r in enumerate(selected):
            eta=[0.,1.e-5,.01,.1,.5,1.,np.array([0.,.07,.03]),rng.random(3)][i%8]
            yield r[:8],r[8:11],r[11:14],L,DAY,4,eta,EPS

def main():
    if not __debug__:raise RuntimeError('Run without -O')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('raw',type=Path)
    args=parser.parse_args()
    rng=np.random.default_rng(320115)
    for group,samples in [('synthetic',artificial(rng)),('IBBD',observed(args.raw,rng))]:
        n=runs=0; worst=0.
        for sample in samples:
            err,r=check(sample)
            worst=max(worst,err)
            runs+=r;n+=1
        assert n=={'synthetic':64,'IBBD':48}[group]
        print(group,n,'cells',runs,'LP objectives',
              f'maximum normalized absolute gap {worst:.4g}',flush=True)
    print('The error limit is 2e-7 of each cell volume. All checks passed.')

if __name__=='__main__':main()

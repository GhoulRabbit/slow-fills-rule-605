"""Sharp late-share sets for three price classes. Times are in milliseconds.
Columns of q and m are improved, at quote and outside, in that order.
All masses are share counts. The last time interval is open-ended.
"""
import numpy as np

L = np.array([0., .1, 1., 10., 1_000., 10_000., 30_000., 300_000.])
EPS = .0000005

def six(a):
    """Singletons and their complements, in matching order."""
    x,y,z = a.T
    return np.column_stack((x,y,z,y+z,x+z,x+y))

def others(a):
    return six(a)[:,3:]

def joint(k,b,q,m, *, lower=L, cap=None, dt=EPS, dq=0.0, details=False):
    """Tight marginal ranges for the mass in bins k and higher.

    Exact displayed masses by default. dt is the error radius on each mean.
    dq>0 returns a conservative outer set with uncertain counts. A zero price
    row stays empty. All eight time-bin counts can vary, including zeros.
    Inputs must correspond to nonempty feasible reports. For the unbounded
    final bin, interpret the endpoints as closure bounds under the strict
    feasibility condition in the paper. A finite cap must give positive width.
    """
    l = np.asarray(lower,dtype=float)
    h = len(l)
    assert 0<k<h and np.all(np.diff(l)>0)
    if cap is not None and (not np.isfinite(cap) or cap <= l[-1]):
        raise ValueError("A finite cap must exceed the final lower endpoint")
    u = np.r_[l[1:],cap if cap is not None else l[-1]]
    bl,bu = np.maximum(b-dq,0), b+dq
    ql,qu = np.maximum(q-dq,0), q+dq*(q>0)
    ehi = bu[:,:k].sum(1)[:,None]
    dlow = bl[:,k:].sum(1)[:,None]
    dhigh = bu[:,k:].sum(1)[:,None]
    vmin,vmax = six(ql),six(qu)
    mlo = six(ql*np.maximum(m-dt,0))
    mhi = six(qu*(m+dt))
    a = np.maximum(0,vmin-ehi)
    c = np.minimum(vmax,dhigh)
    free_lower,free_upper = a[:,:3].copy(), c[:,:3].copy()
    jlast = h if cap is not None else h-1
    for i in range(k):
        le = (bu[:,:i]*(l[i]-l[:i])).sum(1)
        ue = (bu[:,i+1:k]*(u[i+1:k]-u[i])).sum(1)
        for j in range(k,h):
            ld = (bu[:,k:j]*(l[j]-l[k:j])).sum(1)
            r = (mhi-l[i]*vmin+(le+ld)[:,None])/(l[j]-l[i])
            c = np.minimum(c,r)
            if j<jlast and (not dq or cap is not None):
                ud = (bu[:,j+1:jlast]*(u[j+1:jlast]-u[j])).sum(1)
                r = (mlo-u[i]*vmax-(ue+ud)[:,None])/(u[j]-u[i])
                a = np.maximum(a,r)
    if cap is None:
        # Positive mass arbitrarily far out permits any finite upper moment.
        mask = bu[:,-1]>0
        a[mask] = np.maximum(0,vmin[mask]-ehi[mask])
    lo = np.maximum(a[:,:3], dlow-c[:,3:])
    hi = np.minimum(c[:,:3], dhigh-a[:,3:])
    bot = np.maximum(lo, dlow-others(hi))
    top = np.minimum(hi, dhigh-others(lo))
    # Only snap finite precision residues at the edges.
    tol = 4e-7+1e-12*qu.sum(1)[:,None]
    if np.any(bot>top+tol):
        raise ValueError('infeasible price/latency moments')
    bot,top = np.maximum(0,bot),np.minimum(qu,np.maximum(0,top))
    bot = np.minimum(bot,top)
    if details:
        return bot,top,free_lower,free_upper,lo,hi
    return bot,top

def fraction(y,v,g):
    """Fraction of a price-class dollar total in late executions."""
    r = np.divide(y,v,out=np.zeros_like(y,dtype=float),where=v>0)
    r = np.clip(r,0,1)
    if np.isinf(g): return (r>0).astype(float)
    if g==0: return (r==1).astype(float)
    return (g*r)/(1-r+g*r)

def money(q,price,bot,top,g, *, dq=0.0, da=0.0):
    """Late net shortfall. price is a two-column array of positive amounts,
    improvement and outside-quote shortfall in dollars per share.
    Use da and dq to form a conservative outer interval for rounding.
    """
    assert np.isfinite(g) and g>=1
    idx=[0,2]
    v = q[:,idx]
    qh,ql = v+dq*(v>0),np.maximum(v-dq,0)
    if np.any((v>0)&(ql==0)):raise ValueError('dq too large')
    low = ql*np.maximum(price-da,0)*fraction(bot[:,idx],qh,1/g)
    high = qh*(price+da)*fraction(top[:,idx],ql,g)
    return low[:,1]-high[:,0],high[:,1]-low[:,0]

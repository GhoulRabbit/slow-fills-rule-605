"""Stress the conditional clocks at an exact histogram, per-class masses and dollars.

At most eta of each price class in each cell may have a wait in the
price-class mean different from its wait in the histogram. A cap H bounds
actual waits. The 'replace' model also caps replacement values at H.
'under' permits any replacement between zero and that share's actual wait.
Units are shares, milliseconds and dollars. Run without Python -O.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import numpy as np
from bounds import L, EPS, joint, money, others, six
from extract import read

BASE = Path(__file__).resolve().parent
DAY = 86_400_000.
GRID = (0., .000001, .00001, .0001, .001, .005, .01, .02, .05, .10, .25, .5, 1.)

class Envelope:
    """Precompute the ordered-bin terms for reuse at many contamination levels."""
    def __init__(self, k, b, q, m, *, lower=L, cap=DAY, dt=EPS):
        l = np.asarray(lower, dtype=float)
        assert 0 < k < len(l) and np.all(np.diff(l)>0) and l[0]==0.
        assert np.isfinite(cap) and cap > l[-1] and dt>=0
        assert q.shape == m.shape == (len(b), 3) and b.shape[1]==len(l)
        assert np.all(b>=0) and np.all(q>=0) and np.all((m>=0)|(q==0))
        assert np.allclose(b.sum(1), q.sum(1), rtol=1e-12, atol=1e-8)
        self.q = q
        self.H = cap
        self.alpha = q*np.maximum(0., m-dt)
        self.beta = q*(m+dt)
        self.D = b[:,k:].sum(1)[:,None]
        self.base_a = np.maximum(0., six(q)-b[:,:k].sum(1)[:,None])
        self.base_c = np.minimum(six(q),self.D)
        self.tol = 5e-7+1e-11*q.sum(1)[:,None]
        u = np.r_[l[1:], cap]
        self.pairs = []
        for i in range(k):
            for j in range(k,len(l)):
                p = (b[:,:k]*np.maximum(l[i]-l[:k],0.)).sum(1)
                p += (b[:,k:]*np.maximum(l[j]-l[k:],0.)).sum(1)
                r = (b[:,:k]*np.maximum(u[:k]-u[i],0.)).sum(1)
                r += (b[:,k:]*np.maximum(u[k:]-u[j],0.)).sum(1)
                self.pairs.append((l[i],l[j],p[:,None],u[i],u[j],r[:,None]))

    def projected(self, eta, model='replace'):
        eta = np.asarray(eta, dtype=float)
        assert np.all((0<=eta)&(eta<=1)) and model in ('under','replace')
        # d is the marked volume. Padding the set with clean shares is allowed.
        d = eta*self.q
        c = self.q-d
        ds = six(d)
        if model=='under':
            upper_mass, lower_need = self.q, self.alpha
        else:
            upper_mass, lower_need = c, self.alpha-self.H*d
        us = six(upper_mass)
        a, high = self.base_a.copy(), self.base_c.copy()
        for le, ld, P, ue, ud, R in self.pairs:
            # Base deficit first, then the extra cost of making clean shares late.
            z = self.beta-le*c
            slack = P-np.maximum(-z,0.).sum(1)[:,None]
            assert np.all(slack/(ld-le)>=-self.tol)
            high = np.minimum(high,ds+(slack+six(np.maximum(z,0.)))/(ld-le))
            # Same calculation, starting with all clean shares late and
            # measuring the cost of transferring them to the early group.
            z = ud*upper_mass-lower_need
            slack = R-np.maximum(-z,0.).sum(1)[:,None]
            assert np.all(slack/(ud-ue)>=-self.tol)
            a = np.maximum(a,us-(slack+six(np.maximum(z,0.)))/(ud-ue))
        lo = np.maximum(a[:,:3],self.D-high[:,3:])
        hi = np.minimum(high[:,:3],self.D-a[:,3:])
        lower = np.maximum(lo,self.D-others(hi))
        upper = np.minimum(hi,self.D-others(lo))
        assert np.all(lower<=upper+self.tol)
        lower = np.clip(lower,0.,self.q)
        upper = np.maximum(lower,np.clip(upper,0.,self.q))
        for i,w in [(lower[:,0],upper[:,2]),(upper[:,0],lower[:,2])]:
            a = self.D[:,0]-i-w
            assert np.all((a>=lower[:,1]-self.tol[:,0])&(a<=upper[:,1]+self.tol[:,0]))
        return lower,upper

def reports(raw):
    with (BASE/'sources.csv').open(encoding='utf8') as g:
        for row in csv.DictReader(g):
            if not row['name'].startswith('IBBD.'):continue
            path = raw/row['name']
            with path.open('rb') as f:
                assert hashlib.file_digest(f,'sha256').hexdigest()==row['sha256']
            name, keys, data = read(path)
            assert name == path.stem.replace('.','')
            yield name, keys, data

def save(path, rows):
    with path.open('w',encoding='utf8',newline='') as g:
        w = csv.DictWriter(g,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k:f'{v:.12f}' if isinstance(v,(float,np.floating)) else v
                        for k,v in row.items()})

def analyze(name, data):
    # The price split is fixed when all shares are late or one class is occupied.
    use = data[:,4:8].sum(1)>0
    b = data[use,:8]
    q = data[use,8:11]
    m = data[use,11:14]
    A = data[use,21:23]
    D = b[:,4:].sum(1)
    N = D.sum()
    ref = np.sum(q[:,2]*D/q.sum(1))
    uncertain = (b[:,:4].sum(1)>0)&((q>0).sum(1)>1)
    fixed = ~uncertain
    fixed_y = np.where((b[fixed,:4].sum(1)==0)[:,None],
                       q[fixed],D[fixed,None]*(q[fixed]>0))
    fixed_w = fixed_y[:,2].sum()
    fixed_cash = {g:tuple(z.sum() for z in money(q[fixed],A[fixed],fixed_y,fixed_y,g))
                  for g in (4,5)}
    assert np.allclose(fixed_y.sum(1),D[fixed],atol=1e-7,rtol=1e-12)
    base_lo,base_hi = joint(4,b,q,m,cap=DAY)
    for v in (base_lo,base_hi):
        assert np.allclose(v[fixed],fixed_y,atol=1.e-6,rtol=1.e-11)
    b,q,m,A = (x[uncertain] for x in (b,q,m,A))
    env = Envelope(4,b,q,m)
    rows, roots = [], []
    for model in ('under','replace'):
        cache = {}
        def evaluate(eta):
            if eta in cache:return cache[eta]
            lo, hi = env.projected(eta,model)
            row = dict(report=name, model=model, eta=eta, late=N, mix=100*ref/N,
                       outside_min=100*(fixed_w+lo[:,2].sum())/N,
                       outside_max=100*(fixed_w+hi[:,2].sum())/N,
                       excess=fixed_w+lo[:,2].sum()-ref)
            for g in (4,5):
                bot,top = money(q,A,lo,hi,g)
                row['floor'+str(g)] = fixed_cash[g][0]+bot.sum()
                row['ceil'+str(g)] = fixed_cash[g][1]+top.sum()
            cache[eta] = row
            return row
        lastlo,lasthi = base_lo[uncertain],base_hi[uncertain]
        for eta in GRID:
            lo,hi = env.projected(eta,model)
            assert np.all(lo<=lastlo+env.tol) and np.all(hi>=lasthi-env.tol)
            if eta==0:
                assert np.all(np.abs(lo-lastlo)<=env.tol)
                assert np.all(np.abs(hi-lasthi)<=env.tol)
            if eta==1 and model=='replace':
                assert np.all(np.abs(lo-env.base_a[:,:3])<=env.tol)
                assert np.all(np.abs(hi-env.base_c[:,:3])<=env.tol)
            lastlo,lasthi = lo,hi
            rows.append(evaluate(eta))
        for stat in ('excess','floor4','floor5'):
            left,right = 0.,1.
            if evaluate(0.)[stat]<=0:
                status='nonpositive_at_zero';right=0.
            elif evaluate(1.)[stat]>0:
                status='positive_throughout';left=1.
            else:
                status='crossing'
                for _ in range(28):
                    mid=(left+right)/2
                    if evaluate(mid)[stat]>0:left=mid
                    else:right=mid
                assert evaluate(left)[stat]>0>=evaluate(right)[stat]
            roots.append(dict(report=name,model=model,target=stat,status=status,
                              left=left,right=right,value_left=evaluate(left)[stat],
                              value_right=evaluate(right)[stat]))
        print(name,model,len(q),'mixed cells with both sides',
              'floor4 at 0, 10^-4, 10^-3, 10^-2, 1',
              [round(evaluate(x)['floor4']) for x in (0.,.0001,.001,.01,1.)],
              'brackets',[(r['target'],round(100*r['left'],7)) for r in roots[-3:]],flush=True)
    for r,u in zip(rows[len(GRID):],rows[:len(GRID)]):
        for k in ['excess','floor4','floor5']:assert r[k]<=u[k]+1e-4
        for k in ['outside_max','ceil4','ceil5']:assert r[k]>=u[k]-1e-4
    return rows,roots

def main():
    if not __debug__:raise RuntimeError('Run without -O')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('raw',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    args.output.mkdir(exist_ok=True,parents=True)
    rows=[]; roots=[]
    for name, _, data in reports(args.raw):
        r,z=analyze(name,data)
        rows.extend(r); roots.extend(z)
    assert len(rows)==6*len(GRID) and len(roots)==18
    save(args.output/'clocks.csv',rows)
    save(args.output/'clock_roots.csv',roots)

if __name__=='__main__':main()

"""Independent rational check of the two-horizon certificate at 1 s and 10 s.
Exact closed-form maximum for the one-budget relaxation. No bisection.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse
import sweep as z
from decimal import Decimal
from zipfile import ZipFile
from csv import DictReader
from hashlib import file_digest
U=z.U;DEN=z.DEN
gammas=((4,1),(17,4),(9,2),(5,1),(51,10))
def cents(x,lim):
    # Round endpoints of an enclosing interval to the nearest cent.
    lo=f'{Decimal(x-lim)/z.USD:.2f}'
    hi=f'{Decimal(x+lim)/z.USD:.2f}'
    assert lo==hi
    return lo
def projection(b,q,mu,k):
    bot,top=z.sweep(b,q,mu,C=k)
    return top[0],bot[2]
def charge(hold,price,vol,g,h):
    if vol==0:return 0
    return hold*price*g*vol//(h*hold*DEN+(g-h)*vol)
def one(source,raw,expected):
    path=raw/source['name']
    with path.open('rb') as f:assert file_digest(f,'sha256').hexdigest()==source['sha256']
    acc={v:[0,0,0]for v in gammas}
    with ZipFile(path) as arc,arc.open(path.stem+'.txt') as f:
        next(f)
        n=0;bind=0
        for line in f:
            if b'|MXXNN|'not in line:continue
            a=line.rstrip().split(b'|')
            assert a[6]==b'MXXNN'
            b=[z.micro(v)for v in a[13:21]]
            if not sum(b[4:]):continue
            n+=1
            q=[z.micro(a[i])for i in (36,39,41)]
            mu=[2*z.micro(a[i])for i in (38,40,43)]
            p,w=z.micro(a[37]),z.micro(a[42])
            x,v=projection(b,q,mu,4)
            y,u=projection(b,q,mu,5)
            assert x>=y and v>=u
            used=x+9*y
            # M is the upper mean time in seconds, converted into DEN-scaled mass.
            m=(mu[0]+1)*q[0]*(DEN//z.L[4])
            if used>m:
                bind+=1
                rmax=F(x,q[0]*DEN);smax=F(y,q[0]*DEN)
                M=F(mu[0]+1,z.L[4])
                left=max(F(0),(M-rmax)/9);right=min(smax,M/9)
                assert left<=right
            for g,h in gammas:
                gains=charge(q[0],p,x,g,h)+charge(q[0],p,y,g,h)
                loss=charge(q[2],w,v,h,g)+charge(q[2],w,u,h,g)
                if used>m:
                    s=min(right,max(left,(M-F(2*h,g-h))/12))
                    r=M-9*s
                    assert 0<=s<=smax and 0<=r<=rmax
                    a0,b0=r.as_integer_ratio();a1,b1=s.as_integer_ratio()
                    rterm=q[0]*p*g*a0//(h*b0+(g-h)*a0)
                    sterm=q[0]*p*g*a1//(h*b1+(g-h)*a1)
                    new=rterm+sterm
                    assert new<=gains
                else:new=gains
                a2=acc[g,h]
                a2[0]+=loss-gains;a2[1]+=gains-new;a2[2]+=loss-new
    report=path.stem.replace('.','')
    print(report,n,'with tail shares,',bind,'bind the relaxed budget',flush=True)
    for (g,h),v in acc.items():
        result=[report,f'{Decimal(g)/h:.2f}',*(cents(x,2*n)for x in v)]
        assert result in expected,result
        print(' '.join(result),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('raw',type=Path)
    args=p.parse_args()
    expected=[x.split()for x in (z.HERE/'multicut.txt').read_text(encoding='utf8').splitlines()[1:]]
    with (z.HERE/'sources.csv').open(encoding='utf8') as g:
        rows=[s for s in DictReader(g)if s['name'].startswith('IBBD')]
    assert len(rows)==3 and len(expected)==15
    for r in rows:one(r,args.raw,expected)
    print('15/15 rows verified, all amounts agree with the reported cents')

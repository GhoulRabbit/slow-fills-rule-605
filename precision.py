"""Audit fixed-point feasibility and price reconciliation directly on original text."""
from bisect import bisect_left
from itertools import accumulate
from pathlib import Path
from zipfile import ZipFile
import sys,io,csv

def mu(x):
    if not x: return 0
    if x.startswith(b'-'): return -mu(x[1:])
    a,_,d=x.partition(b'.')
    assert len(d)<=6
    return int(a or 0)*1000000+int(d.ljust(6,b'0'))

L=[0,200000,2000000,20000000,2000000000,20000000000,60000000000,600000000000]
U=L[1:]+[172800000000000]

def positive(q,m,p,l,bp):
    j=bisect_left(p,q)
    return m>bp[j]+(q-(p[j-1] if j else 0))*l[j]

def audit(f):
    lr=ur=eq=loc=both=total=rows=0
    ex=[]
    with ZipFile(f) as z,z.open(next(i for i in z.namelist() if i.lower().endswith('.txt'))) as g:
        head=next(g)
        for line in g:
            if b'|MXXNN|' not in line:continue
            row=line.rstrip(b'\r\n').split(b'|')
            assert row[6]==b'MXXNN'
            rows+=1
            b=list(map(mu,row[13:21]));t=sum(b)
            q=[mu(row[j]) for j in [36,39,41]]
            assert t==sum(q)
            if not t:continue
            total+=1
            a,c=mu(row[11]),mu(row[12])
            loc+=a+c!=t
            both+=a==c==t
            r=(mu(row[32])-mu(row[33]))*t-2*(mu(row[37])*q[0]-mu(row[42])*q[2])
            if abs(r)>t+q[0]+q[2]:
                eq+=1
                if len(ex)<1: ex.append((row[3],r,t+q[0]+q[2]))
            m=[2*mu(row[j])*v for j,v in zip([38,40,43],q)]
            p=list(accumulate(b))
            left=[0]+list(accumulate(x*h for x,h in zip(L,b)))
            right=[0]+list(accumulate(x*h for x,h in zip(U,b)))
            rsum=right[-1]
            lower=upper=True
            for v,y in [(q[0],m[0]),(q[1],m[1]),(q[2],m[2]),(q[0]+q[1],m[0]+m[1]),(q[0]+q[2],m[0]+m[2]),(q[1]+q[2],m[1]+m[2]),(t,sum(m))]:
                if v==0:continue
                lower &= positive(v,y+v,p,L,left)
                upper &= positive(t-v,rsum-y+v,p,U,right)
            if not (lower and upper) and len(ex)<3:ex.append((row[3:6],lower,upper,b,q,m))
            lr+=not lower
            ur+=not upper
    print(f.name,rows,total,lr,ur,eq,loc,both,str(ex)[:250],flush=True)
    return f.name,rows,total,lr,ur,eq,loc,both
if __name__=='__main__':
    files=[Path(a) for a in sys.argv[1:]] or sorted(f for f in Path('raw').glob('*.zip') if f.name[:4] in ('FIBS','CRFN','IBBD','HOOD','NFSC','JNST','NITE'))
    results=[audit(f) for f in files]
    with open('precision.csv','w',newline='',encoding='utf-8') as h:
        w=csv.writer(h,lineterminator='\n')
        w.writerow('file market_rows positive strict_lower_fail strict_upper_fail quote_fail location_sum_diff both_equal_total'.split())
        w.writerows(results)

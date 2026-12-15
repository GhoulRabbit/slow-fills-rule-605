"""Independent cents-level check for the three IBBD files, no project imports.
Read-only originals. Python 3.12, standard library. Volumes in 10^-6 shares,
means in 5*10^-7 ms, amounts in 10^-6 USD. Piecewise-linear sweeps replace
the paper's all-pairs hinge calculations. No binary floating point enters
the optimization, the dollar products, or the cent checks.
"""
from pathlib import Path
from hashlib import file_digest, sha256
from csv import DictReader, writer
from zipfile import ZipFile
from collections import Counter, defaultdict
from math import lcm
from decimal import Decimal as Dec
import argparse
HERE=Path(__file__).resolve().parent
U=10**6
L=(0,200000,2000000,20000000,2000000000,20000000000,60000000000,600000000000)
H=L[1:]
DEN=lcm(*(b-a for side in (L,H) for a in side for b in side if b>a))
USD=U*U
ONE=U*DEN
def micro(x):
    if not x: return 0
    a,pt,b=x.partition(b'.')
    assert len(b)<=6
    return int(a+b.ljust(6,b'0'))
def fixed(k, unit=USD, digits=9):
    return f'{Dec(k)/unit:.{digits}f}'

def push(amount, lev, vol):
    """First 'amount' units of a sorted list. Return remaining and used pieces."""
    used=[]; unused=[]; value=0
    for t,x in zip(lev,vol):
        k=min(x,amount)
        if k:
            amount-=k;used.append((k,t));value+=k*t
        if x>k: unused.append((x-k,t))
    assert not amount
    return used,unused,value

def cross(b,levels,start,s,n,h,C):
    """Invert monotone time while replacing early mass with late.
    start equals the least possible late mass by capacity, n its maximum.
    At each vertex the most recently used early piece is the next to remove.
    """
    prec=list(zip(levels[:C],b[:C]))
    post=list(zip(levels[C:],b[C:]))
    if levels is H:
        prec.reverse();post.reverse()
    stack,_,total=push(s-start,*zip(*prec))
    _,todo,v=push(start,*zip(*post))
    todo.reverse(); total+=v
    if total>=h: return DEN*start
    y=start
    while y<n:
        width0,t0=stack.pop(); width1,t1=todo.pop()
        width=min(width0,width1); gap=t1-t0
        assert gap>0
        if total+gap*width>=h: return DEN*y+(h-total)*(DEN//gap)
        total+=gap*width
        y+=width
        if width0>width: stack.append((width0-width,t0))
        if width1>width: todo.append((width1-width,t1))
    if levels is H: assert total>=h
    return DEN*y

def sweep(b,q,mu,err=1,C=4):
    e=sum(b[:C]);d=sum(b[C:]);D=d*DEN
    t=e+d
    assert t==sum(q)
    beta=[x*(v+err) for x,v in zip(q,mu)]
    alpha=[x*max(v-err,0) for x,v in zip(q,mu)]
    if d==0 or e==0:
        exact=tuple(x*DEN if e==0 else 0 for x in q)
        return exact,exact
    H0=sum(alpha);H1=sum(beta)
    memo={}
    lo=[];hi=[]
    for i in range(3):
        def interval(s,m0,m1):
            key=s,m0,m1
            if key not in memo:
                a=max(s-e,0); z=min(s,d)
                low=DEN*a if b[-1] or a==z else cross(b,H,a,s,z,m0,C)
                high=DEN*z if a==z else cross(b,L,a,s,z,m1,C)
                assert low<=high
                memo[key]=(low,high)
            return memo[key]
        a,z=interval(q[i],alpha[i],beta[i])
        otherlo,otherhi=interval(t-q[i],H0-alpha[i],H1-beta[i])
        lo.append(max(a,D-otherhi));hi.append(min(z,D-otherlo))
    # Directly enumerate the (at most six) vertices of the planar polygon,
    # no opposite-corner formula from the production code.
    verts=set()
    for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
        for x in (lo[i],hi[i]):
            for y in (lo[j],hi[j]):
                z=D-x-y
                if lo[k]<=z<=hi[k]:
                    w=[0,0,0];w[i]=x;w[j]=y;w[k]=z
                    verts.add(tuple(w))
    assert verts
    mn=tuple(min(a) for a in zip(*verts))
    mx=tuple(max(a) for a in zip(*verts))
    for i,j in ((0,2),(2,0)):
        assert any(v[i]==mn[i] and v[j]==mx[j] for v in verts)
    return mn,mx

def binary(b,q,mu,C=4):
    """One cut, all late executions aggregated into a single unbounded bin.
    To minimize W and maximize I, fill I, A and W in this order up to
    min(class size, class time budget / 1 second)."""
    D=sum(b[C:])*DEN
    caps=[min(x*DEN,x*(t+1)*(DEN//L[C])) for x,t in zip(q,mu)]
    assert sum(caps)>=D
    return max(0,D-caps[0]-caps[1]), min(caps[0],D)

def cash(q,p,s,y,r,n):
    if not y:return 0
    assert q[s] and p[s]>0
    return q[s]*p[s]*y*r//((q[s]*DEN-y)*n+y*r)

def lower(q,p,w,i,g):
    # Each term floored to 10^-12 dollars. Difference error <10^-12 per cell.
    return cash(q,p,2,w,1,g)-cash(q,p,0,i,g,1)

def upper(q,p,w,i,g):
    return cash(q,p,2,w,g,1)-cash(q,p,0,i,1,g)

def projected(b,q,mu,p):
    mn,mx=sweep(b,q,mu)
    w,i=binary(b,q,mu)
    assert mn[2]>=w and mx[0]<=i
    data=[mn[2],mx[2],mn[0],mx[0],w,i]
    for g in (4,5):
        lo=lower(q,p,mn[2],mx[0],g)
        hi=upper(q,p,mx[2],mn[0],g)
        co=lower(q,p,w,i,g)
        assert co<=lo+1<=hi+2
        data.extend([lo,hi,co])
    return data


FIELDS='wmin wmax imin imax bmin bmax f4 h4 b4 f5 h5 b5'.split()
def file(src,raw,outdir):
    def read_csv(report):
        with (outdir/report).open(encoding='utf8') as g:
            return list(DictReader(g))
    path=raw/src['name']
    key=path.stem.replace('.','')
    assert path.stat().st_size==int(src['bytes'])
    with path.open('rb') as f:assert file_digest(f,'sha256').hexdigest()==src['sha256']
    htxt=sha256()
    totals=defaultdict(Counter);syms=defaultdict(Counter)
    seen=set();rows=0
    with ZipFile(path) as z,z.open(path.stem+'.txt') as f:
        head=next(f);htxt.update(head)
        names=head.strip().decode('utf-8-sig').split('|')
        assert len(names)==55 and names[6]=='OrderType' and names[17]=='CvrdOrderQtyto10sec'
        assert [names[j]for j in (36,39,41)]==['ExctdPIOrdersQty','ExctdOrderAtQuotQty','ExctdOrderOutQuotQty']
        for line in f:
            htxt.update(line)
            if b'|MXXNN|' not in line:continue
            a=line.rstrip().split(b'|')
            assert a[6]==b'MXXNN' and (a[1]+a[2]).decode()==key and len(a)==55
            pk=tuple(a[3:6]);assert pk not in seen
            seen.add(pk);rows+=1
            b=list(map(micro,a[13:21]));t=sum(b);d=sum(b[4:])
            q=[micro(a[n])for n in (36,39,41)]
            assert t==sum(q)
            if not t: continue
            mu=[2*micro(a[n]) for n in (38,40,43)]
            p=[micro(a[37]),0,micro(a[42])]
            assert all(q[i]==0 or p[i]>0 for i in (0,2))
            rec=dict(zip(FIELDS,projected(b,q,mu,p)))
            rec.update(n=1,shares=t,late=d,bench=q[2]*d*DEN//t)
            rec['excess']=rec['wmin']-rec['bench']
            rec['d5']=rec['f5']-rec['b5']
            n=micro(a[7])//U
            assert micro(a[7])==n*U
            assert n>0
            covered=t<=micro(a[9])
            spread=abs((micro(a[32])-micro(a[33]))*t+2*(p[2]*q[2]-p[0]*q[0]))<=t+q[0]+q[2]
            large=int(a[5])>=20000
            ok=spread and covered
            syms[a[3].decode()].update(rec)
            for name,inc in [('all',1),('both',ok),('covered',covered),('spread',spread),('count100',n>=100),
                    ('both100',ok and n>=100),('both100large',ok and n>=100 and large),
                    ('count1',n==1),('count2to9',2<=n<10),('count10to99',10<=n<100),
                    ('small',not large),('large',large),('no_tail',not b[7]),
                    ('dollar5',micro(a[31])>=5*U),('fractional',a[4]==b'FRACT'),
                    ('round',a[4]==b'ROUND'),('one_to_99',n<100),('one_to_99_large',n<100 and large),
                    ('other_cells',n>=100 or not large)]:
                if inc:totals[name].update(rec)
    assert htxt.hexdigest()==src['txt_sha256']
    print(key,'rows',rows,'symbols',len(syms),flush=True)
    allc=totals['all']
    for var,num in [('late',20),('f4',1),('f5',1),('f5',5),('b5',1),('d5',1),('d5',5),('d5',20)]:
        worst=sorted(syms,key=lambda x:((1 if var=='b5' else -1)*syms[x][var],x))[:num]
        r=allc.copy()
        for x in worst:r.subtract(syms[x])
        totals['remove_'+var+'_'+str(num)]=r
        if num==1: print(' contribution',var,worst[0],fixed(syms[worst[0]][var],digits=3))
    print('contrib f5>b margin at top1 d5 pct',fixed(max(x['d5']for x in syms.values())*100,allc['d5'],4))
    print('f4 f5 b5',*(fixed(allc[x]) for x in ('f4','f5','b5')))
    print('W% lower excess',fixed(allc['wmin']*100,allc['late']*DEN), fixed(allc['excess'],ONE))
    print('absolute cash error < USD',fixed(allc['n'],USD,12))
    targets=next(z for z in read_csv('horizons.csv') if z['report']==key and Dec(z['ms'])==1000)
    errs={}
    def check(v,unit,s):
        delta=abs(Dec(allc[v])/unit-Dec(s))
        errs[v]=f'{delta:.11f}'
        assert delta<Dec('.000001'),(key,v,s,str(delta))
    for col,fd in [('outside_late_lo','wmin'),('outside_late_hi','wmax'),('impro_late_lo','imin'),('impro_late_hi','imax'),('excess_lo','excess')]:
        check(fd,ONE,targets[col])
    for g in ['4','5']:
        check('f'+g,USD,targets['dmin'+g])
        check('h'+g,USD,targets['dmax'+g])
        row=next(z for z in read_csv('sensitivity.csv') if z['report']==key and z['gamma']==g)
        check('b'+g,USD,row['binary_lo'])
    print('floating vs integer absolute discrepancies',errs,flush=True)
    return key,totals
def main():
    if not __debug__: raise RuntimeError('Run without -O')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('raw',type=Path)
    p.add_argument('output',type=Path,help='Output of study.py')
    args=p.parse_args()
    with (HERE/'sources.csv').open(encoding='utf8') as g:
        selected=[m for m in DictReader(g) if m['name'].startswith('IBBD')]
    assert len(selected)==3
    with (args.output/'screens.csv').open('w',encoding='utf8',newline='') as f:
        out=writer(f,lineterminator='\n')
        out.writerow(['report','filter','positive','late_pct_kept','min_w_pct','gap_pct','min4','bin4','min5','bin5','gain5'])
        for m in selected:
            key,t=file(m,args.raw,args.output)
            for k,r in sorted(t.items()):
                den=r['late']*DEN
                out.writerow([key,k,r['n'],fixed(100*r['late'],t['all']['late'],5),fixed(100*r['wmin'],den,6),
                              fixed(100*r['excess'],den,6),*(fixed(r[v],digits=4)for v in ('f4','b4','f5','b5','d5'))])
            f.flush()
    print('all assertions passed')
if __name__=='__main__':main()

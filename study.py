"""Produce all aggregates. Specify raw file and output directories, in that order."""
import sys,csv,hashlib,zipfile
from pathlib import Path
import numpy as np
from extract import read
from bounds import joint,money,EPS,L
from precision import audit

BASE=Path(__file__).resolve().parent
GAMMA=(1,2,4,5,10)
def records():
    with (BASE/'sources.csv').open(encoding='utf8') as f:
        return list(csv.DictReader(f))

def save(path,rows):
    with path.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:(f'{z:.8f}' if isinstance(z,(float,np.floating)) else str(z))
                        for k,z in r.items()})

def crossing(q,amounts,low,high):
    """Lower end of a sign-changing bracket in the three focal reports."""
    a,y=1.,100.
    for _ in range(32):
        mid=(a+y)/2
        value=money(q,amounts,low,high,mid)[0].sum()
        if value>0:a=mid
        else:y=mid
    assert 1<a<y<100 and money(q,amounts,low,high,a)[0].sum()>0
    assert money(q,amounts,low,high,y)[0].sum()<=0
    return a

def analyze(name,keys,d):
    if not __debug__:
        raise RuntimeError("Run Python without -O so all checks are active")
    assert np.all(np.isfinite(d)) and np.all(d[:,:11]>=0)
    pos=d[:,8:11].sum(1)>0
    ids=keys[pos];v=d[pos]
    b,q,m,x=v[:,:8],v[:,8:11],v[:,11:14],v[:,14:]
    A=x[:,7:9]
    assert np.all((q[:,[0,2]]==0)|(A>0))
    t=q.sum(1)
    assert np.allclose(t,b.sum(1),rtol=1e-12,atol=1e-8)
    assert np.all((q==0) | (m>=0))
    covered=t<=x[:,1]+EPS
    w=q[:,2]
    gain=q[:,0]*A[:,0]
    loss=w*A[:,1]
    cost=loss-gain
    recon=(x[:,5]-x[:,6])*t+2*cost
    ok=abs(recon)<=1e-6*(t+q[:,0]+q[:,2])+1e-10*(1+t*1e-4)
    total=dict(report=name,n=len(d),positive=len(ids),shares=t.sum(),outside=w.sum(),
               pct_out=100*w.sum()/t.sum(),gain=gain.sum(),loss=loss.sum(),
               all_short=cost.sum(),absolute_residual=abs(recon).sum()/2,
               bad=int((~ok).sum()),bad_shares=t[~ok].sum(),
               over_covered=int((~covered).sum()),overage=(t-x[:,1])[~covered].sum(),
               positive_tail=int((b[:,-1]>0).sum()))
    res=[];cuts=[];gamma=[]
    for k in range(1,8):
        delay=b[:,k:].sum(1)
        h=delay.sum()
        assert h>0
        ref=w*delay/t
        bot,top,fl,fh,lo,hi=joint(k,b,q,m,details=True)
        assert np.all(bot>=fl-2e-6) and np.all(top<=fh+2e-6)
        # The two opposite monetary corners must belong to the box.
        for a0,a2 in [(bot[:,0],top[:,2]),(top[:,0],bot[:,2])]:
            mid=delay-a0-a2
            assert np.all(mid>=bot[:,1]-2e-6) and np.all(mid<=top[:,1]+2e-6)
        s=dict(report=name,ms=L[k],late=h,pct_late=100*h/t.sum(),
               mix=100*ref.sum()/h,fre_lo=100*fl[:,2].sum()/h,fre_hi=100*fh[:,2].sum()/h,
               sharp_lo=100*bot[:,2].sum()/h,sharp_hi=100*top[:,2].sum()/h,
               excess_lo=(bot[:,2]-ref).sum(),excess_hi=(top[:,2]-ref).sum(),
               outside_late_lo=bot[:,2].sum(),outside_late_hi=top[:,2].sum(),
               impro_late_lo=bot[:,0].sum(),impro_late_hi=top[:,0].sum(),
               slow_mix_money=(delay*cost/t).sum())
        for g in GAMMA:
            c1,c2=money(q,A,bot,top,g)
            s['dmin'+str(g)]=c1.sum();s['dmax'+str(g)]=c2.sum()
        res.append(s)
        if k!=4: continue
        # Distinguish mean perturbation at fixed masses from simultaneous
        # uncertainty in the means, reported quantities and per-share amounts.
        clk_lo,clk_hi=joint(k,b,q,m,dt=1+EPS)
        cl,cu=money(q,A,clk_lo,clk_hi,4)
        total.update(clock_lo=100*clk_lo[:,2].sum()/h,clock_hi=100*clk_hi[:,2].sum()/h,
                     clock_cash_lo=cl.sum(),clock_cash_hi=cu.sum())
        blo,bhi=joint(k,b,q,m,dt=1+EPS,dq=EPS)
        left,right=money(q,A,blo,bhi,4,dq=EPS,da=EPS)
        # Let the comparison composition move too. All sums below are over
        # positive cells. An empty price category remains structurally empty.
        qminus,qplus=np.maximum(0,q-EPS),q+EPS*(q>0)
        mixlo=qminus[:,2]/(qminus[:,2]+qplus[:,:2].sum(1))
        mixhi=qplus[:,2]/(qplus[:,2]+qminus[:,:2].sum(1))
        dminus=np.maximum(0,b[:,k:]-EPS).sum(1)
        dplus=(b[:,k:]+EPS).sum(1)
        assert h>len(t)*(8-k)*EPS and np.all((q==0)|(q>EPS))
        total.update(outer_lo=100*blo[:,2].sum()/(h+len(t)*(8-k)*EPS),
                     outer_hi=100*bhi[:,2].sum()/(h-len(t)*(8-k)*EPS),
                     outer_cash_lo=left.sum(),outer_cash_hi=right.sum(),
                     outer_mix_lo=100*(dminus*mixlo).sum()/dplus.sum(),
                     outer_mix_hi=100*(dplus*mixhi).sum()/dminus.sum())
        assert np.all(blo<=clk_lo+2e-6) and np.all(bhi>=clk_hi-2e-6)
        assert total['outer_mix_lo']<=s['mix']+1e-7<=total['outer_mix_hi']+1e-7
        # Coarsen the two favorable categories to a single class.
        fav=q[:,0]+q[:,1]
        mixm=(q[:,:2]*m[:,:2]).sum(1)/np.where(fav==0,1,fav)
        co_lo,co_hi=joint(k,b,np.column_stack([fav,np.zeros_like(fav),w]),
                         np.column_stack([mixm,mixm,m[:,2]]))
        assert np.all(co_lo[:,2]<=bot[:,2]+2e-6)
        mark=np.maximum(fl[:,2],delay-(q[:,:2]*(m[:,:2]+EPS)).sum(1)/L[k])
        assert np.all(mark<=bot[:,2]+2e-6)
        total.update(two_lo=100*co_lo[:,2].sum()/h,two_hi=100*co_hi[:,2].sum()/h,
                     mark_lo=100*mark.sum()/h)
        # Keep the three price categories and all their moments, but erase
        # the locations of executions within each side of the one-second cut.
        binary=np.column_stack([b[:,:k].sum(1),delay])
        bin_lo,bin_hi=joint(1,binary,q,m,lower=np.array([0.,L[k]]))
        assert np.all(bin_lo<=bot+2e-6) and np.all(bin_hi>=top-2e-6)
        binary_lo,binary_hi=money(q,A,bin_lo,bin_hi,4)
        total.update(binary_lo=100*bin_lo[:,2].sum()/h,binary_hi=100*bin_hi[:,2].sum()/h,
                     binary_cash_lo=binary_lo.sum(),binary_cash_hi=binary_hi.sum())
        if name[:4]!='IBBD':continue
        parts=[i.split('|') for i in ids]
        large=np.array([int(a[2])>=20000 for a in parts])
        lots=np.array([a[1]=='ROUND' for a in parts])
        sym,ix=np.unique([a[0] for a in parts],return_inverse=True)
        biggest=np.argsort(-np.bincount(ix,weights=delay),kind='stable')[:20]
        big=np.isin(ix,biggest)
        c1,c2=money(q,A,bot,top,4)
        day_bot,day_top=joint(k,b,q,m,cap=86_400_000.)
        day_lo,day_hi=money(q,A,day_bot,day_top,4)
        assert np.all(day_bot>=bot-2e-6) and np.all(day_top<=top+2e-6)
        assert day_lo.sum()>=c1.sum()-1e-5 and day_hi.sum()<=c2.sum()+1e-5
        for group,u in [('full',np.ones(len(t),bool)),('below20k',~large),('atleast20k',large),
                        ('round',lots),('other',~lots),('100orders',x[:,0]>=100),
                        ('remove20',~big),('mid5',x[:,4]>=5),('reconcile',ok),
                        ('whole',(q==np.rint(q)).all(1)&(b==np.rint(b)).all(1)),
                        ('covered_reconcile',covered & ok),('no_tail',b[:,-1]==0),
                        ('cap24h',np.ones(len(t),bool))]:
            y=delay[u].sum()
            assert y>0
            low,high,net_lo,net_hi=(day_bot,day_top,day_lo,day_hi) if group=='cap24h' else (bot,top,c1,c2)
            cuts.append(dict(report=name,subsample=group,count=int(u.sum()),
                           shares=t[u].sum(),late=y,mix=100*ref[u].sum()/y,
                           fre_lo=100*fl[u,2].sum()/y,low=100*low[u,2].sum()/y,
                           high=100*high[u,2].sum()/y,
                           surplus=(low[u,2]-ref[u]).sum(),gross=cost[u].sum(),
                           min4=net_lo[u].sum(),max4=net_hi[u].sum()))
        for gg in [1,1.25,1.5,2,2.5,3,3.5,4,4.25,4.5,4.75,5,5.25,5.5,6,7,8,9,10,15,20,50,100]:
            c1,c2=money(q,A,bot,top,gg)
            r1,r2=money(q,A,fl,fh,gg)
            b1,b2=money(q,A,bin_lo,bin_hi,gg)
            assert r1.sum()-1e-5<=b1.sum()<=c1.sum()+1e-5
            assert c2.sum()-1e-5<=b2.sum()<=r2.sum()+1e-5
            gamma.append(dict(report=name,gamma=gg,lo=c1.sum(),hi=c2.sum(),
                              no_means_lo=r1.sum(),no_means_hi=r2.sum(),
                              binary_lo=b1.sum(),binary_hi=b2.sum()))
        total['pivot']=crossing(q,A,bot,top)
        total['binary_pivot']=crossing(q,A,bin_lo,bin_hi)
    total.setdefault('pivot','')
    total.setdefault('binary_pivot','')
    return total,res,cuts,gamma

def run(raw,out,cache=False):
    out.mkdir(parents=True,exist_ok=True)
    main=[];panel=[];cuts=[];gamma=[];audits=[]
    for row in records():
        f=raw/row['name']
        name=f.stem.replace('.','')
        if cache:
            a=np.load(raw/(name+'.npz'))
            ids,d=a['keys'],a['d']
        else:
            with f.open('rb') as stream:
                assert hashlib.file_digest(stream,'sha256').hexdigest()==row['sha256'],f
            with zipfile.ZipFile(f) as z:
                txt=next(x for x in z.namelist() if x.lower().endswith('.txt'))
                with z.open(txt) as stream:
                    assert hashlib.file_digest(stream,'sha256').hexdigest()==row['txt_sha256']
            found,ids,d=read(f)
            assert found==name
            audits.append(audit(f))
        rowa,rows,part,grid=analyze(name,ids,d)
        print(name,'late outside %',round(rows[3]['sharp_lo'],3),'mix',round(rows[3]['mix'],3),
              'lo(4)',round(rows[3]['dmin4']),'pivot',rowa['pivot'],flush=True)
        main.append(rowa);panel+=rows;cuts+=part;gamma+=grid
    save(out/'reports.csv',main);save(out/'horizons.csv',panel)
    save(out/'subsamples.csv',cuts);save(out/'sensitivity.csv',gamma)
    if audits:
        with (out/'precision.csv').open('w',newline='',encoding='utf8') as g:
            w=csv.writer(g,lineterminator='\n')
            w.writerow('file market_rows positive strict_lower_fail strict_upper_fail quote_fail location_sum_diff both_equal_total'.split())
            w.writerows(audits)
        assert all(a[3]==a[4]==0 and a[5]==m['bad'] for a,m in zip(audits,main))
    print('reports',len(main),'cuts',len(panel),'positive cells',sum(z['positive'] for z in main))
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run Python without -O so all checks are active")
    run(Path(sys.argv[1]),Path(sys.argv[2]))

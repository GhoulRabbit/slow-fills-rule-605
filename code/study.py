"""Regenerate the tables. All optimization and aggregation are rational.
Input masses use 10^-6 shares. Monetary products use 0.5 * 10^-12 dollars.
"""
from collections import Counter,defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from pathlib import Path
from csv import writer
from itertools import accumulate
import sys
from sources import U,cells,files
from exact import joint
from projections import projection,binary,events,DEN,disclosure

USD=2*U*U
CUT=('0.1','1','10','1000','10000','30000','300000')
CAPS=(F(0),F(1,4),F(1,2),F(1),F(2),F(5),F(10),F(20),F(50),F(100))

def fmt(v,unit=1,n=6):
    with localcontext() as ctx:
        ctx.prec=50
        return format(Decimal(v.numerator)/Decimal(v.denominator)/Decimal(unit),f'.{n}f')

def percent(a,b):
    return fmt(F(100*a,b),1,8) if b else ''

def money(row):
    T=sum(row.q)
    I,A,W=row.q
    J,B,V=row.u
    p,r,s,t=row.prices
    def amt(q,x):return (q*max(0,2*x-1),2*q*x,q*(2*x+1))
    a,g,c=amt(I,p)
    d,l,f=amt(W,r)
    h,g2,j=amt(J,s)
    k,l2,n=amt(V,t)
    sl,sp,su=amt(T,row.quote)
    # Coordinate ranges account for joint ordering of gains and of losses.
    n0=g-l
    n1=g2-l2
    oldmin=max(a,h)-min(f,n)
    oldmax=c-d
    newmin=h-n
    newmax=min(j,c)-max(k,d)
    delta_min=max(0,a-j)+max(0,k-f)
    delta_max=(c-h)+(n-d)
    assert oldmin<=oldmax and newmin<=newmax and delta_min<=delta_max
    return Counter(n=1,T=T,I=I,A=A,W=W,J=J,B=B,V=V,
        low=max(0,I-B-J),high=min(I-J,V-W),G=g,L=l,G2=g2,L2=l2,
        old=n0,new=n1,oldmin=oldmin,oldmax=oldmax,newmin=newmin,newmax=newmax,
        D=n0-n1,Dmin=delta_min,Dmax=delta_max,spread=sp,Smin=sl,Smax=su,
        over=max(0,delta_min-su),over_count=int(delta_min>su),
        over_volume=T*int(delta_min>su),clip=min(delta_min,su),
        netclipmin=max(newmin,oldmin-su),
        gain_out=int(g<g2),loss_out=int(l2<l),
        spread_fail=int(abs((row.quote-row.eff)*T-n0)>T+I+W),
        covered_fail=int(T>row.covered),duplicate_loc=int(row.loc==(T,T)))

def critical(rows):
    # Solve sum max(newmin,oldmin-lambda*Smax)=0 by sorting the knots.
    cells0=[(a['oldmin'],a['newmin'],a['Smax']) for a in rows]
    line=sum(a for a,_,_ in cells0)
    slope=sum(s for a,b,s in cells0 if a>b)
    assert line>0 and sum(b for _,b,_ in cells0)<0
    knots=sorted((F(a-b,s),a-b,s) for a,b,s in cells0 if a>b and s>0)
    for x,gap,s in knots:
        if line<=x*slope:
            v=F(line,slope)
            assert sum(max(b*v.denominator,a*v.denominator-s*v.numerator) for a,b,s in cells0)==0
            return v
        line-=gap
        slope-=s
    raise AssertionError('no finite crossing')

def add(tot,a):
    for k,x in a.items():tot[k]+=x

def label(z,x):
    return [fmt(v,z) for v in x]

def sumstats(C,group,x):
    cnt='n over_count spread_fail covered_fail duplicate_loc gain_out loss_out'.split()
    vol='T I A W J B V low high over_volume'.split()
    usd='G L G2 L2 old new oldmin oldmax newmin newmax D Dmin Dmax spread Smin Smax over netclipmin'.split()
    return (['period','sample']+cnt+vol+usd+['pct_lo','pct_hi','over_volume_pct','over_Dmax_pct'],
        [C,group]+[x[k] for k in cnt]+label(U,[x[k] for k in vol])+
        label(USD,[x[k] for k in usd])+[percent(x['low'],x['I']),percent(x['high'],x['I']),
            percent(x['over_volume'],x['T']),percent(x['over'],x['Dmax'])])

def oneperiod(f,push):
    month=f.stem[5:]
    panels=defaultdict(Counter)
    groups={k:defaultdict(Counter) for k in ('all','flag','band','flag_band','symbol','symbol_band')}
    times=[Counter() for _ in CUT]
    profiles=defaultdict(Counter)
    stats=Counter()
    # Keep exact optima through aggregation. Round once for the CSV.
    money_rows=[]
    values=[]
    for i,r in enumerate(cells(f)):
        base=money(r)
        money_rows.append({k:base[k] for k in ('oldmin','newmin','Smax')})
        T=base['T']
        sym,flag,band=r.key
        spread=not base['spread_fail']
        covered=not base['covered_fail']
        sample=['all',flag,'lt10000' if int(band)<10000 else 'ge10000']
        if spread:sample.append('spread_check')
        if covered:sample.append('volume_check')
        if spread and covered:sample.append('both_checks')
        if not base['over']:sample.append('no_forced_excess')
        for g in sample:add(panels[g],base)
        add(profiles[int(band)],base)
        groupkeys=('*',flag,band,(flag,band),sym,(sym,band))
        for g,z in zip(groups,groupkeys):
            u=groups[g][z]
            for k in ('I','J','B','V','W','T','Dmin','Smax','old','new','over','low','high'):
                u[k]+=base[k]
        for j,z in enumerate(CAPS):
            h=base['Dmin']*z.denominator-base['Smax']*z.numerator
            stats[j,'count']+=h>0
            stats[j,'volume']+=T*int(h>0)
            stats[j,'excess']+=max(0,h)
            stats[j,'net']+=max(base['newmin']*z.denominator,
                base['oldmin']*z.denominator-base['Smax']*z.numerator)
        full=joint(r)
        worst=F(0)
        time_record=[]
        for k,t in enumerate(times,1):
            lo,hi=projection(r,k)
            evt=events(r,k,lo,hi)
            for z,v in enumerate(evt):t[z]+=v
            v=binary(r,lo,hi,evt[0])
            assert 0<=v<=full
            t['variation']+=v
            t['refute']+=int(v>0)
            worst=max(worst,v)
            time_record.append(v)
        assert worst<=full
        stats['forced']+=int(full>0)
        stats['total']+=full
        stats['point']+=worst
        stats['gain']+=int(full>worst)
        stats['only_joint']+=int(full>0 and worst==0)
        stats['true_lp']+=int(r.q[2]>0 and r.prices[1]>r.prices[3]+1 and
            sum(v>0 for v in r.b)>1)
        if full:
            stats['mass']+=T
            if spread and covered:
                stats['joint_both']+=full
                stats['n_both']+=1
            values.append((full,worst,r.key,T,time_record))
        if (i+1)%20000==0:print(month,'rows',i+1,flush=True)
    whole=panels['all']
    root=critical(money_rows)
    print(month,'positive LPs',stats['forced'],'strict gaps',stats['gain'],
          'only joint',stats['only_joint'],'variation floor',fmt(stats['total'],USD),
          'first cap',fmt(root),flush=True)
    for j,z in enumerate(CAPS):
        push('caps','period cap forced_rows shares excess_usd net_min net_max'.split(),
             [month,str(z),stats[j,'count'],fmt(stats[j,'volume'],U),
              fmt(stats[j,'excess'],USD*z.denominator),fmt(stats[j,'net'],USD*z.denominator),
              fmt(whole['oldmax'],USD)])
    push('critical','period numerator denominator cap'.split(),
         [month,root.numerator,root.denominator,fmt(root,1,12)])
    for tag,x in groups.items():
        Rlo=sum(max(0,c['I']-c['J']-c['B']) for c in x.values())
        Rhi=sum(min(c['I']-c['J'],c['V']-c['W']) for c in x.values())
        exc=sum(max(0,c['Dmin']-c['Smax']) for c in x.values())
        assert Rlo<=whole['low'] and Rhi>=whole['high'] and exc<=whole['over']
        push('grouping','period groups units low high excess'.split(),[month,tag,len(x),
             fmt(Rlo,U),fmt(Rhi,U),fmt(exc,USD)])
    push('grouping','period groups units low high excess'.split(),[month,'cells',whole['n'],
         fmt(whole['low'],U),fmt(whole['high'],U),fmt(whole['over'],USD)])
    stocks=groups['symbol']
    for metric in ('over','low','T'):
        names=sorted(stocks,key=lambda x:(-stocks[x][metric],x))[:10]
        for rank,z in enumerate(names,1):
            a=stocks[z]
            push('stocks','period metric rank symbol shares low high old new excess'.split(),
                [month,metric,rank,z]+label(U,[a[k] for k in ('T','low','high')])+
                label(USD,[a[k] for k in ('old','new','over')]))
    for g in sorted(panels):
        hdr,vals=sumstats(month,g,panels[g])
        push('reports',hdr,vals)
    for k,t in enumerate(times):
        push('timing',('period ms tail I_lo I_hi W_lo W_hi V_lo V_hi R_lo R_hi E_lo E_hi '
            'late_pct_lo late_pct_hi forced variation_floor').split(),[month,CUT[k]]+
            label(U*DEN,[t[j] for j in range(11)])+[percent(t[7],t[7]+t[10]),
            percent(t[8],t[8]+t[9]),t['refute'],fmt(t['variation'],USD,9)])
    push('variation',('period LPs forced shares all_floor best_one_per_cell strict_gap only_joint '
        'passing_forced passing_floor').split(),[month,stats['true_lp'],stats['forced'],
        fmt(stats['mass'],U),fmt(stats['total'],USD,9),fmt(stats['point'],USD,9),
        stats['gain'],stats['only_joint'],stats['n_both'],fmt(stats['joint_both'],USD,9)])
    for z,v,key,T,times0 in sorted(values,key=lambda x:(-x[0],x[2])):
        push('binding',['period','symbol','flag','band','volume','all_floor','best_one']+
            ['ms'+k for k in CUT],[month,*key,fmt(T,U),fmt(z,USD,9),fmt(v,USD,9)]+
            [fmt(a,USD,9) for a in times0])
    x=[];a=[]
    for band,v in sorted(profiles.items()):
        x.append(v['high']-v['low']+(x[-1] if x else 0))
        a.append(2*v['I']+(a[-1] if a else 0))
        push('bands','period band shares I low high cumulative_I radius'.split(),
            [month,band]+label(U,[v[k] for k in ('T','I','low','high')])+
            [fmt(a[-1],2*U),fmt(x[-1],2*U,7)])
    for eta in (0,25000):
        for k in range(len(x)+1):
            e,points=disclosure(x,a,k,eta*2*U)
            h,_=disclosure(x,a,k,eta*2*U,True)
            assert e<=h
            push('design','period noise k optimum_pct single_pct n_points'.split(),
                [month,eta,k,fmt(e*100,1,9),fmt(h*100,1,9),len(points)])
            for point in points:
                # If the rightmost interval extends beyond the last target,
                # trim the measurement location to that endpoint.
                point=min(x[-1],point)
                p=next(j for j,z in enumerate(x) if z>=point)
                base=x[p-1] if p else 0
                t=F(point-base,x[p]-base)
                push('locations','period noise k left_index right_index weight_n weight_d'.split(),
                    [month,eta,k,p,p+1,t.numerator,t.denominator])

def main(folder,out):
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    tables={}
    def push(path,head,vals):
        table=tables.setdefault(path,[head])
        assert table[0]==head and len(head)==len(vals)
        table.append(vals)
    for f in files(folder):
        oneperiod(f,push)
    for key,table in sorted(tables.items()):
        with (out/(key+'.csv')).open('w',newline='',encoding='utf8') as h:
            writer(h,lineterminator='\n').writerows(table)
        print(key,len(table)-1)
if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('python study.py report_folder table_folder')
    main(*sys.argv[1:])

"""Generate every tabular row used by the manuscript."""
from pathlib import Path
from decimal import Decimal as D
from csv import DictReader
from fractions import Fraction as F
import sys
def generate(folder):
    z=Path(folder)
    periods=('202610','202611')
    def rows(name):
        with (z/(name+'.csv')).open(encoding='ascii') as h:return list(DictReader(h))
    def find(name,m,**kw):
        a,=[r for r in rows(name) if r['period']==m and all(r[k]==str(v) for k,v in kw.items())]
        return a
    def n(v,d=2,k=1):
        t=f'{D(str(v))/D(k):,.{d}f}'
        return t.replace('-','$-$')
    def M(v):return n(v,2,1000000)
    def I(v):return n(v,0)
    def pair(x,y):return n(x)+'--'+n(y)
    def interval(x,y):return M(x)+'--'+M(y)
    a=[]
    def tab(k,lines):
        a.append(r'\newcommand{\rows'+k+'}{%')
        for row in lines:a.append(' & '.join(row)+r' \\')
        a.append('}')
    def by(k,args):
        return [k]+args
    base=[find('reports',m,sample='all') for m in periods]
    t=[]
    for heading,key,fmt in [('Positive cells','n',I),('Shares','T',M),
       ('Improved against the NBBO','I',M),('At the NBBO','A',M),('Outside the NBBO','W',M),
       ('Improved against the displayed price','J',M),('At the displayed price','B',M),
       ('Outside the displayed price','V',M)]:
        t.append(by(heading,[fmt(r[key]) for r in base]))
    t.append(by('Improved to outside',[interval(v['low'],v['high']) for v in base]))
    t.append(by(r'Reversals per 100 NBBO-improved shares',[pair(v['pct_lo'],v['pct_hi']) for v in base]))
    for heading,name in [('NBBO net','old'),('Displayed-price net','new')]:
        t.append(by(heading,[M(r[name]) for r in base]))
    tab('Base',t)
    t=[]
    for month,m in zip(('Oct.','Nov.'),periods):
        for lab,clock in [('10 ms','10'),('1 s','1000'),('10 s','10000'),('30 s','30000'),('5 min','300000')]:
            a0=find('timing',m,ms=clock)
            t.append([month,lab,M(a0['tail']),interval(a0['W_lo'],a0['W_hi']),
                interval(a0['V_lo'],a0['V_hi']),interval(a0['R_lo'],a0['R_hi']),
                pair(a0['late_pct_lo'],a0['late_pct_hi'])])
    tab('Timing',t)
    t=[]
    for k in range(2,6):
        row=[str(k)]
        for m in periods:
            v=find('hierarchy',m,k=k)
            row.extend((v['hit'],v['sharp'],n(v['best'])))
        t.append(row)
    tab('Groups',t)
    t=[]
    common=rows('common')
    for k in range(2,7):
        v,=[x for x in common if x['sample']=='both' and int(x['groups'])==k and x['objective']=='usd']
        hit,=[x for x in common if x['sample']=='both' and int(x['groups'])==k and x['objective']=='hit']
        assert v['partition']==v['consecutive_partition']
        for month in periods:
            v0,=[x for x in common if x['sample']==month and int(x['groups'])==k and x['objective']=='usd']
            assert v['partition']==v0['partition']
        cutoffs=('0.1 ms','1 ms','10 ms','1 s','10 s','30 s','300 s')
        edges=', '.join(e for e,a,b in zip(cutoffs,v['partition'],v['partition'][1:]) if a!=b)
        t.append([str(k),edges,n(v['usd']),I(v['hit']),I(v['sharp']),I(hit['hit'])])
    tab('Common',t)
    t=[]
    for label,key in [('One pooled clock','ramp'),('All clocks, losses alone','loss'),('Full model','full')]:
        row=[label]
        for m in periods:
            v=find('ramps',m,model=key)
            row.extend((v['hits'],v['full_value'],n(v['floor'])))
        t.append(row)
    tab('Ramps',t)
    t=[]
    for time,cash in [('0.0000005','0.0000005'),('0.0000010','0.0000010'),
        ('1.0000000','0.0000005'),('10.0000000','0.0000005'),('100.0000000','0.0000005'),
        ('1000.0000000','0.0000005'),('0.0000005','0.0001000'),('0.0000005','0.0010000')]:
        row=[time.rstrip('0').rstrip('.'),cash.rstrip('0')]
        for m in periods:
            v=find('stress',m,clock_ms=time,price_dollars=cash)
            row.extend((v['cells'],n(v['floor'])))
        t.append(row)
    tab('Stress',t)
    t=[]
    for g,label in [('all','Month'),('flag','Lot flag'),('band','Size'),('flag_band','Flag and size'),
        ('symbol','Symbol'),('symbol_band','Symbol and size'),('cells','Full cell')]:
        row=[label]
        for m in periods:
            v=find('grouping',m,groups=g)
            row.extend((I(v['units']),interval(v['low'],v['high']),n(v['excess'],3,1000000)))
        t.append(row)
    tab('Pooled',t)
    t=[]
    for z0 in ('0','1/4','1/2','1','2','5','10','20','50','100'):
        row=[r'$'+z0+'$']
        for m in periods:
            v=find('caps',m,cap=z0)
            row.extend((I(v['forced_rows']),n(v['excess_usd'],3,1000000),n(v['net_min'],3,1000000)))
        t.append(row)
    tab('Cap',t)
    t=[]
    for month,m in zip(('Oct.','Nov.'),periods):
        for g,label in [('all','Identity'),('volume','Volume'),('common_cap','No excess')]:
            v=find('spread',m,group=g)
            t.append([month,label,I(v['strict_rows']),M(v['shares']),interval(v['low'],v['high']),
                M(v['old_lo']),M(v['new_hi']),M(v['excess'])])
    tab('Consistent',t)
    t=[]
    for k in range(9):
        row=[str(k)]
        for m in periods:
            for eta in (0,25000):
                v=find('design',m,k=k,noise=eta)
                row.extend((n(v['optimum_pct'],3),n(v['single_pct'],3)))
        t.append(row)
    tab('Design',t)
    t=[]
    for band in ('0','250','1000','5000','10000','20000','50000','200000'):
        row=[I(band)]
        for m in periods:
            v=find('bands',m,band=band)
            row.extend((M(v['I']),interval(v['low'],v['high']),M(v['radius'])))
        t.append(row)
    tab('Bands',t)
    return '\n'.join(a)+'\n'
if __name__=='__main__':
    with Path(sys.argv[2]).open('w',encoding='ascii',newline='\n') as f:f.write(generate(sys.argv[1]))

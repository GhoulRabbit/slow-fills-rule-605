"""Re-run the joint test under larger reporting radii and sample screens."""
from collections import Counter
from pathlib import Path
from csv import DictReader,writer
import sys
from sources import L,H,U,files,cells
from exact import joint
from study import fmt,USD,money
from fractions import Fraction as F

# Radii in half-millionths, first the milliseconds, then the dollars.
TESTS=((1,1),(2,2),(20,20),(200,200),(2000,2000),
       (2_000_000,1),(20_000_000,1),(200_000_000,1),(2_000_000_000,1),
       (1,20),(1,200),(1,2000))
def variation(r,dt,dc):
    p,w,s,t=[2*z for z in r.prices]
    rates=(p+dc,max(w-dc,0),max(s-dc,0),t+dc)
    clock=(L,None if r.b[-1] else H,
        [(v*max(m-dt,0),v*(m+dt)) for v,m in zip(r.q,r.m)])
    return joint(r,rates=rates,clock=clock)

def one(f,out):
    month=f.stem[5:]
    with (out/'hierarchy_cells.csv').open(encoding='ascii') as h:
        active={(x['symbol'],x['flag'],x['band']):x for x in DictReader(h)
                if x['period']==month}
    counts={dt:Counter() for dt in TESTS}
    stock=Counter()
    for r in cells(f):
        if r.key not in active:continue
        old=active.pop(r.key)
        base=money(r)
        passed=not(base['spread_fail'] or base['covered_fail'])
        for i,(dt,dp) in enumerate(TESTS):
            z=variation(r,dt,dp)
            if not i:
                assert fmt(z,USD,9)==old['best8']
                full=z
                stock[r.key[0]]+=z
            assert 0<=z<=full
            a=counts[dt,dp]
            a['n']+=int(z>0);a['cost']+=z
            a['passing']+=int(passed and z>0);a['cost_pass']+=z*int(passed)
            a['clean']+=int(passed and not base['over'] and z>0)
            a['cost_clean']+=z*int(passed and not base['over'])
            a['nx']+=int(z>0 and int(old['first_hit'])>=3)
    assert not active
    print(month,'distinct securities',len(stock),'largest',stock.most_common(1),
          'remaining floor',fmt(sum(stock.values())-max(stock.values()),USD,9),flush=True)
    return [[month,fmt(a,2*U,7),fmt(b,2*U,7),v['n'],fmt(v['cost'],USD,9),v['passing'],
        fmt(v['cost_pass'],USD,9),v['clean'],fmt(v['cost_clean'],USD,9),v['nx']]
        for (a,b),v in counts.items()]

if __name__=='__main__':
    out=Path(sys.argv[2])
    z=['period clock_ms price_dollars cells floor pass_cells pass_floor clean_cells clean_floor joint_only'.split()]
    for f in files(sys.argv[1]):z.extend(one(f,out))
    with (out/'stress.csv').open('w',encoding='ascii',newline='') as h:
        writer(h,lineterminator='\n').writerows(z)

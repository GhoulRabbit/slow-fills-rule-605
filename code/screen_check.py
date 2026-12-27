"""Cross-check the retained empirical examples and discrepancy totals in section 7.
Invoke with the directory of verified reports and that of regenerated result CSVs.
"""
from decimal import Decimal as D
from csv import DictReader
from pathlib import Path
import sys
from sources import files,cells
from spread import envelope
from study import money

def rows(out,name,month):
    with (out/(name+'.csv')).open(encoding='ascii') as f:
        return [x for x in DictReader(f) if x['period']==month]

def check(f,out):
    month=f.stem[5:]
    examples={'202610':{('CRCL','ROUND','200000')},
              '202611':{('USDE','ROUND','50000'),('SMX','ROUND','1000')}}[month]
    positive={(v['symbol'],v['flag'],v['band']):v for v in rows(out,'binding',month)}
    target,=[v for v in rows(out,'spread',month) if v['group']=='common_cap']
    baseline,=[v for v in rows(out,'stress',month)
               if v['clock_ms']==v['price_dollars']=='0.0000005']
    n=0
    hits=0
    amount=D(0)
    for r in cells(f):
        status,bounds=envelope(r)
        m=money(r)
        keep=(status=='strict' and not m['covered_fail'] and not bounds[4])
        n+=keep
        if r.key not in positive:continue
        row=positive.pop(r.key)
        # This equivalence is checked only on the positive cells of these two files.
        assert keep==(not (m['spread_fail'] or m['covered_fail'] or m['over']))
        if not keep:continue
        hits+=1
        amount+=D(row['all_floor'])
        examples.discard(r.key)
    assert not positive and not examples
    assert n==int(target['strict_rows'])
    assert hits==int(baseline['clean_cells'])
    # Each summand and the final sum have at most half a nanodollar of
    # rounding error in the file. The stress program sums exact rationals.
    exact_rounded=D(baseline['clean_floor'])
    assert abs(amount-exact_rounded)<=D('0.0000000005')*(1+hits)
    print(month,'last sample',n,'positive',hits,'baseline discrepancy',exact_rounded,
          'all named examples retained',flush=True)

if __name__=='__main__':
    for f in files(sys.argv[1]):check(f,Path(sys.argv[2]))

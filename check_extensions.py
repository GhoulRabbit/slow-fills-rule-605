"""Check conditional-clock and selection calculations against all new table rows."""
import argparse
import csv
from decimal import Decimal as D
from pathlib import Path
from math import isclose

BASE=Path(__file__).resolve().parent
REF=BASE/'results'
REPORTS=('IBBD202608','IBBD202609','IBBD202610')
MONTHS=('Aug','Sep','Oct')
FILTERS=[
    ('all','All cells'),
    ('both','Both checks'),
    ('dollar5',r'Midpoint at least \$5'),
    ('count100','At least 100 orders'),
    ('remove_late_20','Drop 20 by late volume'),
    ('remove_b5_1','Drop lowest two-bin term'),
    ('remove_f5_1','Drop highest full term'),
    ('remove_f5_5','Drop top five full terms'),
]

def data(folder,name):
    def read(path):
        with (path/(name+'.csv')).open(encoding='utf8') as g:
            return list(csv.DictReader(g))
    actual=read(folder)
    if folder.resolve()!=REF.resolve():
        ref=read(REF)
        assert len(actual)==len(ref)
        for a,b in zip(actual,ref):
            assert list(a)==list(b)
            for k in a:
                if a[k]!=b[k]:
                    assert name=='clocks' and isclose(float(a[k]),float(b[k]),
                                                      abs_tol=2e-6,rel_tol=2e-12),(name,k,a[k],b[k])
    return actual

def mathcell(x,places=2):
    return r'\('+f'{x:.{places}f}'+r'\)'

def report_line(label,*cells):
    return ' & '.join([label,*cells])+r' \\'

def rows(folder):
    screens=data(folder,'screens')
    grid=data(folder,'clocks')
    roots=data(folder,'clock_roots')
    B={(r['report'],r['filter']):r for r in screens}
    G={(r['report'],r['model'],D(r['eta'])):r for r in grid}
    R={(r['report'],r['model'],r['target']):r for r in roots}
    assert len(B)==len(screens) and len(G)==len(grid)==78 and len(R)==len(roots)==18
    for r in screens:
        assert abs(D(r['min5'])-D(r['bin5'])-D(r['gain5']))<=D('.0002')
        assert D(r['gain5'])>=0
    a=[]; b=[]
    for name,month in zip(REPORTS,MONTHS):
        for k in ('min4','min5','bin4','bin5'):
            assert abs(D(B[name,'one_to_99_large'][k])+D(B[name,'other_cells'][k])
                        -D(B[name,'all'][k]))<=D('.0002')
        for model in ('under','replace'):
            v=[G[key] for key in sorted(G) if key[:2]==(name,model)]
            assert len(v)==13
            for x,y in zip(v,v[1:]):
                for key in ('excess','outside_min','floor4','floor5'):
                    assert D(x[key])+D('.000001')>=D(y[key])
                for key in ('outside_max','ceil4','ceil5'):
                    assert D(x[key])<=D(y[key])+D('.000001')
            for row in v:
                assert D(row['floor5'])<=D(row['floor4'])<=D(row['ceil4'])<=D(row['ceil5'])
                assert abs(D(row['excess'])-D(row['late'])*(D(row['outside_min'])-
                    D(row['mix']))/100)<D('.00001')
        def pct(model,key):
            v=R[name,model,key]
            assert v['status']=='crossing'
            assert D(v['value_left'])>0>=D(v['value_right'])
            assert 0<D(v['right'])-D(v['left'])<D('.000000004')
            p,q=[mathcell(100*D(v[s]),3) for s in ('left','right')]
            assert p==q,(v,p,q)
            return p
        mid=G[name,'replace',D('.01')]
        a.append(report_line(month, mathcell(D(mid['outside_min'])),
                   mathcell(D(mid['floor4'])/1000,1),
                   pct('under','excess'),pct('under','floor4'),
                   pct('replace','excess'),pct('replace','floor4')))
    for f,label in FILTERS:
        u=B['IBBD202610',f]
        b.append(report_line(label,mathcell(D(u['late_pct_kept'])),
                 *(mathcell(D(u[k]),0)for k in ('bin5','min5','gain5'))))
    return {'clock':a,'selection':b}

def main():
    if not __debug__:raise RuntimeError('Run without -O')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path,nargs='?',default=REF)
    p.add_argument('--print-rows',action='store_true')
    args=p.parse_args()
    count=0
    for tag,lines in rows(args.folder).items():
        block='\n'.join([f'% begin {tag}',*lines,f'% end {tag}'])
        if args.print_rows:print(block)
        else:
            f={'clock':'clock_results.tex','selection':'screen_results.tex'}[tag]
            assert (BASE/f).read_text(encoding='utf8').count(block)==1,tag
            count+=len(lines)
    if not args.print_rows:print(count,'additional numerical rows agree with their source tables.')

if __name__=='__main__':main()

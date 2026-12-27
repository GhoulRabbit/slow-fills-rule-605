"""Exact input and validation. Only the two IBBD detail reports in sources.csv."""
from pathlib import Path
from csv import DictReader
from zipfile import ZipFile
from hashlib import file_digest
from urllib.request import Request, urlopen
import sys
from dataclasses import dataclass
from itertools import accumulate
if not __debug__:
    raise SystemExit('Use Python with assertions enabled.')
HERE = Path(__file__).resolve().parent.parent
U=10**6
# Time in half-millionths of a millisecond. Intervals are left-closed.
L=(0,200000,2000000,20000000,2000000000,20000000000,60000000000,600000000000)
H=L[1:]+(172800000000000,)  # one day, used for the strict-feasibility witness
HEADER='''DsgntParticipant RprtEntityCd RptDate Symbol LotSizeFlag OrderSize OrderType
CvrdOrderCnt CvrdOrderSize CvrdOrderQty CvrdOrderCnclQty CvrdOrderExctdQty CvrdOrderExctdAwayQty
CvrdOrderQtyto100microsec CvrdOrderQtyto1millisec CvrdOrderQtyto10millisec CvrdOrderQtyto1sec CvrdOrderQtyto10sec CvrdOrderQtyto30sec CvrdOrderQtyto5min CvrdOrderQtyOthr
AvgRealSprd50millisec AvgRealSprdPct50millisec AvgRealSprd1sec AvgRealSprdPct1sec AvgRealSprd15sec AvgRealSprdPct15sec AvgRealSprd1min AvgRealSprdPct1min AvgRealSprd5min AvgRealSprdPct5min
ExctdOrderMidPtAvg ExctdOrderAvgQuotSprd AvgEffctvSprd AvgEffctvSprdPct AvgEFQPct
ExctdPIOrdersQty ExctdPIOrdWghtdAvgAmtPerShare ExctdPIOrdWghtdAvgTime ExctdOrderAtQuotQty ExctdAtQuotOrdWghtdAvgTime ExctdOrderOutQuotQty ExctdOutQuotOrdWghtdAvgAmt ExctdOutQuotOrdWghtdAvgTime
ExctdPIOrderRltvBestPrQty ExctdPIOrderRltvBestPrWghtdAvg ExctdOrderAtBestPrQty ExctdOrderOutBestPrQty ExctdOrderOutBestPrWghtdAvgAmt
ExctdOrderSizeBnchmrkQty ExctdSIOutsizedQty FilledOrderCnt RegExctdOrderQty RegExctdOrderOnXchngQty FilledOrderWghtdAvgTime'''.lower().split()

def sources():
    with (HERE/'sources.csv').open(encoding='ascii') as f:
        return list(DictReader(f))

def validate(f,row):
    stem=f'IBBD.{row["period"]}'
    assert f.stat().st_size==int(row['bytes'])
    with f.open('rb') as h:
        assert file_digest(h,'sha256').hexdigest()==row['zip_sha256']
    with ZipFile(f) as z:
        member,=z.infolist()
        assert member.filename==stem+'.txt' and member.file_size==int(row['member_bytes'])
        with z.open(member) as h:
            assert file_digest(h,'sha256').hexdigest()==row['member_sha256']

def files(folder,download=False):
    folder=Path(folder)
    for row in sources():
        url=row['url']
        f=folder/('IBBD.'+row['period']+'.zip')
        assert url=='https://www.interactivebrokers.com/ibbd605Reports/'+f.name
        if download and not f.exists():
            folder.mkdir(parents=True,exist_ok=True)
            p=f.with_suffix('.partial')
            with urlopen(Request(url,headers={'User-Agent':'Rule605-research/2.0'}),timeout=120) as r:
                raw=r.read(1+int(row['bytes']))
            assert len(raw)==int(row['bytes'])
            with p.open('xb') as h: h.write(raw)
            validate(p,row)
            f.hardlink_to(p)
            p.unlink()
        validate(f,row)
        yield f

def micro(v):
    if not v:return 0
    if v[0]==45:return -micro(v[1:])
    l,_,r=v.partition(b'.')
    assert l.isdigit() and len(r)<=6 and (not r or r.isdigit())
    return int(l+r.ljust(6,b'0'))

def least(b,q,l=L):
    z=0
    for t,v in zip(l,b):
        u=min(q,v)
        z+=t*u
        q-=u
        if q==0:return z
    assert q==0
    return z

@dataclass(slots=True)
class Row:
    key:tuple
    b:tuple
    q:tuple
    u:tuple
    m:tuple
    prices:tuple
    quote:int
    eff:int
    mid:int
    covered:int
    loc:tuple

    def check(self):
        I,A,W=self.q
        J,B,V=self.u
        T=sum(self.q)
        assert T==sum(self.u)==sum(self.b)>0
        assert min(self.b+self.q+self.u+self.m+self.prices+(self.quote,))>=0
        assert J<=I and W<=V
        # Gross amount totals can be strictly ordered, even inside the
        # rounding intervals. The midpoint has slack for positive prices.
        p,r,s,t=self.prices
        assert (I*(2*p+1)>J*max(2*s-1,0) or I==0)
        assert (V*(2*t+1)>W*max(2*r-1,0) or V==0)
        assert 4*T*self.mid > T*(2*self.quote+1)+2*W*(2*r+1)
        # Every positive subset has strict room at both endpoints, even
        # under a one-day cap. The general calculation has an open last bin.
        for mask in range(1,8):
            v=m=0
            for i in range(3):
                if mask & (1<<i):
                    v+=self.q[i]
                    m+=self.q[i]*self.m[i]
            if not v:continue
            assert least(self.b,v)<m+v
            assert least(self.b[::-1],v,H[::-1])>m-v

def cells(f):
    seen=set()
    positive=0
    with ZipFile(f) as z,z.open(z.namelist()[0]) as h:
        header=next(h).decode('utf-8-sig').strip().lower().split('|')
        assert header==HEADER,[(a,b) for a,b in zip(header,HEADER) if a!=b]
        for line in h:
            if b'|MXXNN|' not in line:continue
            r=line.rstrip(b'\r\n').split(b'|')
            assert len(r)==55 and r[6]==b'MXXNN'
            assert r[1]==b'IBBD' and r[2].decode()==f.stem[5:]
            key=tuple(v.decode() for v in r[3:6])
            assert key not in seen
            seen.add(key)
            assert all(r[j] for j in range(13,21))
            b=tuple(map(micro,r[13:21]))
            get=lambda *k: tuple(micro(r[j-1]) for j in k)
            q=get(37,40,42)
            u=get(45,47,48)
            if not sum(b):
                assert sum(q)==sum(u)==0
                continue
            assert all(r[j-1] for j in (32,33,34,37,40,42,45,47,48))
            for k,v in zip((38,39,41,43,44,46,49),(q[0],q[0],q[1],q[2],q[2],u[0],u[2])):
                assert v==0 or r[k-1]
            row=Row(key,b,q,u,tuple(2*v for v in get(39,41,44)),get(38,43,46,49),
                *get(33,34,32,10),get(12,13))
            row.check()
            positive+=1
            yield row
    print(f.name,'ordinary rows',len(seen),'positive',positive,flush=True)

if __name__=='__main__':
    for f in files(sys.argv[1],download='--download' in sys.argv):
        print('Verified',f.name,flush=True)
        if '--scan' in sys.argv:
            for row in cells(f):pass

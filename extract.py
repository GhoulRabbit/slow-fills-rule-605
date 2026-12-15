"""Read selected execution statistics for ordinary market orders."""
from pathlib import Path
from zipfile import ZipFile
import io, sys,hashlib
import numpy as np
from collections import Counter

COLUMNS = [*range(13,21),36,39,41,38,40,43,7,9,11,12,31,32,33,37,42]
HEADER='''DsgntParticipant|RprtEntityCd|RptDate|Symbol|LotSizeFlag|OrderSize|OrderType|CvrdOrderCnt|CvrdOrderSize|CvrdOrderQty|CvrdOrderCnclQty|CvrdOrderExctdQty|CvrdOrderExctdAwayQty|CvrdOrderQtyto100microsec|CvrdOrderQtyto1millisec|CvrdOrderQtyto10millisec|CvrdOrderQtyto1sec|CvrdOrderQtyto10sec|CvrdOrderQtyto30sec|CvrdOrderQtyto5min|CvrdOrderQtyOthr|AvgRealSprd50millisec|AvgRealSprdPct50millisec|AvgRealSprd1sec|AvgRealSprdPct1sec|AvgRealSprd15sec|AvgRealSprdPct15sec|AvgRealSprd1min|AvgRealSprdPct1min|AvgRealSprd5min|AvgRealSprdPct5min|ExctdOrderMidPtAvg|ExctdOrderAvgQuotSprd|AvgEffctvSprd|AvgEffctvSprdPct|AvgEFQPct|ExctdPIOrdersQty|ExctdPIOrdWghtdAvgAmtPerShare|ExctdPIOrdWghtdAvgTime|ExctdOrderAtQuotQty|ExctdAtQuotOrdWghtdAvgTime|ExctdOrderOutQuotQty|ExctdOutQuotOrdWghtdAvgAmt|ExctdOutQuotOrdWghtdAvgTime|ExctdPIOrderRltvBestPrQty|ExctdPIOrderRltvBestPrWghtdAvg|ExctdOrderAtBestPrQty|ExctdOrderOutBestPrQty|ExctdOrderOutBestPrWghtdAvgAmt|ExctdOrderSizeBnchmrkQty|ExctdSIOutsizedQty|FilledOrderCnt|RegExctdOrderQty|RegExctdOrderOnXchngQty|FilledOrderWghtdAvgTime'''.split('|')

def read(f):
    codes = Counter()
    keys, data = [], []
    with ZipFile(f) as z:
        members = [t for t in z.namelist() if t.lower().endswith('.txt')]
        assert len(members)==1
        with io.TextIOWrapper(z.open(members[0]), encoding='utf-8-sig') as g:
            header = next(g).rstrip('\r\n').split('|')
            assert all(header[j].lower()==HEADER[j].lower() for j in [1,2,3,4,5,6]+COLUMNS),[f,[(j,header[j],HEADER[j]) for j in [1,2,3,4,5,6]+COLUMNS if header[j].lower()!=HEADER[j].lower()]]
            for line in g:
                row = line.rstrip('\r\n').split('|')
                assert len(row)==55
                if row[6]!='MXXNN': continue
                codes[row[1],row[2]]+=1
                assert all(row[j] for j in range(13,21))
                assert all(row[j] for j in (36,39,41)) or not any(float(v) for v in row[13:21])
                assert all(row[j] or float(row[i] or 0)==0 for i,j in [(36,38),(39,40),(41,43)])
                assert all(row[j] or not float(row[i] or 0) for i,j in ((36,37),(41,42)))
                keys.append('|'.join(row[3:6]))
                data.append([float(row[j] or 0) for j in COLUMNS])
    assert len(codes)==1 and len(set(keys))==len(keys),(f,codes,len(keys),len(set(keys)))
    return ''.join(next(iter(codes))),np.array(keys),np.array(data)


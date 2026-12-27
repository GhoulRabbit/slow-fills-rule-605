"""Small exact tests unrelated to the empirical LP solver."""
from itertools import combinations_with_replacement,product
from fractions import Fraction as F
from collections import defaultdict
def reversal(m,n):
    paths=list(combinations_with_replacement((0,1,2),m))
    observed=defaultdict(set)
    for seq in combinations_with_replacement(paths,n):
        I=tuple(z.count(0) for z in zip(*seq))
        W=tuple(z.count(2) for z in zip(*seq))
        seen=sum(u[0]==0 and u[-1]==2 for u in seq)
        observed[I,W].add(seen)
    for (I,W),hits in observed.items():
        lower=max(0,I[0]+W[-1]-n)
        upper=min(I[0]-i+W[-1]-w for i,w in zip(I,W))
        assert hits==set(range(lower,upper+1))
    return len(observed)
def reverse_checks():
    tests=0
    for a,b,c,d in product(range(6),repeat=4):
        D=a+b;S=c+d
        for x in range(10):
            t=F(x,10);lam=t/(1-t)
            y=min(a,lam*c)+min(b,lam*d)
            assert y<=min(D,lam*S)
            call=max(0,a-t*(a+c))+max(0,b-t*(b+d))
            assert (1-t)*(D-y)==call
            tests+=1
    return tests
if __name__=='__main__':
    n=sum(reversal(m,k) for m in range(2,7) for k in range(1,6))
    print(n,'distinct nested margin panels checked, up to six benchmarks and five unit shares')
    print(reverse_checks(),'hinge/curve identities')

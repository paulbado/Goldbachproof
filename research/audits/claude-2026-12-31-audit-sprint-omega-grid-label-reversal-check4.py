# independent finite check of the P=1009, N=102410 diagnostic (sieve-polynomial-local-majority §5)
from sympy import primerange, factorint
from fractions import Fraction as F
import math
P=1009; N=102410
labels=[l for l in primerange(3,P+1)]; m=len(labels)
u0=F(9,16); s0=F(597,400); d=F(1,3000)
K=math.log(N)/math.log(P); print('m',m,'K',K)
cnt=0
for l in labels:
    n=N-l; ps=sorted(factorint(n))
    for i,q in enumerate(ps):
        for r in ps[i+1:]:
            # u>9/16: q^16>P^9 ; t<=1: r<=P ; s0<u+t: (qr)^400>P^597 ; u+t<=K-d: (qr)^3000*P<=N^3000
            if q**16>P**9 and r<=P and (q*r)**400>P**597 and (q*r)**3000*P<=N**3000: cnt+=1
print('hits',cnt,'J',F(cnt,m))

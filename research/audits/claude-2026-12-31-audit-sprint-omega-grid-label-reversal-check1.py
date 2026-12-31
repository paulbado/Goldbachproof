from mpmath import mp, mpf, log, quad
mp.dps=30
def G(K,th): return K-th-4*log((6-K-3*th)/(3-K))
tab=[((5/3,1.7),.9076,.00353193),((1.7,1.75),.9052,.00343171),((1.75,1.85),.9021,.00374183),((1.85,1.9),.8974,.00392332),((1.9,1.95),.8958,.00369581),((1.95,2),.8948,.00395878)]
for (a,b),th,g in tab:
    a=mpf(5)/3 if a==5/3 else mpf(a); b=mpf(b); th=mpf(th)
    m=min(G(a,th),G(b,th)); 
    # brute min
    bm=min(G(a+(b-a)*i/2000,th) for i in range(2001))
    print(float(a),float(b),float(th),float(m),float(bm),g, float(m)>=g, '2th-1',float(2*th-1))
th=mpf('.9076'); print('th=.9076 over [5/3,2]:',float(min(G(mpf(5)/3+(mpf(1)/3)*i/4000,th) for i in range(4001))))
# integral check
K=mpf(1.8); th=mpf(.9)
print(quad(lambda t:12/(6-K-3*t),[th,1]), 4*log((6-K-3*th)/(3-K)))
print('(2):', (mpf('.4086'))/(1+mpf('1e-4'))-mpf('.4076'))
print('.8152*.6=',.8152*.6)
# smallest theta per band such that G>=.003 (needed margin .002+.001)
from mpmath import findroot

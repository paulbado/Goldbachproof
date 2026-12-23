"""Rational budgets, exact ratio counts and finite adversarial witness subsets."""
from fractions import Fraction as F
from math import isqrt, log, gcd
from random import Random
from bisect import bisect_left,bisect_right
assert __debug__
K=F(5,3)
m=F(766,1000)
a=F(8829,10000)
def log_hi(x):
    y=(x-1)/(x+1)
    assert 0<=y<1
    return 2*sum(y**j/j for j in range(1,26,2))+2*y**27/(27*(1-y*y))
cuts=[0,5690,5840,5990,6140,6290,7660]
for i,(vv,ww) in enumerate([(8829,9840),(9169,9750),(9225,9660),(9281,9570),(9338,9480),(9394,9394)]):
    r,R,v,w=[F(j,10000) for j in (cuts[i],cuts[i+1],vv,ww)]
    assert a<=v<=w<=1 and 2*a<1+m
    f=(m+r)/2
    u=(5-K-2*v)/6-F(1,5000)
    if v>a:
        assert v-u<f and K-1<f and 6*u+K+2*v<5
        assert F(1,2)+v<K and (m-r)/2+v-F(1,2)<K-1
    def lam(t):return 2+m-R-2*t-F(1,5000)
    for t in (v,w):
        z=lam(t)
        assert 0<z<F(1,2)
        assert 2*t+2*z-m<2 and 2*t+z+R-m<2
    cost=a+4*(v-a)+log_hi(lam(v)/lam(w))+6*log_hi(1+F(3,2)*(1-w))
    assert cost<K*(1-F(4,1000))
    print(i, 'C upper %.10f, threshold lower %.10f'%(float(cost),float(1-cost/K)))
# Near collisions in the positive-k part. Test both counting bounds in each J block.
R=Random(20261223)
cases=edges=groups=0
for trial in range(180):
    P=R.choice([41,103,503,2003,10007])
    X=round(P**(5/3))
    H=R.randint(4,100)
    L=R.choice([1,2,4])
    span=P*H*L
    grid=list(range((X+1)//2,X,P))
    centers=sorted(R.sample(grid,R.randint(1,min(26,len(grid)))))
    C=len(centers)
    B=2**R.randrange(H.bit_length()-1)
    # For each near ratio k'/k the denominator is the reduced k.
    for x in centers:
        cnt={}
        for k in range(B,2*B):
            for kp in range(B,2*B):
                j=k//gcd(k,kp)
                J=1<<(j.bit_length()-1)
                lo=bisect_left(centers,(k*x-span+kp-1)//kp)
                hi=bisect_right(centers,(k*x+span)//kp)
                cnt[J]=cnt.get(J,0)+hi-lo
                edges+=hi-lo
        for J,z in cnt.items():
            assert z<=128*H*J*L
            assert z*J*X<=128*C*(B*X+J*J*span)
            groups+=1
        cases+=1
print('rows, near pairs, dyadic tests',cases,edges,groups)
# Repetition obstruction to replacing the square-root loss by an absolute constant
# by a maximum-row bound. Ratios u/v give H/max(u,v) ordered multiples.
for R0 in (3,6,12,24):
    H=R0**2*4
    ratios={F(i,j) for i in range(R0,2*R0) for j in range(R0,2*R0) if F(3,4)<=F(i,j)<=F(5,4)}
    W=sum(H//max(r.numerator,r.denominator) for r in ratios)
    assert 2*R0*W>=H*len(ratios)
    print('star size, weighted degree over H',len(ratios),W/H)
# Whole critical block, worst ceil(P^.766) even heights.
worst=(100,)
total=0
for P in [29,47,71,101,151,211,307,503,1009,2003,4001]:
    low=round(P**(5/3))
    while low**3<P**5:low+=1
    top=2*low
    while top**3>8*P**5:top-=1
    ps=[p for p in range(2,P+1) if all(p%j for j in range(2,isqrt(p)+1))]
    smooth=bytearray(top+1)
    smooth[1]=1
    for q in ps:
        for i in range(q,top+1,q):smooth[i]|=smooth[i//q]
    V=sorted(sum(1-smooth[N-l] for l in ps[1:]) for N in range(low+low%2,top+1,2))
    total+=len(V)
    M=1
    while M**500<P**383:M+=1
    worst=min(worst,(sum(V[:M])*log(P)/(P*M),P,M))
    assert V[M-1]*log(P)/P>.004
print('heights and minimum',total,worst)

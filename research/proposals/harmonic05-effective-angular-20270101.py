from fractions import Fraction as F
L=10**9;c=F('.071');delta=F('.0000019')
err=(F(216*21+303)*F('.025')+2)/L
assert err<F('.00000013')
for h,U,Ugrid in [(F('.02465'),F('.0014485'),F('.0014484')),(F('.01855'),F('.0011475'),F('.0011474'))]:
    mu=c*h-h*h/2
    assert Ugrid-mu-err>delta
    assert (U-F(16,L))/F('1.00005')>Ugrid
    print('h, mean, margin after uniform error',float(h),float(mu),float(Ugrid-mu-err))
assert F('1.01624')*(c+F(7,L))<F('.073')
assert F('.025')>F('.02465')+F(14,L)
C=2*F('.71')*F('.073')/delta**2
assert C<3*10**10
assert F(30,1)/(F('.47')**3*L**2)<delta**2/2
assert 9*F('.072')*23+1<16
assert (1+F('0.00004')*L/(L-12))*(1+F(1,10**5*L))**2<F('1.00005')
assert F(7,10)*(10**5+1)<10**5
assert F('.0371')*F('.69')/(1+F('.0371')*F('.69'))>F(1,50)
print('explicit low+constant error',float(err),'fixed E coefficient',float(C),'moving <1e18')
# Exact finite CRT algebra using rational proxy weights only.
from math import isqrt
from random import Random
rng=Random(27010105)
def primes(n):
    a=[True]*(n+1);a[:2]=[False,False]
    for i in range(2,isqrt(n)+1):
        if a[i]:a[i*i::i]=[False]*(((n-i*i)//i)+1)
    return [i for i in range(3,n+1,2) if a[i]]
tests=0
for P in (101,257,1009,4001,10007):
    ps=primes(P);m=len(ps);s=isqrt(P)
    weights={(p,r):F(p.bit_length()*r.bit_length(),P.bit_length()**2) for p in ps if p<=s for r in ps if p<r<=s and s<p*r<=P**.8}
    for N in [P+1,P**2]+[rng.randrange(P,P**2) for _ in range(8)]:
        A={p:F(sum((N-l)%p==0 for l in ps),m) for p in ps if p<=s}
        W=C0=E0=Z=0
        for (p,r),w in weights.items():
            npr=sum((N-l)%(p*r)==0 for l in ps)
            W+=w*F(npr,m);C0+=w/F(p*r)
            E0+=w*((A[p]-F(1,p))/r+(A[r]-F(1,r))/p)
            n1=m*A[p];n2=m*A[r]
            Z+=w*(p*r*npr-p*n1-r*n2+m)/(p*r*m)
        assert W==C0+E0+Z
        tests+=1
print('exact finite primitive decompositions',tests)
h,U,Ugrid,dd=map(F,['.02408','.001422','.001421','.0000011'])
mu=c*h-h*h/2
assert Ugrid-mu-F('.00000013')>dd
assert 2*F('.71')*F('.073')/dd**2<9*10**10
assert F(30)/(F('.47')**3*L**2)<dd**2/2
assert (U-F(16,L))/F('1.00005')>Ugrid
# For moving radius use (2.00002)^(.04816) <= 2.00002; coarse factor still suffices.
assert 100000*9*10**10*F('2.00002')*50<10**18
print('semiprime candidate cutoff genuine-statistic bound',float(mu),float(Ugrid-mu-F('.00000013')))

"""One-sided rational checks for the collision and paired-row estimates.
Run with python3 scripts/collective_20261219.py (assertions enabled).
"""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run Python with assertions enabled.")


def log_upper(x):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    return 2*sum(z**i/i for i in range(1,22,2))+2*z**23/(23*(1-z**2))

# Lower bounds on the collision score and on the excess mass.
c=F(7,6)-F(2,499)-F(2,1000)
w=F(4989,10000)
assert c*c/w>F(27,10)
assert c-w/4>F(1035,1000)
assert (c-F(232,100)*w)/(16-F(232,100))>F(23,100000)
assert F(7,3)**2*w>F(27,10)
assert F(7,3)*w>c

# Endpoints of the three convexity tests for the exceptional count.
b=F(9006,10000)
for K in (F(5,3),F(18001,10000)):
    eps=K-b-F(36,7)*log_upper((18-4*K-7*b)/(11-4*K))
    print(K,float(eps))
    assert eps>F(2,10000)
b=F(932,1000)
for K in (F(18,10),F(21001,10000)):
    eps=K-b-8*log_upper(1+F(136,1000)/(3-K))
    print(K,float(eps))
    assert eps>F(9,1000)

b = F(".937")
for K in (F(5,3),F(21001,10000)):
    eps=K-b-8*log_upper(1+2*(1-b)/(3-K))
    print("without signed input",K,float(eps))
    assert eps>F(".007")

def log_lower(x):
    assert 1 <= x <= 2
    z=(x-1)/(x+1)
    return 2*sum(z**i/i for i in range(1,22,2))


# Paired-row score and loss when rows are removed.
a=F(".94")
V=1-a-a*log_lower(1/a)
assert 16*V<1
assert 18/(1+F(3,2)*(1-a))>16
J=a-F(1,2)-a/2*log_lower(2*a)+a/2*log_upper(1/a)
b=F(".999998")
gamma=F(".00002")
kappa=F("1.001")
lo_cut=F(".500001")
assert 2-2*lo_cut==b
assert 2/(lo_cut*(1-lo_cut))<F("8.1")
loss=F(3,2)*(16*(1-b)/b+gamma*log_upper(F(2))
             +F("8.1")*(lo_cut-F(".5"))+2*F(".000001"))
assert loss < F(".000085")
for z, lo, hi in [(F(".615"),F(5,3),F("1.71")),
                   (F(".75"),F("1.71"),F(2))]:
    assert 3*z>hi
    for t in [F(".5"),z,a,F(1)]:
        val=min(t,a)-a/2+(a/2)*max(z-t,0)/(3*z-hi)
        assert 0<=val<=F(1,2)
    for K in (lo,hi):
        I=J+a/2*(z*log_upper(2*z)-z+F(".5"))/(3*z-K)
        T=K-F(".5")-a-(12+16*(K-F(5,3)))*V+16*(1-a)**3/6
        assert T-loss > F(".204")
        if K==F(5,3):
            assert T>F(".2051972206") and I<F(".2048366710")
        assert T-I>F(".000360")
        assert T-kappa*I>F(".000155")
        assert T-kappa*I-loss>F(".000071")
        print("paired",z,K,"I <=",float(I),"T >=",float(T),
              "net gap >=",float(T-kappa*I-loss))
assert F(".000070")/16 > F(".000004")
print("All rational comparisons passed.")


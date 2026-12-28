from fractions import Fraction as F
from functools import lru_cache
from math import factorial, floor, ceil

S = 10**12

@lru_cache(None)
def near_log(r):
    assert 1 <= r <= 2
    z = (r-1)/(r+1)
    a = 2*sum(z**(2*k+1)/(2*k+1) for k in range(20))
    b = a + 2*z**41/(41*(1-z*z))
    return floor(S*a), ceil(S*b)

@lru_cache(None)
def log_bounds(r):
    assert r >= 1
    k = 0
    while r > 2:
        r /= 2
        k += 1
    a,b = near_log(r)
    c,d = near_log(F(2))
    return a+k*c,b+k*d

def diff(a,b):
    # log(b/a) using enclosures of log(a/.001), log(b/.001)
    x,y = log_bounds(1000*a),log_bounds(1000*b)
    return max(0,y[0]-x[1]),max(0,y[1]-x[0])

def poly(x,y,k,upper):
    # Outward bound for P_k(t)=sum (-t)^j/j!, x/S<=t<=y/S.
    v = S
    for j in range(1,k+1):
        d = factorial(j)*S**(j-1)
        if j%2 == 0:
            v += (y**j+d-1)//d if upper else x**j//d
        else:
            v -= x**j//d if upper else (y**j+d-1)//d
    return v

J=20000
rows=[]
for j in range(J//20,J//10):
    v0,v1=F(j,J),F(j+1,J)
    a=max(F(1,1000),F(100005,10**6)-v0)
    b=min(F(49,1000),(F(99995,10**6)-v1)*F(5,3))
    if b>a:
        l,u=diff(a,b)
        w0,w1=log_bounds(v1/v0)
        rows.append((a,b,l,u,w0,w1,poly(l,u,5,False),poly(l,u,8,True)))

T1=sum(w0*max(0,S-p8) for a,b,l,u,w0,w1,p5,p8 in rows)
T2=0
# rows sorted in v, both endpoints nonincreasing. For i<=j overlap
# is (a_i,b_j] if b_j>a_i. Use 2 for ordered distinct bins.
for i,(a,b,l,u,w0,w1,p5,p8) in enumerate(rows):
    for j in range(i,len(rows)):
        c,d,m,n,z0,z1,q5,q8=rows[j]
        lo,hi=diff(a,d) if d>a else (0,0)
        U0,U1=max(0,l+m-hi),u+n-lo
        hit=max(0,S-p5-q5+poly(U0,U1,6,True))
        T2+=(1 if i==j else 2)*w1*z1*hit
P12=F(T1,S**2)-F(T2,2*S**3)

# Additional disjoint event: exactly 3 primes in (.025,.049],
# in distinct cells, with valid triple, and no prime in (.05,.1].
J=10000
w=[0]*490
for j in range(250,490):
    w[j]=log_bounds(F(j+1,j))[0]
pref=[0]
for x in w:
    pref.append(pref[-1]+x)
T3=0
for i in range(250,490):
    for j in range(i+1,490):
        k0=max(j+1,1001-i-j)
        k1=min(489,(4999-5*(i+j+2))//3-1)
        if k0<=k1:
            T3+=w[i]*w[j]*(pref[k1+1]-pref[k0])
# log(.049/.025)+log(.1/.05)=log(98/25).
a,b=log_bounds(F(98,25))
Pvoid=poly(a,b,3,False)
assert Pvoid>0
Pextra=F(T3*Pvoid,S**4)
print("rows",len(rows),"first lower",float(F(T1,S**2)),
      "second upper",float(F(T2,S**3)))
print("grouped",float(P12),"triple volume",float(F(T3,S**3)),
      "void lower",float(F(Pvoid,S)), "extra",float(Pextra))
print("total lower",float(P12+Pextra))
assert P12>F(167,1000)
assert Pextra>F(36,10000)
assert P12+Pextra>F(17087637,10**8)
assert P12+Pextra>F(17,100)

# Finite checks of the pointwise void and grouped inclusion-exclusion
# inequalities, independent of the prime-factor asymptotics.
from math import comb
def Cvoid(n,k):
    return sum((-1)**j*comb(n,j) for j in range(min(k,n)+1))
for n in range(101):
    for k in range(9):
        if k%2:
            assert Cvoid(n,k)<=int(n==0)
        else:
            assert Cvoid(n,k)>=int(n==0)
sets=[{0,1,2},{1,2,3},{0,3,4}]
for mask in range(1<<5):
    Fset={i for i in range(5) if mask>>i&1}
    W=[int(bool(Fset & A)) for A in sets]
    Z=sum(W)
    assert Z-Z*(Z-1)//2 <= int(Z>0)
    for i in range(3):
        for j in range(i,3):
            a=len(Fset & sets[i]); b=len(Fset & sets[j])
            u=len(Fset & (sets[i]|sets[j]))
            assert 1-Cvoid(a,8)<=W[i]
            assert W[i]*W[j]<=1-Cvoid(a,5)-Cvoid(b,5)+Cvoid(u,6)
print("909 void bounds and 32 witness patterns checked")

"""PR 139, parity bounds and character stress tests. Run without -O."""
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt
from chatgpt_signed_split_average import certificate

if not __debug__:
    raise RuntimeError("assertions required")


def parity():
    # Lower grid from the heightwise degree verifier, at v=18.
    n, scale = 10000, 10**15
    lo = [scale]*(17*n+1)
    d = [0, F(1)]
    for k in range(2,6):
        L = [0]*len(lo)
        for j in range((k-1)*n,17*n):
            L[j+1] = L[j] + lo[j-n]//(j+1)
        lo = L
        d.append(F(lo[-1],scale))
    c = F(1780,18000)**2
    for s,target in [(4,".11082"),(5,".29342"),(6,".55036")]:
        bounds = [4*c*sum(d[k]*d[l] for k in range(1,s)
                          for l in range(1,s+1-k) if k%2==a and l%2==b)
                  for a,b in product(range(2),repeat=2)]
        print(s,[float(x) for x in bounds])
        assert min(bounds)>F(target)
    assert 4*c>F(".03911") and F(2,5)*c>F(".00391")
    assert c/2>F(".00488")


def symbol(x,p):
    v = pow(x%p,(p-1)//2,p)
    return -1 if v==p-1 else v


def moments(p,m,N):
    rows = [(symbol(a,p),symbol(N-a,p),symbol(N-m*a,p)) for a in range(1,p)
            if (N-a)*(N-m*a)%p]
    if not rows:
        return None
    terms = [(x,y,z,x*y,x*z,y*z,x*y*z) for x,y,z in rows]
    return tuple(F(sum(col),len(rows)) for col in zip(*terms))


def local():
    tests = 0
    for p in range(3,252,2):
        if any(p%i==0 for i in range(2,isqrt(p)+1)):
            continue
        worst = F(0)
        for m in range(p):
            for N in (0,1):
                v = moments(p,m,N)
                if v is None:
                    continue
                tests += 1
                if N==0:
                    assert v[:3]==(0,0,0) and v[-1]==0
                    continue
                if p>=7:
                    assert max(abs(v[4]),abs(v[5]))<=F(1,2) or m==1
                    assert abs(v[4])<=F(1,2)
                if m in (0,1):
                    continue
                if p>=5:
                    assert max(map(abs,v[:3]))<=F(2,p-3)
                    assert max(map(abs,v[3:6]))<=F(2,p-3)
                    assert (v[-1]*(p-3))**2<=4*p
                    if p>=11:
                        assert sum(map(abs,v[3:6]))<=F(3,5)
                worst=max(worst,sum(map(abs,v[3:6])))
        if p in (5,7,11,13,17):
            print("max local pair sum",p,worst)
    print("local tests",tests)


def obstruction():
    # Real primitive character mod 7*11, no assertion about an L-zero.
    Q,m,N=7*11,13,22
    assert N%2==0 and N%m and gcd(Q,N)==11
    rows=[]
    def chi(u):
        return symbol(u,7)*symbol(u,11)
    for a in range(Q):
        if gcd(a*(N-a)*(N-m*a),Q)==1:
            rows.append((chi(a),chi(N-a),chi(N-m*a)))
    print("resonant example",Q,m,N,len(rows),rows.count((-1,-1,-1)))
    assert rows and (-1,-1,-1) not in rows


if __name__=="__main__":
    certificate()
    parity()
    local()
    obstruction()

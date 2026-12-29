"""Exact rational certificate for the Maynard-marked cofactor gain.
External prime-distribution estimates are not tested by this script.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod, gcd, isqrt, log
from random import Random

eta = F(1,2500)
pad = F(1,5000)
step = F(1,4000)
a0, a1 = F(33,2000), F(47,1000)
# Disjoint a intervals, with a b interval valid for its full a-cell.
cells=[]
a=a0
while a+step <= a1:
    A=a+step
    b=F(1,10)+12*eta-a+pad
    B=F(1,10)-4*eta-F(3,5)*A-pad
    if B>b:
        cells.append((a,A,b,B))
    a=A

def log_bounds(r, terms=20):
    """For r>=1, atanh series with rational tail."""
    assert r>=1
    z=(r-1)/(r+1)
    lo=sum((2*z**(2*j+1)/F(2*j+1) for j in range(terms)),F(0))
    hi=lo+2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    return lo,hi

def main():
    assert cells
    for a,A,b,B in cells:
        assert 40*eta+pad < a <= A < F(1,20)-7*eta
        assert b>=F(1,10)+12*eta-a+pad
        assert B<=F(1,10)-4*eta-F(3,5)*A-pad
        assert A+B<F(1,4)
        assert b>a1 # disjoint prime-mark roles
    E0=E1=F(0)
    lA=[];lB=[]
    for a,A,b,B in cells:
        xa,xA=log_bounds(A/a); yb,yB=log_bounds(B/b)
        E0+=xa*yb; E1+=xA*yB
        lA.append(xA);lB.append(yB)
    D1=max(lB)
    # Sweep endpoints; using closed intervals can only increase the bound.
    endpoints=sorted(set(x for a,A,b,B in cells for x in (b,B)))
    D2=max(sum((la for la,(_,_,b,B) in zip(lA,cells) if b<=x<=B),F(0)) for x in endpoints)
    beta=E0-(E1*(D1+D2)+E1**2)/2
    gain=beta*2*eta/(F(1,4)*(F(1,4)+eta))
    print("rectangle count:",len(cells))
    print("E interval:",float(E0),float(E1))
    print("D1,D2 upper:",float(D1),float(D2))
    print("good harmonic density lower:",float(beta))
    print("absolute BV density gain lower:",float(gain))
    assert beta>F(48,1000)
    assert gain>F(6,10000)  # 0.0006, conservative certificate
    assert F(48,1000)*2*eta/(F(1,4)*(F(1,4)+eta))>F(6,10000)
    # Product ranges for all cells and representative dyadic enlarged sizes.
    print("first, last cells:",cells[0],cells[-1])
    for a,A,b,B in cells:
        # Safe log_P(2) perturbation smaller than pad/4.
        e=pad/4
        assert A+e<F(1,20)-7*eta and a>40*eta
        assert b>F(1,10)+12*eta-(a-e)
        assert B+e<F(1,10)-4*eta-F(3,5)*(A+e)
    # Exact combinatorial checks of pair-union Bonferroni.
    for x in range(65):
        assert (x>=1) >= x-x*(x-1)//2
    rng=Random(761)
    tests=0
    for _ in range(1500):
        left=list(range(rng.randrange(1,8)))
        right=list(range(rng.randrange(1,8)))
        edges=[(i,j) for i,j in product(left,right) if rng.randrange(3)==0]
        X=len(edges)
        shared1=shared2=disjoint=0
        for (i,j),(i1,j1) in combinations(edges,2):
            if i==i1: shared1+=1
            elif j==j1:shared2+=1
            else:disjoint+=1
        assert shared1+shared2+disjoint==X*(X-1)//2
        assert int(X>0)>=X-shared1-shared2-disjoint
        tests+=1
    print("exact collision partition checks:",tests)
    # Exact finite local multiplier checks (generic prime marks; the
    # theorem's exponent windows require much larger P than brute force).
    def Fsing(n):
        ans=F(1); p=3
        while p*p<=n:
            if n%p==0:
                ans*=F(p-1,p-2)
                while n%p==0: n//=p
            p+=2
        if n>2: ans*=F(n-1,n-2)
        return ans
    primes=[3,5,7,11,13,17,19,23]
    for _ in range(4000):
        p,q=rng.sample(primes,2)
        v=p*q*rng.randint(1,1000)
        lcm=rng.randint(1,100)
        k=v*lcm
        assert k%(p*q)==0 and (k//(p*q))*p*q==k
        r=rng.randrange(1,10000)*2+1
        d=p*q
        Fr=Fsing(r); Fd=Fsing(d)
        assert Fr <= Fsing(d*r) <= Fr*Fd
    print("exact divisor-factorisation and singular ratio checks: 4000")
    K=F(5,3)
    bet=F(48,1000)
    for a,b in [(F(1295,1000),F(1414,1000)),(F(1410,1000),F(1414,1000))]:
        r=(b+F(1,2)-K)/(a+F(1,2)-K)
        rr=(b+F(1,2)+eta-K)/(a+F(1,2)+eta-K)
        old=tuple(2*x for x in log_bounds(r))
        ext=tuple(2*x for x in log_bounds(rr))
        new=tuple((1-bet)*x+bet*y for x,y in zip(old,ext))
        assert new[1]<old[0]
        print("slab",float(a),float(b),"old/new:",float(old[1]),float(new[1]),"saving at least",float(old[0]-new[1]))
    T=F(1000,1161)/F(119,1000)
    w=K-F(1414,1000)
    required=w+2/T
    assert required>F(5289,10000)
    assert 2/(F(501,1000)-w)>T
    print("required cap-26 density:",float(T))
    print("necessary total level at beta for single-level sieve:",float(required))
    print("old density at s=1.410, K=5/3:",float(2/(F(141,100)-F(7,6))))

if __name__=="__main__":main()

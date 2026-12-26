"""Finite checks only. Run Python 3.10+ with assertions enabled."""
from fractions import Fraction as F
from random import Random
from itertools import product, permutations
from math import prod, lcm, factorial
from collections import Counter
assert __debug__
def exp_lower(x):
    t=F(1)
    for i in range(180,0,-1):
        t=1+t*x/i
    return t
assert exp_lower(F(299,4))>5*10**14*401**6
assert F(24,401)<F(3,4)
assert 2*(F(1,3)+F(1,81))>F(3,5)
assert F(3,1000)/(2*(F(1,3)+F(1,81)))<F('.005')
assert F('.99')-F('.60')*F('1.01')>=F('.384')
assert F('.384')/22>F('0.0001')
assert F(1,10000)*25<F('.005')
assert F('.005')/F('.998')<F('.006')
for d in range(2,121):
    D=d*(d+1)//2
    assert D*F(d-1,d)**(10*d*d)<F('.01')
    assert 2*(D+10*d**3)<22*(d+1)**3
    assert 2*D-d==d*d
def owner():
    rng=Random(261212)
    primes=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59]
    t=0
    for _ in range(12000):
        R=rng.randrange(2,17)
        M=rng.randrange(1,R+1)
        ps=primes[:R]
        # Allow deletions, unused primes, ties, multiple assignments.
        E=[[rng.choice([0,0,0,0,0,1,2,3]) for q in ps] for i in range(M)]
        rows=[prod(p**e for p,e in zip(ps,A)) for A in E]
        counts=[0]*M
        residual=rows[:]
        used=[]
        for j,p in enumerate(ps):
            e=max(A[j] for A in E)
            if e==0:continue
            i=rng.choice([i for i,A in enumerate(E) if A[j]==e])
            counts[i]+=1
            used.append(i)
            residual[i]//=p**e
        assert prod(residual)*lcm(*rows)==prod(rows)
        z=counts.count(0)
        assert R-len(used)+sum(max(c-1,0) for c in counts)==R-M+z
        assert R-sum(counts[i]==1 for i in used)<=2*(R-M+z)
        t+=1
    return t
def lifts():
    tests=0
    for d,p in [(2,3),(2,5),(2,7),(3,5)]:
        assert p>d
        M=p**d
        cnt=Counter()
        # Enumerate all tuples separated modulo p, including zero residues.
        for base in permutations(range(p),d):
            for y in product(*(range(b,M,p) for b in base)):
                key=tuple(sum(a**i for a in y)%(p**i) for i in range(1,d+1))
                cnt[key]+=1
                tests+=1
        assert max(cnt.values())<=factorial(d)*p**(d*(d-1)//2)
        assert max(cnt.values())==min(cnt.values())
    return tests
def finite():
    # Literal witnesses by trial division through P. Includes both ends
    # of finite power bands, without claiming an effective threshold.
    ncase=0
    for P in (11,19,31,53,101,157,211):
        ps=[x for x in range(3,P+1,2) if all(x%p for p in range(2,x))]
        best=len(ps)
        for b in (10,15,25,50,100,200):
            for t in range(30):
                N=P**b+1+2*t
                V=0
                for l in ps:
                    x=N-l
                    for p in ps:
                        while x%p==0:x//=p
                    V+=x>1
                ncase+=1
                best=min(best,V)
        assert best==len(ps)-1
        print("P, labels, smallest V",P,len(ps),best)
    return ncase
print("owner tests, separated tuples",owner(),lifts())
print("finite heights",finite())

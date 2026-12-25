"""Finite falsification tests for the companion proposal. Run without -O."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from random import Random
assert __debug__
assert F(".35")/20 > F(".01")
assert F(".73")+F(".05")+F(1,19)<F(".84")
assert F("1.0002")**2-F(".9998")==F(".00060004")
assert F(10,29)<F(".3594")
assert max(1-F(".1"),(F(".1")+F("1.4"))/2,1-(F(".1")+F(".4"))/2)<F(".91")
rng=Random(251299)
counts=Counter()

def prime_list(P):
    return [x for x in range(3,P+1,2) if all(x%a for a in range(3,isqrt(x)+1,2))]

def valuation(x,q):
    assert x>0
    j=0
    while x%q==0:
        x//=q
        j+=1
    return j

def check(P):
    labels=prime_list(P)
    # Use a wider finite strip subject only to q*q>P.
    qs=[q for q in labels if q*q>P]
    residues={q:Counter(l%q for l in labels) for q in qs}
    b2=sum(b*b for v in residues.values() for b in v.values() if b>1)
    pairs=sum((x-y)%q==0 for q in qs for x,y in combinations(labels,2))
    assert b2<=4*pairs
    for Y in (P**3,P**7,P**20):
        heights={Y+1+2*i for i in range(100)}
        heights.update(2*rng.randrange((Y+1)//2,Y) for _ in range(60))
        powers={}
        for q in qs:
            t=q
            while t**10<Y**7:
                t*=q
            assert (t//q)**10<Y**7<=t**10
            powers[q]=t
            # Plant large powers, with odd multiplier and even height.
            for l in labels[:3]:
                h=(Y-l+t-1)//t
                N=l+(h+(h%2==0))*t
                if Y<=N<=2*Y:
                    heights.add(N)
        for q,r in list(combinations(qs,2))[:20]:
            # Constructed examples for repeated large divisibility at the same label.
            t=(q*r)**2
            N=3+((Y//t)|1)*t
            if Y<=N<=2*Y:
                heights.add(N)
        seen={}
        hit=0
        for N in sorted(heights):
            assert Y<=N<=2*Y and N%2==0
            counts["heights"]+=1
            heavy=[]
            for q in qs:
                b=residues[q][N%q]
                js=[valuation(N-l,q) for l in labels if l%q==N%q]
                assert len(js)==b and sum(j>=2 for j in js)<=1
                e=max(js,default=0)
                assert sum(js)<=e+(b if b>=2 else 0)
                if b>1 and e>1:
                    counts["shared first, private higher"]+=1
                if b>=2:
                    hit+=b
                if q**e>=powers[q]:
                    ls=[l for l in labels if (N-l)%powers[q]==0]
                    assert len(ls)==1
                    heavy.append((q,ls[0]))
                counts["prime-height checks"]+=1
            for left,right in combinations(heavy,2):
                assert powers[left[0]]*powers[right[0]]>Y
                assert (left,right) not in seen
                seen[left,right]=N
                a,b=powers[left[0]],powers[right[0]]
                solution=left[1]+a*((right[1]-left[1])*pow(a,-1,b)%b)
                assert solution+(Y-solution+b*a-1)//(b*a)*(b*a)==N
                print("CRT case",P,Y,N,left,right,a,b)
                counts["heavy pairs"]+=1
        v2=sum(b*b for q in qs for b in Counter(N%q for N in heights).values())
        assert hit*hit<=v2*b2
        assert v2<=len(qs)*len(heights)+2*sum(
            sum((x-y)%q==0 for q in qs) for x,y in combinations(heights,2))
    # A deficient row cannot use a top square or a singleton top class.
    for N in range(2*P,2*P+800,2):
        maxima={q:Counter(valuation(N-l,q) for l in labels) for q in labels}
        for l in labels:
            x=N-l
            private=False
            cost=0
            crowded=0
            for q in labels:
                j=valuation(N-l,q)
                if not j:
                    continue
                x//=q**j
                if j==max(maxima[q]) and maxima[q][j]==1:
                    private=True
                if q in qs:
                    cost+=j
                    crowded+=residues[q][N%q]>=2
            if not private and x==1:
                assert cost==crowded
                counts["deficient rows"]+=1
    # For direct witness checks remove all possible small factors.
    worst=None
    for N in range(P**3+1,P**3+2001,2):
        V=0
        for l in labels:
            x=N-l
            for q in labels:
                while x%q==0:
                    x//=q
            V+=x>1
        worst=min(worst or (V,N),(V,N))
        counts["direct witness heights"]+=1
    print("P, minimum V, N in cubic sample",P,*worst)
for P in (11,17,29,53,101,173,257):
    check(P)
for key in ("heavy pairs","shared first, private higher","deficient rows"):
    assert counts[key]>0
print(counts)
# Check the averaged singular factor on every initial segment through 4096.
H=4096
singular=[F(1)]*(H+1)
bound=F(1)
for r in prime_list(H):
    bound*=1+F(1,r*(r-2))
    for h in range(r,H+1,r):
        singular[h]*=F(r-1,r-2)
total=F(0)
for h in range(1,H+1):
    total+=singular[h]
    assert total<=bound*h
print("singular factor prefix checks",H)

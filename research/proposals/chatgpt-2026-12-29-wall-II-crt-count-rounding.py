"""Finite checks of the diffuse coupling, Lipschitz surgery and exact CRT block counts.
The asymptotic analytic input is the parent Part A, not proved by this script.
"""
from fractions import Fraction as F
from random import Random
from collections import Counter, defaultdict
from itertools import combinations
from math import isqrt, log, sqrt, gcd
rng=Random(29122026)
K0=F(333,200)
h=F(1,200)

def overlap(a,b,c,d):
    return max(F(0),min(b,d)-max(a,c))

def diffuse(masses):
    # atom 0 dummy; one probability distribution on unordered pairs,
    # including repeats (both occurrences counted in the marginals).
    atoms=[(F(0),2-sum(masses.values()))]+sorted(masses.items())
    assert atoms[0][1]>=0
    intervals=[]; start=F(0)
    for x,m in atoms:
        intervals.append((x,start,start+m)); start+=m
    assert start==2
    pairs=defaultdict(F)
    for i in range(200):
        u=i*h; v=u+h
        lo=[(x,overlap(a,b,u,v)) for x,a,b in intervals if a<v and b>u]
        hi=[(x,overlap(a,b,2-v,2-u)) for x,a,b in intervals if a<2-u and b>2-v]
        for x,m in lo:
            for y,n in hi:
                if m*n:
                    pairs[tuple(sorted((x,y)))]+=m*n/h
    return pairs

def mixedmax(masses):
    pts={K0-1,F(1),K0/2}
    for x in masses:
        if K0-1<=x<=1: pts.add(x)
        if K0-1<=K0-x<=1: pts.add(K0-x)
    pts=sorted(pts)
    tests=pts+[(a+b)/2 for a,b in zip(pts,pts[1:])]
    return max(sum(m for x,m in masses.items() if x>u)+
               sum(m for x,m in masses.items() if x>K0-u) for u in tests)

def coupling_tests():
    ct=reject=nonzero=0
    for i in range(600):
        exps=sorted(set(F(rng.randrange(501,1001),1000) for _ in range(rng.randrange(2,9))))
        masses={x:F(rng.randrange(1,600),1000) for x in exps}
        if sum(masses.values())>F(1981,1000) or mixedmax(masses)>F(199,100):
            reject+=1; continue
        pairs=diffuse(masses)
        assert sum(pairs.values())==1
        marg=Counter()
        for (x,y),m in pairs.items():
            assert x+y<=K0
            marg[x]+=m;marg[y]+=m
            if x and y:
                assert m<=2*masses[x]*masses[y]/h
                nonzero+=1
        assert all(marg[x]==m for x,m in masses.items())
        assert marg[0]==2-sum(masses.values())
        ct+=1
    print("exact diffuse cases",ct,"rejected by hypotheses",reject,"positive real pairs",nonzero)

def mark_duplicates(A):
    count=Counter(tuple(sorted(s)) for s in A.values() if len(s)==2)
    return {i for i,s in A.items() if len(s)==2 and count[tuple(sorted(s))]>1}

def cap(A,capfn,priorities,block):
    cols=defaultdict(list)
    for i,s in A.items():
        for q in s: cols[(block[i],q)].append(i)
    out={i:set(s) for i,s in A.items()}
    for key,ls in cols.items():
        q=key[1]
        for i in sorted(ls,key=lambda i:priorities[i,q])[capfn(*key):]:
            out[i].remove(q)
    return out

def lipschitz_tests():
    tests=0; max_cap=max_col=0
    for k in range(5000):
        labels=list(range(12));qs=list(range(5))
        A={i:set(rng.sample(qs,rng.randrange(3))) for i in labels}
        B={i:s.copy() for i,s in A.items()}
        j=rng.choice(labels); B[j]=set(rng.sample(qs,rng.randrange(3)))
        block={i:i//4 for i in labels}
        caps={(b,q):rng.randrange(5) for b in range(3) for q in qs}
        oldpr={(i,q):rng.random() for i in labels for q in qs}
        newpr={p:(rng.random() if p[0]==j else x) for p,x in oldpr.items()}
        CA=cap(A,lambda b,q:caps[b,q],oldpr,block)
        CB=cap(B,lambda b,q:caps[b,q],newpr,block)
        Csel=set(rng.sample(labels,rng.randrange(13))); Qsel=set(rng.sample(qs,rng.randrange(6)))
        def caploss(A,C):
            return sum(len((A[i]-C[i])&Qsel) for i in Csel)
        z=abs(caploss(A,CA)-caploss(B,CB))
        assert z<=6; max_cap=max(max_cap,z)
        def repeat(A):
            return sum(bool(A[i]&Qsel) for i in mark_duplicates(A)&Csel)
        z=abs(repeat(A)-repeat(B))
        assert z<=3;max_col=max(max_col,z); tests+=1
    print("bounded-difference tests",tests,"observed cap/repeat maxima",max_cap,max_col)

def primes(n):
    sieve=bytearray(b'\x01')*(n+1);sieve[:2]=b'\x00\x00'
    for i in range(2,isqrt(n)+1):
        if sieve[i]:sieve[i*i:n+1:i]=b'\x00'*((n-i*i)//i+1)
    return [i for i,x in enumerate(sieve) if x]

def geom_tests():
    cases=skips=repeats=fills=counts=divchecks=thin=0
    by_u=Counter()
    for bound in [499,1009,2003,5003,10009,20011]:
        ps=set(primes(bound));P=max(ps);odd=list(range(1,P+1,2))
        M=max(1,int(sqrt(log(P))))
        for loop in range(12):
            U0=[1,3,9,15][loop%4]
            block={i:min(M-1,(i-1)*M//P) for i in odd}
            cell={i:(block[i],gcd(i,U0)) for i in odd}
            divs=[d for d in range(1,U0+1) if U0%d==0]
            cells=sorted(set(cell.values()))
            N=2*(int(P**(5/3))//2+2+loop)
            qs=[q for q in sorted(ps) if q>isqrt(P) and q<=P and N%q and gcd(q,U0)==1]
            def gettargets(qs):
                targets=Counter()
                for q in qs:
                    r=N%q
                    if r==0:r=q
                    if r%2==0:r+=q
                    for i in range(r,P+1,2*q):
                        targets[cell[i],q]+=1
                need=Counter()
                for (x,q),v in targets.items():need[x]+=v
                return targets,need
            avail=Counter(cell[i] for i in odd if i not in ps and i>1)
            targets,need=gettargets(qs)
            if any(need[x]>avail[x] for x in cells):
                # At finite toy P the asymptotic supply bound (22) need not
                # hold. Test the finite surgery on a thinner column family.
                qs=qs[::3]
                targets,need=gettargets(qs)
                if any(need[x]>avail[x] for x in cells) or len(qs)<2:
                    skips+=1;continue
                thin+=1
            A={}
            # A small collection of legal pairs, deliberately reused to
            # exercise the repeated-pair deletion.
            candidates=[]
            for _ in range(200):
                q,r=rng.sample(qs,2)
                if (q*r)**200<=P**333:candidates.append((q,r))
            for i in odd:
                if candidates and rng.random()<.18:
                    s=set(candidates[0] if rng.random()<.3 else rng.choice(candidates))
                elif rng.random()<.42:
                    s={rng.choice(qs)}
                else:s=set()
                A[i]=s
            for i,s in A.items():
                assert len(s)<=2 and (len(s)<2 or (max(s)*min(s))**200<=P**333)
            dup=mark_duplicates(A);repeats+=len(dup)
            priorities={(i,q):rng.random() for i,s in A.items() for q in s}
            R=cap(A,lambda x,q:targets[x,q],priorities,cell)
            for i in dup:
                if len(R[i])==2:R[i].remove(max(R[i]))
            for i in odd:
                if i in ps:R[i]-={q for q in R[i] if q>P*.95}
            actual=Counter((cell[i],q) for i in odd for q in R[i])
            empties=defaultdict(list)
            for i in odd:
                if i not in ps and i>1 and not R[i]:empties[cell[i]].append(i)
            for x in cells:
                slots=[q for q in qs for _ in range(targets[x,q]-actual[x,q])]
                empty=empties[x]
                assert len(slots)<=len(empty)
                for q,i in zip(slots,rng.sample(empty,len(slots))):
                    R[i].add(q);fills+=1
            assert not mark_duplicates(R)
            actual=Counter((cell[i],q) for i in odd for q in R[i])
            assert all(actual[x,q]==targets[x,q] for x in cells for q in qs)
            assert all(len(s)<=2 and (len(s)<2 or (min(s)*max(s))**200<=P**333) for s in R.values())
            assert all(R[i]<=A[i] for i in odd if i in ps)
            # Test exact column-divisor counts by summing gcd-cell targets,
            # and compare to an independent CRT formula on full [1,P].
            for q in qs:
                for d in divs:
                    n=sum(actual[x,q] for x in cells if x[1]%d==0)
                    # ell=d*k, k odd, and k=N*d^{-1} mod q.
                    a=N*pow(d,-1,q)%q
                    if a==0:a=q
                    if a%2==0:a+=q
                    exact=max(0,1+(P-d*a)//(2*d*q))
                    assert n==exact
                    divchecks+=1
            counts+=len(cells)*len(qs);cases+=1;by_u[U0]+=1
    print("finite CRT-gcd surgery",cases,"small capacity skips",skips,"thinned column families",thin,"by U0",dict(by_u),
          "repeated input rows",repeats,"filled singletons",fills,"exact cell-column counts",counts,
          "independent CRT divisor checks",divchecks)

if __name__=="__main__":
    for t in [F(667,1000),F(7,10),F(4,5),F(1)]:
        for c in [F(0),F(1,100),F(1,4),F(1)]:
            assert F(3,2)-t-c<= (1+t-c)/2-F(1,2000)
    coupling_tests()
    lipschitz_tests()
    geom_tests()

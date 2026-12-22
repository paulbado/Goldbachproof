"""Exact finite diagnostics for cross-active pairs; run with assertions enabled."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, gcd, isqrt, lcm, log, prod
import cmath


def primes(maxn):
    live = bytearray([1]) * (maxn + 1)
    for i in range(2, maxn+1):
        if live[i]:
            yield i
            live[i*i:maxn+1:i] = bytes(max(0, (maxn-i*i)//i+1))


def residues(rows, m):
    counts = Counter(x % m for x in rows)
    return [counts[i] for i in range(m)]


def projection():
    tests = 0
    weight_tests = 0
    for P in (31, 61, 101):
        rows = [p for p in primes(P) if p > 2]
        H = 11
        qs = [q for q in primes(37) if q > H and q < P]
        weights = defaultdict(F)
        for q in qs:
            for d in range(1, H+1, 2):
                m = q*d
                c, e = residues(rows, m), residues(rows, d)
                err = sum((F(c[i])-F(e[i%d],q))**2 for i in range(m))
                assert err == sum(x*x for x in c)-sum(F(x*x,q) for x in e)
                # DFT on the full small toy residue space, including the
                # discarded small-denominator terms.
                egrid = [cmath.exp(2j*cmath.pi*h/m) for h in range(m)]
                freq_energy = 0.
                for h in range(m):
                    f = sum(egrid[(ell*h)%m] for ell in rows)
                    if h%q:
                        freq_energy += abs(f)**2/m
                        g = gcd(h,m)
                        v, a = m//g, h//g
                        assert v%q == 0 and v//q <= H
                        weights[q,v,a] += F(1,m)
                assert abs(float(err)-freq_energy) < 1e-9
                # Progression residues inject for step coprime to m, length <q.
                p = P
                assert gcd(2*p,m)==1
                T = min(q-1,5)
                for j in range(p):
                    rs = [(j+2*p*k)%m for k in range(T)]
                    assert len(set(rs))==T
                    assert sum((F(c[i])-F(e[i%d],q))**2 for i in rs)<=err
                tests += 1
        for (q,v,a),w in weights.items():
            e=v//q
            exact = sum((F(1,q*d) for d in range(e,H+1,e) if d%2), F(0))
            assert w==exact
            assert float(w)<=(1+log(H))/v
            weight_tests+=1
    print("projection cases, denominator weights",tests,weight_tests)


def factor(n):
    ans = {}
    for s in primes(isqrt(n)):
        if s*s > n: break
        j = 0
        while n%s == 0:
            n//=s
            j+=1
        if j: ans[s]=j
    if n>1: ans[n]=1
    return ans


def toy_rows():
    nheights = npairs = cross = gap = smooth = 0
    active_primes = (3,5,7,11,13)
    for P in (61,101,211,401):
        rows = [p for p in primes(P) if p>2]
        p = rows[-2]
        low=2
        while low**3 < P**5:
            low+=2
        B = [q for q in rows if q*q>P and q>active_primes[-1]]
        for j in (0,3,5,p-2):
            for N in range(low, min(2*low,low+18*p),2):
                if N%p!=j%p: continue
                factors={ell:factor(N-ell) for ell in rows}
                owner=defaultdict(list)
                qrows=defaultdict(list)
                selected={}
                for ell, fs in factors.items():
                    for s,k in fs.items():
                        owner[s].append((k,ell))
                    selected[ell]=next((s for s in active_primes if N%s and s in fs), None)
                    for q in B:
                        if q in fs: qrows[q].append(ell)
                private=set()
                for s, vals in owner.items():
                    k=max(k for k,_ in vals)
                    top=[ell for v,ell in vals if v==k]
                    if len(top)==1: private.add(top[0])
                independent=set()
                for ell,fs in factors.items():
                    for s,k in fs.items():
                        if all((N-other)%(s**k)!=0 for other in rows if other!=ell):
                            independent.add(ell)
                assert private==independent
                seen=set()
                for q, incident in qrows.items():
                    assert all((N-ell)%q==0 for ell in incident)
                    for ell in incident:
                        if q*P>N:
                            assert 1<(N-ell)//q<P and max(factors[ell])<=P
                            smooth+=1
                    usable=[ell for ell in incident if selected[ell] is not None]
                    # Toy versions of (6), exact two-sided inclusion-exclusion.
                    for upper in (5,7,13):
                        S=[s for s in active_primes if s<=upper and N%s]
                        avoided=sum(not any((N-ell)%s==0 for s in S) for ell in incident)
                        for k in range(0,6):
                            poly=sum((-1)**r * sum(sum((N-ell)%prod(ss)==0 for ell in incident)
                                for ss in combinations(S,r)) for r in range(k+1))
                            assert poly>=avoided if k%2==0 else poly<=avoided
                        subset=[ell for ell in incident if selected[ell] is not None and selected[ell]<=upper]
                        assert len(subset)+avoided==len(incident)
                    retained=[ell for ell in usable if ell not in private]
                    if len(retained)<2: retained=[]
                    counts=Counter(selected[ell] for ell in retained)
                    assert len(usable)-len(retained)<=len(set(usable)&private)+1
                    for s, cnt in counts.items():
                        fs=[ell for ell in retained if selected[ell]==s]
                        assert 2*q*s*(cnt-1)<=P
                        assert all((u-v)%(2*q*s)==0 for u,v in combinations(fs,2))
                    for u,v in combinations(retained,2):
                        assert (u,v) not in seen
                        seen.add((u,v))
                        npairs+=1
                        su,sv=selected[u],selected[v]
                        cross+=su!=sv
                        gap+=min(su,sv)<=5 and max(su,sv)>7
                nheights+=1
    print("toy rank heights / retained pairs / distinct / separated", nheights,npairs,cross,gap)
    print("automatic smooth touched incidences",smooth)


def rational():
    a,b,theta,beta=F(3,5000000),F(3,2000),F(3749,5000),F(19,25)
    tau=F(1,10**10)
    assert b/a==2500 and sum(F(8**k,factorial(k)) for k in range(17))>2500
    for k in [39,40]:
        assert F(8**(k+1),factorial(k+1))/(1-F(8,k+2))<F(3,10**12)
    assert 2*beta+2*40*b-1==F(16,25)
    assert F(2,3)-F(16,25)==F(2,75)
    assert (1-a/b-tau)*(beta-theta)>F(1019,100000)
    assert (1-a/b-tau)**2>F(9992,10000)
    assert 2*(F(1,2)-tau)*(F(1,3)-a/b-2*tau)>F(3329,10000)
    count=0
    grid=[F(i,2) for i in range(5)]
    for a0,b0,v,e,f in product(grid,repeat=5):
        x=max(0,a0*v-e)
        y=max(0,b0*v-f)
        assert x*y>=a0*b0*v*v-b0*v*e-a0*v*f
        count+=1
    for i in range(1,334):
        gamma=F(i,1000)
        if gamma>F(1,3):
            continue
        k=2-gamma
        th,be=1-3*gamma/4,1-11*gamma/16
        h=gamma/16
        assert th-(k-1)==gamma/4 and be-th==gamma/16
        assert be+h==1-5*gamma/8<k/2
        assert 3*th>k and k-th==1-gamma/4
        assert be+gamma/1000<1
        assert 2*(be+h)-1==1-5*gamma/4
        assert k-1-(1-5*gamma/4)==gamma/4
        assert 2-th-(1+gamma/1000)==F(749,1000)*gamma
        assert (1-F(1,2500)-tau)*(be-th)>F(9995,10000)*gamma/16
    print("exact rational product inequalities",count)


if __name__=='__main__':
    rational()
    projection()
    toy_rows()


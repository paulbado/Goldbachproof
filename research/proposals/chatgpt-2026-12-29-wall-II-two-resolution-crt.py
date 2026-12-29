"""Exact tests for the two-resolution CRT surgery and its exponent budget.
The finite grids test the combinatorics, not the asymptotic fractional interface.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd, isqrt
from random import Random

rng = Random(2912202604)

def primes(n):
    s = bytearray(b'\x01')*(n+1)
    s[:2] = b'\x00\x00'
    for i in range(2,isqrt(n)+1):
        if s[i]:
            s[i*i:n+1:i] = b'\x00'*((n-i*i)//i+1)
    return [i for i,x in enumerate(s) if x]

def divisors(n):
    return [d for d in range(1,n+1) if n%d==0]

def crt_count(N,q,d,lo,hi):
    # Odd ell=d*k, k=N*d^{-1} mod q.
    a=N*pow(d,-1,q)%q
    if a==0: a=q
    if a%2==0: a+=q
    a*=d
    step=2*d*q
    return (hi-a)//step-(lo-a)//step

def duplicate_rows(A):
    d=Counter(tuple(sorted(v)) for v in A.values() if len(v)==2)
    return {i for i,v in A.items() if len(v)==2 and d[tuple(sorted(v))]>1}

def exponents():
    # H=P^.9, U1<=P^.02, fine Q<=P^.85.
    # Extra norm: P^.07 sqrt(PQ)/C; ancillary fill term P^.12.
    n=0
    for t in [F(667,1000),F(7,10),F(4,5),F(849,1000),F(85,100)]:
        for c in [F(0),F(1,100),F(1,10),F(1,2),F(1)]:
            diag=(1+t-c)/2
            fine_cap=(1+t)/2+F(6,100)-c
            fine_fill=(1+t)/2+F(7,100)-c
            assert fine_cap<=fine_fill
            assert fine_fill<=1-c-F(5,1000)
            assert F(12,100)<diag
            assert F(3,2)-t-c <= diag-F(1,2000)
            if c>=F(14,100):
                assert fine_fill<=diag
            assert F(1,10)+t <= F(1,20)+(1+t)/2
            n+=1
    print("exact exponent checks",n,"worst extra-vs-P/C margin",F(5,1000),
          "fine cap probability exponent", -F(3,200))

def test():
    cases=skips=thin=0
    counts=crtchecks=partial=filled=repeat=caploss=0
    fine_cols=coarse_cols=0
    for Pmax in [1999,4999,10009,20011,40009]:
        ps=set(primes(Pmax)); P=max(ps)
        odd=list(range(1,P+1,2))
        for rep in range(12):
            U0,U1=[(1,9),(3,45),(5,35),(9,63),(3,27),(5,75)][rep%6]
            # Deliberately use more fine blocks than the asymptotic formula at toy ranks.
            nf=6+rep%4; nc=2+rep%2
            edges=[(j*P)//nf for j in range(nf+1)]
            coarse_map=[j*nc//nf for j in range(nf)]
            ec=[0]+[edges[next(j for j in range(nf) if coarse_map[j]==k)]
                      for k in range(1,nc)]+[P]
            fi={i:next(j for j in range(nf) if edges[j]<i<=edges[j+1]) for i in odd}
            cells1={i:(1,fi[i],gcd(i,U1)) for i in odd}
            cells0={i:(0,coarse_map[fi[i]],gcd(i,U0)) for i in odd}
            X1=set(cells1.values());X0=set(cells0.values())
            N=2*(int(P**(5/3))//2+2+rep)
            qs0=[q for q in sorted(ps) if q*q>P and N%q and gcd(q,U1)==1]
            avail1=Counter(cells1[i] for i in odd if i>1 and i not in ps)
            avail0=Counter(cells0[i] for i in odd if i>1 and i not in ps)
            success=False
            for stride in [1,2,3,5,9]:
                qs=qs0[::stride]
                cut=int(P**.86/2)
                fine={q for q in qs if q<=cut}; coarse=set(qs)-fine
                if not fine or not coarse: continue
                def colcell(i,q): return cells1[i] if q in fine else cells0[i]
                T=Counter()
                for q in qs:
                    a=N%q
                    if not a:a=q
                    if a%2==0:a+=q
                    for i in range(a,P+1,2*q):
                        T[colcell(i,q),q]+=1
                need1=Counter()
                need0=Counter()
                for (x,q),v in T.items():
                    if q in fine:
                        need1[x]+=v
                        y=(0,coarse_map[x[1]],gcd(x[2],U0))
                        need0[y]+=v
                    else:need0[x]+=v
                if any(need1[x]>avail1[x] for x in X1) or any(need0[x]>avail0[x] for x in X0):
                    continue
                # Raw rows intentionally include repeated pairs. Both fine and coarse
                # columns occur; all pairs individually obey the product cutoff.
                legal=[]
                for _ in range(300):
                    q,r=rng.sample(qs,2)
                    if (q*r)**200<=P**333: legal.append((q,r))
                A={}
                for i in odd:
                    u=rng.random()
                    if legal and u<.065:
                        A[i]=set(legal[0] if rng.random()<.55 else rng.choice(legal))
                    elif u<.22:A[i]={rng.choice(qs)}
                    else:A[i]=set()
                dup=duplicate_rows(A)
                # Cap once per column with its own resolution.
                R={i:s.copy() for i,s in A.items()}
                col=defaultdict(list)
                for i,s in A.items():
                    for q in s:col[colcell(i,q),q].append(i)
                for (x,q),rows in col.items():
                    rng.shuffle(rows)
                    for i in rows[T[x,q]:]:R[i].remove(q)
                capcount=sum(len(A[i]-R[i]) for i in odd)
                for i in dup:
                    if len(R[i])==2:R[i].remove(max(R[i]))
                for i in odd:
                    if i in ps:R[i]-={q for q in R[i] if q>P*.95}
                initial_coarse=Counter(cells1[i] for i in odd for q in R[i] if q in coarse)
                # Strong enough finite supply condition for the fine pass.
                if any(need1[x]+initial_coarse[x]>avail1[x] for x in X1):
                    continue
                success=True
                thin+=stride>1
                break
            if not success:
                skips+=1; continue
            def occupancy():
                return Counter((colcell(i,q),q) for i in odd for q in R[i])
            for tier,cellmap,family,X in [(1,cells1,fine,X1),(0,cells0,coarse,X0)]:
                occ=occupancy()
                empties=defaultdict(list)
                for i in odd:
                    if i not in ps and i>1 and not R[i]:empties[cellmap[i]].append(i)
                for x in X:
                    slots=[q for q in family for _ in range(T[x,q]-occ[x,q])]
                    assert len(slots)<=len(empties[x]),(P,x,tier,len(slots),len(empties[x]))
                    for q,i in zip(slots,rng.sample(empties[x],len(slots))):
                        assert not R[i]
                        R[i].add(q);filled+=1
                # The second pass must not alter established fine counts.
                occ=occupancy()
                assert all(occ[x,q]==T[x,q] for x in X1 for q in fine)
            occ=occupancy()
            assert all(occ[x,q]==T[x,q] for x in X0 for q in coarse)
            assert not duplicate_rows(R)
            assert all(len(s)<=2 and (len(s)<2 or (min(s)*max(s))**200<=P**333) for s in R.values())
            assert all(R[i]<=A[i] for i in odd if i in ps)
            positions=defaultdict(list)
            for i in odd:
                for q in R[i]:positions[q].append(i)
            # Independently verify every divisor count in every block, including
            # zero counts; verify coarsening from U1 to U0 for the fine columns.
            for q in qs:
                for level,mod,ends,cm in [(0,U0,ec,cells0)]+([(1,U1,edges,cells1)] if q in fine else []):
                    for d in divisors(mod):
                        for j,(lo,hi) in enumerate(zip(ends,ends[1:])):
                            got=sum(lo<i<=hi and i%d==0 for i in positions[q])
                            assert got==crt_count(N,q,d,lo,hi)
                            crtchecks+=1
                        lo,hi=sorted(rng.sample(range(P+1),2))
                        got=sum(lo<i<=hi and i%d==0 for i in positions[q])
                        actual=crt_count(N,q,d,lo,hi)
                        Hmax=max(b-a for a,b in zip(ends,ends[1:]))
                        assert abs(got-actual)<=2*(Hmax//(2*q*d)+1)
                        partial+=1
            fine_cols+=len(fine);coarse_cols+=len(coarse)
            counts+=len(X1)*len(fine)+len(X0)*len(coarse)
            repeat+=len(dup);caploss+=capcount;cases+=1
    print("two-resolution cases",cases,"finite supply skips",skips,"thinned",thin,
          "fine/coarse column totals",fine_cols,coarse_cols)
    print("raw repeat rows",repeat,"cap losses",caploss,"filled singletons",filled,
          "cell-column equalities",counts,"independent block-divisor CRT checks",crtchecks,
          "partial interval checks",partial)

if __name__=="__main__":
    exponents()
    test()

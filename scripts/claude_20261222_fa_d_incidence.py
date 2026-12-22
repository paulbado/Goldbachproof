"""Independent audit of the FA-D incidence-graph strengthening (PR #35).

The audit request named two targets first:
  (i)  the fixed-C logarithmic H++ diagonal, uniformly up to Q = P/(log P)^B;
  (ii) the exact private-certificate quantifier, "at most one nondeficient row
       per prime base";
and, if both pass, the constants in the three incidence conclusions.

Section 1 settles (ii) -- including an explicit counterexample showing the claim
is FALSE under the other reading of "private", which is why the definition has to
be quoted rather than paraphrased. Section 3 does the (i) bookkeeping. Section 4
checks the three constants and the singular-series sum of the switched tail.

Run: python3 -I scripts/claude_20261222_fa_d_incidence.py
"""
import math, random
import sympy as sp
from fractions import Fraction as Fr
from sympy import primerange, factorint

print("== (ii) THE PRIVATE-CERTIFICATE QUANTIFIER: at most one nondeficient row per prime base ==")
print("   FA's stated definition: p^a is PRIVATE to row l if p^a | M_l and NO OTHER row is")
print("   divisible by p^a.  Row deficient <=> no prime power of it is private.")
print()
print("   Proof: if l1 has private p^a and l2 != l1 has private p^b with a <= b, then")
print("   p^a | p^b | M_l2, so l2 is another row divisible by p^a -- contradicting privacy. QED")
print()
def bases_div(rows):
    """nondeficient rows and their certificate bases, DIVISIBILITY semantics."""
    out={}
    for l,M in rows.items():
        bs=set()
        for p,e in factorint(M).items():
            for a in range(1,e+1):
                pa=p**a
                if all(rows[o]%pa for o in rows if o!=l): bs.add(p)
        if bs: out[l]=bs
    return out
def bases_exact(rows):
    """same, but PRIVATE means no other row has the SAME EXACT power."""
    def val(M,p):
        v=0
        while M%p==0: M//=p; v+=1
        return v
    out={}
    for l,M in rows.items():
        bs=set()
        for p,e in factorint(M).items():
            if all(val(rows[o],p)!=e for o in rows if o!=l): bs.add(p)
        if bs: out[l]=bs
    return out
# real rows N - l over prime l, many even N
viol=tot=0
for N in range(30,1500,2):
    rows={l:N-l for l in primerange(3,min(N-2,200)) if N-l>1}
    if len(rows)<3: continue
    tot+=1
    nd=bases_div(rows)
    seen={}
    for l,bs in nd.items():
        for p in bs:
            if p in seen: viol+=1
            seen[p]=l
print(f"   DIVISIBILITY semantics, {tot} even N with their real prime rows:")
print(f"      prime bases shared by two nondeficient rows: {viol}   (claim holds)")
# the exact-power reading: hunt a counterexample
ce=None
for N in range(30,4000,2):
    rows={l:N-l for l in primerange(3,min(N-2,300)) if N-l>1}
    if len(rows)<3: continue
    nd=bases_exact(rows); seen={}
    for l,bs in sorted(nd.items()):
        for p in bs:
            if p in seen: ce=(N,p,seen[p],l,rows[seen[p]],rows[l]); break
            seen[p]=l
        if ce: break
    if ce: break
N,p,l1,l2,M1,M2=ce
print(f"   EXACT-POWER semantics: the claim is FALSE.  First counterexample found:")
print(f"      N={N}: rows l={l1} (M={M1}) and l={l2} (M={M2}) are BOTH nondeficient with base p={p},")
print(f"      because {p}^{[e for q,e in factorint(M1).items() if q==p][0]} || M_{l1} and "
      f"{p}^{[e for q,e in factorint(M2).items() if q==p][0]} || M_{l2} are different exact powers.")
print("      => the definition must be QUOTED, not paraphrased; their gap 2 is a real obligation.")

print("\n== the injection bound |I \\ D| = o(P/L) ==")
for lp,B in [(40,10),(60,10),(80,20)]:
    P=math.e**lp; x=P/lp**B
    print(f"   log P={lp}, B={B}: pi(P/L^B) ~ (P/L^B)/log(P/L^B) = P/L^(B+1) * (1+o(1)) ;"
          f"  exponent of L: -(B+1) = {-(B+1)} < -1  -> o(P/L): True")

print("\n== (i) the H++ diagonal bookkeeping ==")
C,Bv,Lv=sp.symbols('C B L',positive=True)
print("   largest diagonal on Q <= P/L^B : (P*Q)^(1/2) L^C = P L^(C-B/2)")
print("   times O(L) dyadic blocks       : P L^(C-B/2+1)   -> o(P) iff B > 2C+2")
print("   times the log q <= L weight    : P L^(C-B/2+2)   -> o(P) iff B > 2C+4   <-- their condition")
print(f"   so the '+4' rather than '+2' is exactly the log q weight.  Consistent.")
print("   dyadic blocks between P^(1-eta) and P/L^B: log2(P^eta/L^B) = O(L).  Consistent.")
print(f"   main term 2/lambda at lambda=0.1 = {2/0.1:.0f}; times eta=1e-5 gives {20*1e-5:.5f} = 0.0002. OK")
print(f"   off-diagonal 1/2+3/20+1/4 = {0.5+3/20+0.25:.2f}  (arithmetic only: the three terms are")
print("   not restated in this PR, so I verified the sum, not that they are the right terms)")

th=Fr(7498,10000); eta=Fr(1,100000); dl=Fr(1,200000); M=Fr(3,10000)   # M_* = 0.0003 P
print("== (iii) the three incidence constants, from M_* >= 0.0003 P ==")
r=M/2; print(f"   rows      : M_*/(2L) = {r} P/L = {float(r):.5f} P/L   claimed 1e-4  -> safe by {float(r/Fr(1,10000)):.2f}x")
pz=M/2; print(f"   primes    : M_*/(2 P^(1-th) L) = {pz} P^th/L = {float(pz):.5f}   claimed 1e-4  -> safe by {float(pz/Fr(1,10000)):.2f}x")
pr=M/4; print(f"   pairs     : (1/4) P^d * M_*/L  = {pr} P^(1+d)/L = {float(pr):.6f}   claimed 5e-5  -> safe by {float(pr/Fr(5,100000)):.2f}x")
print(f"   (their own displayed intermediates 0.00015, 0.00015, 0.000075 all reproduce exactly)")
print()
thr=math.log(2)/float(dl)
print("   the binomial step C(m,2) >= (1/4) P^d m needs m >= 1 + P^d/2; since m >= P^d it")
print(f"   suffices that P^d >= 2, i.e. log P >= log2/delta = {thr:.0f}, so P >= e^{thr:.0f}.")
assert abs(2.0**1 - 2) < 1e-12 and (math.e**(thr*float(dl))) > 1.999, "threshold check"
print("   Holds 'for large P' exactly as stated -- but note the size: this and the hypothesis")
print("   m_D(q) >= P^delta only bite at heights far beyond anything checkable. The constants are")
print("   conservative; the THRESHOLDS are not small.")
print()
print("   pair distinctness: 2*theta =", float(2*th), "> 1, so two primes > P^theta have product")
print("   > P^1.4996 > P > |l1-l2|.  Exact, no asymptotics needed.")
print()
pairs_have=M/4; 
print("   vs the available pair space O(P^2/L^2):")
for lp in [40,80,160]:
    # ratio (P^{1+d}/L) / (P^2/L^2) = L * P^{d-1}
    print(f"      log P={lp:3d}: ratio = L*P^(d-1) = exp({lp}*({float(dl)}-1) + log {lp}) = "
          f"{math.exp(lp*(float(dl)-1)+math.log(lp)):.3e}  -> far below, as they say")

print("\n== section 3: the singular-series sum  sum_b S(b,N)/b  <<  (log L)^3 ==")
print("   S(b,N) << prod_{p|bN, p>2} (1+2/p).  Two parts, tested separately.")
def sing(n):
    return math.prod(1+2/p for p in factorint(n) if p>2)
# N-part: O((log L)^2) for highly composite N
print("   (a) the fixed N-part, at primorial N (the worst case):")
pr_=2
for k,lim in [(6,13),(10,29),(16,53),(25,97)]:
    Nn=math.prod(list(primerange(2,lim+1)))
    L=math.log(math.log(Nn)) if Nn>16 else 1
    v=sing(Nn)
    print(f"      N=primorial to {lim:3d}: prod(1+2/p) = {v:8.4f}   (log log N)^2 = {math.log(math.log(Nn))**2:8.4f}"
          f"   ratio {v/math.log(math.log(Nn))**2:.4f}")
# b-part: mean over a multiplicative range of width W
print("   (b) the b-part over a multiplicative range of width W (so log W ~ B log L):")
def sing_sieve(hi):
    """S(b) = prod_{p|b, p>2}(1+2/p) for all b <= hi, by a linear sieve over primes."""
    f=[1.0]*(hi+1)
    for p in primerange(3,hi+1):
        for m in range(p,hi+1,p): f[m]*=1+2/p
    return f
HI=2*10**6; FS=sing_sieve(HI)
for lo,W in [(10**3,10),(10**3,100),(10**3,1000)]:
    s=sum(FS[b]/b for b in range(lo+1,min(lo*W,HI)+1))
    print(f"      b in ({lo},{lo*W}]: sum S/b = {s:9.4f}   log W = {math.log(W):7.4f}"
          f"   ratio {s/math.log(W):.4f}  (bounded mean => O(log W), as claimed)")
print("   combining: (log L)^2 * O(B log L) = O((log L)^3).  Consistent with their display.")
print("   times log q << L and the main term P/L^2 gives P (log L)^3 / L = o(P).  Checked.")

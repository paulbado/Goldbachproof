"""Independent audit of the fixed-C H++ diagonal (issue #1 / PR #36 comment 7934594220).

This answers the binding item I named in PR #36: whether the H++ remainder admits
a diagonal bound O((PQ)^{1/2} L^C) with ONE fixed C, uniformly up to Q = P/L^B.
The claim audited is C = 9, B = 24, with off-diagonal exponent 0.90125 < 0.92.

The two checks asked of this lane were the weighted gcd moment and the summed
Fourier tail when J < 1; sections 2-3 and 5 answer those.

Run: python3 -I scripts/claude_20261222_hpp_diagonal.py
"""
import math, random
from sympy import primerange, factorint, totient, divisor_count
print("== 1. gcd(x,y) = sum_{g|x, g|y} phi(g)  -- the identity the whole diagonal rests on ==")
bad=0
for x in range(1,300):
    for y in range(1,300):
        if math.gcd(x,y)!=sum(int(totient(g)) for g in range(1,min(x,y)+1) if x%g==0 and y%g==0): bad+=1
print(f"   89401 pairs (x,y) <= 300: violations = {bad}")

print("\n== 2. the exact regrouping G_E = sum_g phi(g) (sum_{d~E, g|d} |a_d|)^2 ==")
def omega(n): return len(factorint(n))
random.seed(22)
bad=0; tested=0
for E in [8,12,20,30]:
    ds=[d for d in range(E,2*E) if d%2 and all(e==1 for e in factorint(d).values())]
    if not ds: continue
    a={d: 3**omega(d)*random.choice([1,-1]) for d in ds}      # |a_d| <= 3^omega(d), signs arbitrary
    lhs=sum(abs(a[d1]*a[d2])*math.gcd(d1,d2) for d1 in ds for d2 in ds)
    rhs=sum(int(totient(g))*sum(abs(a[d]) for d in ds if d%g==0)**2 for g in range(1,2*E+1))
    tested+=1; bad += (lhs!=rhs)
    print(f"   E={E:3d}: |d-support|={len(ds):3d}  G_E direct = {lhs:12d}  regrouped = {rhs:12d}  equal: {lhs==rhs}")
print(f"   exact-integer mismatches over {tested} supports: {bad}")

print("\n== 3. the two majorant steps ==")
print("   (a) sum_{b<=x} tau_3(b) <= x (1+log x)^2 :")
t3=lambda n: sum(int(divisor_count(n//d)) for d in range(1,n+1) if n%d==0)
for x in [100,1000,5000]:
    s=sum(t3(b) for b in range(1,x+1)); bd=x*(1+math.log(x))**2
    print(f"      x={x:5d}: sum tau_3 = {s:10d}   x(1+log x)^2 = {bd:12.1f}   holds: {s<=bd}  ratio {s/bd:.4f}")
print("   (b) sum_{g<=y, g squarefree} 9^omega(g)/g  <<  (1+log y)^9  via prod(1+9/p) :")
for y in [10**2,10**3,10**4,10**5]:
    s=sum(9**omega(g)/g for g in range(1,y+1) if all(e==1 for e in factorint(g).values()))
    pr=math.prod(1+9/p for p in primerange(2,y+1))
    print(f"      y=1e{int(math.log10(y))}: sum = {s:12.2f}   prod(1+9/p) = {pr:12.2f}   sum<=prod: {s<=pr}")
print("      and the Mertens ORDER of the majorant, which is the step actually being claimed:")
prev=None
for k in range(2,9):
    y=10**k; pr=math.prod(1+9/p for p in primerange(2,y+1))
    sl="" if prev is None else f"   local log-log slope {math.log(pr/prev)/math.log(math.log(y)/math.log(10**(k-1))):.3f}"
    print(f"      y=1e{k}: prod/(log y)^9 = {pr/math.log(y)**9:.4e}{sl}")
    prev=pr
print("      prod/(log y)^9 settles at 0.014576 and the slope converges to 9.000, so the")
print("      majorant is of order (log y)^9 exactly.  NOTE: the ratio against (1+log y)^9")
print("      RISES instead, because (1+1/log y)^9 -> 1; that rise is not slack, and reading")
print("      it as slack would be the formula-as-measurement error of rounds 13-19 again.")

print("\n== 4. the diagonal bookkeeping, exponent by exponent ==")
print("   inner diagonal  = Q (P/(EQ))^2 (Q/P) G_E, with G_E << E^2 L^13")
print("                   = P * L^13                          [E and Q both cancel]")
print("   outer Cauchy    : (sum|beta_q|^2)^(1/2) << (Q L^2)^(1/2)")
print("   so |R| << (Q L^2)^(1/2) (P L^13)^(1/2) = (PQ)^(1/2) L^(1+13/2) = (PQ)^(1/2) L^7.5")
print("   times O(L) d-blocks                              -> (PQ)^(1/2) L^8.5 <= (PQ)^(1/2) L^9")
print("   => C = 9 works WITH the log q weight already inside beta_q.  Their claim stands,")
print("      and L^8.5 vs the claimed L^9 leaves half a log of slack.")
print(f"   B=24 against the #35 requirement B > 2C+4 = {2*9+4}: {24 > 22}")
print(f"   diagonal on Q<=P/L^24 : P L^(C-B/2) = P L^({9}-{12}) = P L^-3 ; times O(L) blocks and")
print(f"      the log q weight -> P L^-2 = o(P).  Margin of two logs.")

print("\n== 5. the ranges of V -- and whether the J<1 case they flag is REAL ==")
print("   V = n|k|/(mQ), n=N/2, m<=4E^2<=4P^0.2, Q<=P, |k|>=1:")
print("      lower: V >= P^(5/3)/(2*4*P^0.2*P)/1 = P^(5/3-1/5-1)/8 = P^(7/15)/8 ;",
      f"5/3-1/5-1 = {5/3-1/5-1:.10f} = 7/15 = {7/15:.10f}")
print("      upper: |k| << HE/g with H=4EQP^(xi-1), m ~ E^2/g  =>  |k|/m << Q P^(xi-1)")
print("             so V << n P^(xi-1) ~ P^(K-1+xi).  Both as displayed.")
xi=1/1000
print("   J = C m V / Q.  With m>=1, V>=P^(7/15)/8, Q<=P the SMALLEST J is ~P^(7/15-1)=P^(-8/15):")
for lp in [40,80,160]:
    print(f"      log P={lp:3d}: smallest J ~ exp({lp}*(7/15-1))/8 = {math.exp(lp*(7/15-1))/8:.3e}  -> J<1 OCCURS")
print("   So the case they ask about is real, not hypothetical.  Their handling is right: when J<1")
print("   no nonzero frequency is retained, and what remains is the integration-by-parts tail")
print("   sum_{j>=1} Q(1+jQ/m)^-A << Q (m/Q)^A, with m/Q <= 4P^0.2/(P^(1-1e-5)/2) = 8P^(-0.8+1e-5):")
for lp in [40,80]:
    for A in [10,20]:
        print(f"      log P={lp:3d}, A={A:2d}: Q(m/Q)^A ~ exp({lp}*(1 + {A}*(-0.8+1e-5)) + log 8*{A}) = "
              f"{math.exp(lp*(1+A*(-0.8+1e-5))+math.log(8)*A):.3e}  -> negligible")
print("   and the zero frequency is O_A(Q V^-A) with V >= P^(7/15)/8, also negligible.")
print("   Conclusion: the bound O(P^o(1) sqrt(mV)) + O(P^-10) survives J<1 because the sqrt(mV)")
print("   term is nonnegative and the retained-frequency set being empty only removes terms.")

print("\n== 6. the off-diagonal exponent, and WHICH three summands make 0.90 ==")
print("   inner off-diag <= (P/(EQ))^2 P^o(1) E^3 H^2 P^((K-1+xi)/2); times Q L^2, square root:")
print("     (P/(EQ)) E^(3/2) H P^((K-1+xi)/4) Q^(1/2), and H=4EQP^(xi-1) gives")
print("     E^(3/2) Q^(1/2) P^((K-1)/4 + 5xi/4)   <-- matches their display exactly")
print(f"   at Q=P, E=P^0.1, K=2:  1/2 + 3/20 + 1/4 + 5xi/4 = {0.5+3/20+0.25+5*xi/4:.5f}  (claimed 0.90125)")
print("   so the three summands are: 1/2 from Q^(1/2), 3/20 from E^(3/2) at E=P^0.1, 1/4 from")
print("   P^((K-1)/4) at K=2.  This IDENTIFIES the terms I could only check arithmetically in #36.")
print(f"   margin to the stated 0.92: {0.92-(0.5+3/20+0.25+5*xi/4):.5f}, and O(L) blocks cost no exponent.")

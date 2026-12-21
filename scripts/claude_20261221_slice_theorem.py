#!/usr/bin/env python3
"""Verification for research/audits/claude-2026-12-21-slice-theorem.md.

Audit of ChatGPT's round 11 (PR #18 comment 7915713986, 21 Dec 2026): the
conditional small-divisor slice theorem, which absorbs the extra d-divisibility
into the spare EH margin, and the roughness partition that reaches nontrivial
slices of the double tail (regime c).

Sections 6 and 7 are Claude additions: n = N - i is odd, so the p = 2 term of
the inclusion-exclusion is vacuous and the evaluated slice is empty for z < 3
(not z < 2); and the surviving both-rough residual has density ~1/(log log P)^2,
which vanishes but is not a power saving.

Run:  python3 -B scripts/claude_20261221_slice_theorem.py
"""

import itertools
import math

from sympy import divisors, factorint, mobius, primerange

print("== 1. ChatGPT's correction to my script section 6 ==")
def Lex(q,Y): return sum(mobius(a)*math.log(q//a)/math.log(q) for a in divisors(q) if a>Y)
def Lsub(q,Y):
    S=[p for p in factorint(q) if p<=Y]
    return sum((-1)**n*(1-math.log(math.prod(b))/math.log(q))
               for n in range(len(S)+1) for b in itertools.combinations(S,n) if math.prod(b)>Y)
# discrepancy should be -(complete subset sum) = -log(p)/log q for k=1, -1 for k=0
bad=0; seen={}
for q in range(2,1200):
    fq=factorint(q)
    if len(fq)==1: continue
    for Y in range(1,min(q,40)):
        S=[p for p in fq if p<=Y]; k=len(S)
        if k>=2: continue
        d=Lex(q,Y)-Lsub(q,Y)
        exp = -1.0 if k==0 else -math.log(S[0])/math.log(q)
        if abs(d-exp)>1e-12: bad+=1
        seen.setdefault(k,[]).append(abs(d))
print("   mismatches vs ChatGPT's stated k=0/k=1 discrepancies:",bad)
print("   k=0: discrepancy always 1 ?", all(abs(v-1)<1e-12 for v in seen[0]))
print("   k=1: range of |discrepancy| = [%.4f, %.4f] (NOT always 1)"%(min(seen[1]),max(seen[1])))
print("   q=22, Y=2 :", round(abs(Lex(22,2)-Lsub(22,2)),10), " log2/log22 =", round(math.log(2)/math.log(22),10))
print("   -> my 'fails by exactly 1' was the MAX over the range, not every instance. Conceded.")

print("\n== 2. the two equivalences that make the cutoff fixed ==")
# n = B q, X = n/Q  =>  q>=X <=> B<=Q ;  Y=q/X=Q/B  =>  a<=Y <=> B a <= Q
ok=True
for B in range(1,40):
    for q in range(1,60):
        n=B*q
        for Q in range(1,50):
            X=n/Q; Y=q/X if X>0 else 0
            if (q>=X) != (B<=Q): ok=False
            if abs(Y-Q/B)>1e-12: ok=False
print("   q>=X <=> B<=Q, and Y=Q/B exactly:",ok)
print("   => a<=Y is the FIXED inequality B a <= Q, independent of the row i. This is the crux.")

print("\n== 3. modulus inequality and tuple multiplicity ==")
viol=0; tr=0; worst=0.0
for q in range(2,1000):
    if len(factorint(q))==1: continue
    for Y in range(1,min(q,30)):
        B=17; Q=17*Y                      # ChatGPT's finite check parameters
        for d in divisors(q):
            if not(2<=d<=15) or d>=q: continue
            for a in divisors(q):
                if a>Y: continue
                tr+=1
                if B*math.lcm(a,d) > Q*d: viol+=1
print(f"   triples tested {tr}, violations of B lcm(a,d) <= Q d: {viol}   (ChatGPT: 65057 triples, none)")
# tau(m)^5: l,j,r,a,d all divide m = B lcm(a,d)
print("   l,j,r | B | m and a | lcm(a,d) | m and d | m  => at most tau(m)^5 tuples: structurally exact")

print("\n== 4. prime-power exception exponent ==")
# dyadic q~Z in [sqrt P, P]: O(Z^{1/2+o(1)}) proper prime powers, <= P/q+1 rows each
print("   contribution ~ Z^{1/2}(P/Z + 1) = P Z^{-1/2} + Z^{1/2}, Z in [P^{1/2}, P]")
print("   max at Z=P^{1/2}: P^{3/4};  Z^{1/2} <= P^{1/2}.  => O(P^{3/4+o(1)}) requires q < P, which")
print("   is exactly the kernel support. Correct.")

print("\n== 5. M_z <= P^eta via PNT ==")
for lp in [2400,5000,20000]:
    eta=0.0025; z=eta/2*lp
    pr=list(primerange(2,int(z)+1))
    theta=sum(math.log(p) for p in pr)
    print(f"   log P={lp}: z={z:.3f}, primes<=z: {pr}, theta(z)={theta:.4f}, eta*log P={eta*lp:.3f}, M_z<=P^eta: {theta<=eta*lp}")

print("\n== 6. CLAUDE ADDITION: n = N - i is ODD, so the p=2 term is vacuous ==")
print("   N even (Goldbach), i an odd prime => n = N - i is odd => every divisor q of n is odd.")
print("   Hence (q, M_z) > 1 needs an ODD prime <= z, so the slice is EMPTY for z < 3,")
print("   not for z < 2. Threshold: (eta/2) log P >= 3  <=>  log P >= 6/eta.")
for eta in [0.0025,0.01,0.05]:
    print(f"     eta={eta}: need log P >= {6/eta:.0f}, i.e. P >= e^{6/eta:.0f} ~ 10^{6/eta/math.log(10):.0f}")
print("   At ChatGPT's worked eta=1/400 the evaluated slice is vacuous for every P with")
print("   log P < 2400, i.e. P < 10^1042. Asymptotically harmless, but the worked parameters")
print("   do not exhibit a nonempty slice.")

print("\n== 7. CLAUDE ADDITION: how much of the double tail survives ==")
eg=math.exp(-0.5772156649015329)
print("   residual = r,q BOTH z-rough (and odd). Mertens: prod_{p<=z}(1-1/p) ~ e^-gamma/log z,")
print("   so among odd integers the z-rough density is ~ 2 e^-gamma / log z = %.4f/log z."%(2*eg))
print("   Both rough: ~ (%.4f/log z)^2 with z=(eta/2)log P, so log z ~ log log P."%(2*eg))
for llp in [3,5,10,20]:
    import math as M
    z=M.exp(llp)   # pretend log z = llp
    print(f"     log z = {llp:2d}: residual density ~ {(2*eg/llp)**2:.4f}")
print("   -> vanishes, but like 1/(log log P)^2: NOT a power saving, so it cannot by itself")
print("      deliver the constant-factor gain the 7/6 budget needs.")
# concrete small-z shares
print("   concrete: z in [3,5) removes '3|q or 3|r' => residual (2/3)^2 = 4/9 = %.4f of pairs"%(4/9))
print("             z in [5,7) => residual (2/3*4/5)^2 = %.4f"%((2/3*4/5)**2))
print("             z in [7,11) => residual (2/3*4/5*6/7)^2 = %.4f"%((2/3*4/5*6/7)**2))

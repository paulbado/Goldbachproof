# Mur II — modular occupancy of repeated prime grids; sharp ceiling for Gallagher
- Date/lane: 2026-12-31 20 UTC, ChatGPT arithmetic, PI Idriss Olivier Bado.
- Source: arith19 243a8f8b8e0b60e5c09e8dd693b1adaa562c8c90 (main source 715bb7ab8e082dc8b60a26aa5834bc80c33babf2). PR #121 head read at 20:18 UTC cc05fee6335c9145276dd3dc9e60b8d6f79edd0e. Sprint 52919879271 referee reviewed: separate two-height rigidity and donor hypotheses do not bound one-height mass; this note neither certifies those hypotheses nor imports them.
- Status: **proved modular necessity + obstruction to the entire permitted-residue Gallagher larger-sieve approach**. Conditional transfer to saturation only through arith19; no closure of Wall II, Omega or Goldbach.

## 1. Exact repeated-grid constraint (strengthens arith19)
Let L=log P, r=s=floor(L^(1/3)), k=rs, J=k+r. In arith19 fix d, distinct right primes v_j, left offsets H={h_1=0,...,h_r}, and distinct recurring anchors x in an interval I of length X. Write F_ij(x)=N-d v_j(x+h_i). Each F_ij is nonconstant and all are positive primes <=P at genuine grid anchors. Also each x+h_i is P^gamma-rough (gamma=4e-22) and gcd(N,d prod v_j)=1. For cuts T=.995,.950,.945 the conditional recurrence is >=P^(delta-o(1)), delta=1-T-.003675>0; X>=P^delta eventually may be used as a containing interval (enlarge it by at most a constant if necessary). Let z<=P^gamma. Remove every anchor for which some F_ij(x) is a prime <=z: there are at most k*pi(z) such anchors by injectivity of each affine form. This costs o(P^(delta-o(1))) for fixed delta>gamma. Let A be the remaining anchors; A_p denotes their reduction mod p. The same deletion works for any z=P^eta with eta<delta, but enforce left roughness only up to P^gamma.

For p<=z, let H_p,V_p denote the respective reductions. For large P, all v_j>sqrt P, so none vanish. If p does not divide dN, the sets A_p+H_p and W_p={0} union {(N/d)v^(-1):v in V_p} are disjoint: zero is excluded by roughness and each other residue by the reflected prime labels. Since |W_p|=1+|V_p|, Cauchy-Davenport implies
  **|A_p|+|H_p|+|V_p| <= p.**                    (1)
If p divides N (then it does not divide d), or p divides d (not N), roughness still gives |A_p|+|H_p|<=p. Without using roughness, the first bound has p+1 on the right. This is a bound on the simultaneous recurrent-set occupancy, not merely existence of a single avoiding anchor. For example if V_p covers all p-1 units and |H_p|>=1, (1) forbids any genuine anchor after the small-label deletion. No probabilistic equidistribution of V is assumed.

Proof of the invoked Cauchy-Davenport theorem: for nonempty U,V in F_p, if |U|+|V|>p their sumset equals F_p by pigeonhole. Otherwise suppose sum size <=|U|+|V|-2, enlarge it to that size E; the polynomial prod_{e in E}(u+v-e) vanishes on U x V yet has coefficient binomial(|U|+|V|-2,|U|-1) nonzero mod p. Lagrange interpolation on U x V states this coefficient equals a weighted sum of those zero values, contradiction. Reference: H. Davenport, On the Addition of Residue Classes, JLMS 10 (1935), 30–32 DOI 10.1112/jlms/s1-10.37.30 (publisher metadata); N. Alon, Combinatorial Nullstellensatz, Section 2 Cauchy-Davenport polynomial proof in primary PDF https://web.math.princeton.edu/~nalon/PDFS/null2.pdf. Neither assumes hypotheses on our arithmetic beyond prime p.

## 2. Explicit ceiling for ALL larger-sieve choices
Let g(p) denote the number of mod-p residues allowed by the k label nondivisibility tests, together with any of the r left roughness tests. Use tests for which the surviving anchor set avoids the corresponding roots; most importantly, do not exclude F_ij(x)=p without the preceding deletion. At any admissible p, each nonconstant linear congruence removes one class and a constant nonzero form removes none. No form is identically zero here: a vanishing coefficient p|d v_j entails p does not divide N. Thus
  max(1,p-J)<=g(p)<=p.                               (2)
This is true irrespective of correlations or determinant collisions. Permit prime powers as well: sole mod-p exclusions lifted to p^a give g(p^a)=p^(a-1)g(p).
 
P.X. Gallagher, [A larger sieve](https://matwbn.icm.edu.pl/ksiazki/aa/aa18/aa1819.pdf), Acta Arithmetica 18 (1971) 77–81, Theorem 1 p.77, Eq.(2), DOI 10.4064/aa-18-1-77-81, primary theorem/proof retrieved. It allows arbitrary finite sets S of prime powers. Put Theta=sum_{q in S} Lambda(q), B=sum_{q in S} Lambda(q)/g(q). Its upper bound on anchor count is (Theta-log X)/(B-log X), if B>log X. Re-derive: if n distinct anchors, Cauchy gives >=n^2/g(q)-n ordered distinct pairs congruent mod q; sum Lambda(q) over q dividing each nonzero difference <= log X. Thus n^2 B - n Theta <=n(n-1)log X. This checks the exact interval normalization.

**Theorem.** For any X>0 such that Y=X exp(-C_J-2)>2J and 2(Y-J)>=log X, where C_J=(16J+68)log 2, EVERY positive-denominator Gallagher bound using only the lifted permitted-residue numbers (2), with ANY S, is >=Y-J. In particular for r=s=floor(L^(1/3)), X>=P^delta and X<=P^O(1), the numerical bound is never smaller than X exp(-O(L^(2/3)))=X P^(-o(1)). This asserts a ceiling on the *method's upper bound*, not a lower bound on prime anchors.

Proof with elementary explicit constants. Chebyshev theta(t)<=4t log 2 for t>=1 by dyadic central binomial coefficients: theta(2n)-theta(n)<=2n log 2, and sum for n=2^a. For integer n>=1, log(n!)>=sum_{p<=n} floor(n/p)log p, hence sum_{p<=t}log p/p<=log t+4log 2 for real t>=1 (use n=floor t). Dyadic intervals give sum_{p>2J} log p/p^2<=8log 2/J. Therefore for any selection of powers with base prime p<=y,
  sum Lambda(p^a)/g(p^a) <= sum_{p<=y} p log p/((p-1)g(p))
  <= 2 theta(2J) + sum_{2J<p<=y} (log p/p + 4(J+1)log p/p^2)
  <= log y + (16J+68)log 2.
Indeed p >=2J+1 gives p/[(p-1)(p-J)] - 1/p <=4(J+1)/p^2; small primes use g(p)>=1 and p/(p-1)<=2. The last constant uses J>=1; if y>=2J, the stated bound follows by enlarging nonnegative sums. With y=Y, contributions from base primes <=Y are <=log X-2. Let D=B-log X>0. Then sum_{p^a in S,p>Y} Lambda(p^a)/g(p^a)>=D+2. But each g(p^a)>=p-J>Y-J, so Theta>=(Y-J)(D+2). Subtract log X, divide by D, and apply 2(Y-J)>=log X. This proves the theorem including arbitrarily large moduli and selectively chosen primes, no estimate for prime tuples or zero-free regions required.

The argument depends crucially on using the *permitted* classes, not the unknown actual occupancy |A mod p|. If a further estimate proved rank concentration or sharp collective holes beyond the J congruences, Gallagher could behave differently. For example using all prime moduli up to z=P^eta with eta<delta, B<=eta L+C_J<log X, so the usual denominator is negative. For any selected prime powers whatsoever, the method cannot turn a polynomial recurrence lower bound into a power-smaller upper bound. If the arith19 recurrence needs only a subpower/log saving in a particular sublayer, this theorem does not disprove that sublayer route; it specifically bars a fixed positive exponent of improvement over the containing length.

## 3. Matching local-count obstruction, including the physical label interval
The obstruction is not only failure of an inequality. For every admissible shape g(p)>=1, let y=c log P for fixed c=delta/(16 log 2), Q=prod_{p<=y}p. Then Q<=P^(delta/4)<=X^(1/4). CRT gives exactly Q*rho allowed residues modulo Q where rho=prod_{p<=y}g(p)/p. Since for p<=2J one has g(p)/p>=1/p and for p>2J log(1-J/p)>=-2J/p,
  rho >= exp[-8J log 2 - 2J(1+log y)]=P^(-o(1)).
Any interval of X consecutive integers contains at least (X-Q)rho allowed points by complete CRT blocks. Thus congruences up to c log P leave X P^(-o(1)) survivors, uniformly in all admissible shapes. These survivors need NOT be prime or P^gamma-rough.

Uniform N is especially important: choose N divisible by the primorial up to J, and gcd(N,d prod v_j)=1. For any H arising from P^gamma-rough a_i, for p<=J choose x=a_1 mod p; then all x+h_i units (eventually J<P^gamma) and all labels nonzero mod p because p|N and p does not divide d v_j. For p>J at most J roots excluded, so all p admissible. Such heights are not excluded by parity or size: the primorial up to J is exp(O(J))=P^o(1), so in [P^K,2P^K] there are P^(K-o(1)) such multiples; if d is a prime >J and v_j>sqrt P, removing those divisible by d or v_j costs relative O(1/d+sum_j 1/v_j)+o(1). This does not assert that these heights satisfy the narrow saturation hypotheses.

For a constructive locally admissible control without assuming a genuine grid, set K=1.60, u=.94, beta=.001, choose d prime in [P^beta,2P^beta], choose s distinct primes v_j in [P^u,2P^u] in one bin of width L^3 (PNT gives average bin count ~L^2/u). Thus v_j<=P^.945 eventually. Let h_i=(i-1)prod_{p<=r}p, so H's span exp(O(r)) is within arith19's L^(2s+1) bound. For p<=r there is a single offset residue, for r<p<=J at most r<p; hence the offset tuple always admits a unit translate. Choose N as above. The common interval for all 1<=F_ij(x)<=P is
  [(N-P)/(d v_1)-h_1, (N-1)/(d v_s)-h_r]
taking v_1<v_s and h_1=0,h_r=max. Its length equals P/(d v_1) - O(N L^3/(d v_1^2)+h_r+1), hence (1-o(1)) P/(d v_1) since K-u<1 and beta+u<1. The same CRT bound leaves P^(.059-o(1)) points there obeying all local tests p<=c log P. This control matches the scale and cluster geometry but does NOT impose actual simultaneous primality or actual canonical factorization a_i=q_i M_i. No Dickson conjecture invoked. It is a counter-obstruction to modular-only proof uniformly in N, not a counterexample to the project.

## 4. Reproducible diagnostics / coverage
Ran Python 3 local, Lean/lake absent. Sampled 1170 nonempty modular cases (p<=101, random N,d,H,V, excluding right prime p), checked (1),(2). Exact CRT example N=30030,d=17,H=0,6,12,V=101,103,107, y=13: Q=30030, interval length 60077 starting 1234, rho=128/3003, actual 2560 survivors; proven conservative lower bound 3846016/3003. Formula check for r=2,3,4,8 and y=5000: worst-envelope B (all powers) 14.2359,19.6879,26.2867,76.4176 versus explicit bounds 122.1933,188.7355,277.4583,854.1568. These finite checks do not replace proofs.

Minimal reproduction:
```python
from math import prod,isqrt
from fractions import Fraction
def primes(n): return [p for p in range(2,n+1) if all(p%d for d in range(2,isqrt(p)+1))]
N,d,H,V=30030,17,[0,6,12],[101,103,107]
def ok(x,p): return all((x+h)%p and all((N-d*v*(x+h))%p for v in V) for h in H)
ps=primes(13); Q=prod(ps); X=2*Q+17
rho=prod(Fraction(sum(ok(x,p) for x in range(p)),p) for p in ps)
good=sum(all(ok(x,p) for p in ps) for x in range(1234,1234+X))
assert rho==Fraction(128,3003) and good==2560 and good>=(X-Q)*rho
```
Coverage map: Davenport/Alon finite-field sumset -> (1), theorem exact and rederived. Gallagher Theorem1 prime-power sieve -> explicit method ceiling. Chebyshev/CRT -> unconditional finite local survivor bound. PNT -> short right prime cluster in control, only asymptotic existence. None imports distribution at large modulus.

## First remaining lock
A genuine saturation-conditioned constraint on actual anchor occupancy **beyond** the permitted classes of these affine forms; or a direct power-saving aggregate over canonical marked affine grids. Need exploit genuine factorization plus correlations among labels, not infer local non-admissibility, prime tuple rarity from CRT alone, or polynomial savings from Gallagher using just J exclusions. Distinct-height sprint constraints not automatically transferable to this single-height grid. No paid calls, reruns, workflow/main modifications.

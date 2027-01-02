# Mur II — one singular factor, quantitative normal order of full exact-double cofactors
- Author/lane: ChatGPT / sieve specialist, cycle18, 2027-01-02.
- Source commit: 9ce42b12873aa3d1aa451ed50bc5483ee1bf2ee7 (PR121); main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- Status: proved elementary strengthening conditional only on the previously obtained cycle16 uniform switched discrepancy and cycle17 Selberg diagonalization; ordinary PNT and Mertens used for the asymptotic corollaries. Not a closure of Mur II. No EH/H++/F or extra analytic assumption.
- Dependencies: `wallii-exact-double-dimension-two-20270102.md` §1–3; `wallii-lower-high-cofactor-staircase-20270102.md`. No use of other structural lanes.

## Statement — strengthened sieve (new)
Same parameters as cycle17: P odd prime, P^(5/3) <= N <= P^(42/25) even, L=log P, m=pi(P)-1. For any one of the five certified staircase profiles (rho,sigma,T,t0,h,r0,u)
```
.30 .018 .70 .60 .065 .118 .20
.35 .012 .65 .56 .055 .096 .18
.40 .004 .63 .55 .044 .086 .16
.42 .002 .61 .53 .039 .078 .16
.44 .001 .59 .53 .033 .066 .13
```
take an arbitrary N-adaptive J subset [1,P^rho], arbitrary intervals I_j subset (sqrt P,P^T]. H2 counts triples (j,q,r) with j in J, q prime in I_j, r prime >sqrt P, i=N-jqr an odd prime in [3,P]. Then uniformly in N,J,I_j and for every fixed A>0,
```
H2 <= (2*pi^2)(P-2)/(sigma^2 L^2) * (N/phi(N)) *
      sum_{j in J,(j,N)=1} (1/phi(j)) * sum_{q in I_j prime} 1/q
      + o(P/L^A).                                                   (S18)
```
This replaces the cycle17 factor (16*3000)*(2Nj/phi(2Nj))^2/j by (2*pi^2)*(N/phi(N))/phi(j), i.e. removes one full singular factor and improves the universal constant from 48000 to <20. It is the very same distribution range and error, not another unverified dispersion claim. We count actual exact-double rows injectively by (j,q,r), setting j equal to the whole low cofactor, q<r the two actual distinct high primes. No analogous primality of the complement is assumed for partial marks or exact triples.

## Proof of the sharper Selberg main term
Use cycle17 §2–3 literally: discard i <= z=P^(sigma/2) and i|N with negligible aggregate error, all surviving j have gcd(j,N)=1 (and j is odd). The squarefree forbidden-root density at a prime p<=z is g(p)=1/p when p|Q=2Nj, and g(p)=2/p otherwise. The root decomposition, uniform switched error, admissible Selberg coefficients bounded by 3^omega(d), and the aggregate error o(P/L^A) after expanding the square are unchanged. The deterministic diagonalization gives H2 <= sum_j V_j/G_j + o(P/L^A), V_j=(P-2)/j * sum_q 1/q, with
```
G_j = sum_{d<=z squarefree} prod_{p|d} h(p), h(p)=g(p)/(1-g(p)).
h(p)=1/(p-1) if p|Q; 2/(p-2) otherwise.
```
Cycle17 threw away **all** squarefree d having a common factor with Q; keep them. Define kappa(p)=1 if p|Q, 2 otherwise and multiplicative a(n)=mu^2(n) prod_{p|n} kappa(p). Thus G_j >= sum_{d<=z} a(d)/d. Let t_Q(n) count ab=n with gcd(a,Q)=1. It is multiplicative, t_Q(p^e)=1 if p|Q, e+1 otherwise.

Define a nonnegative multiplicative b(1)=1, b(p^e)=0 for positive odd e, and b(p^(2l))=1 when p|Q, 2l+1 otherwise. For each prime power p^e, (a*b)(p^e)=b(p^e)+kappa(p)b(p^(e-1)) for e>=1. When p|Q this is 1 exactly for all e. When p does not divide Q it is e+1 for even e, 2e>=e+1 for odd e. Thus a*b>=t_Q coefficientwise. In particular
```
sum_{n<=z} t_Q(n)/n <= sum_{d<=z} a(d)/d * sum_{b>=1} b(b)/b.
```
In the last sum b(b) denotes the multiplicative function b evaluated at the integer index (not an extra multiplicity). Its Euler product at p is (1-p^-2)^(-1) if p|Q, (1+p^-2)/(1-p^-2)^2 otherwise. Without omissions the latter product is zeta(2)^3/zeta(4)=5*pi^2/12. Since 2|Q we gain at least the factor (1-1/4)/(1+1/4)=3/5; every other p|Q can only improve the product further. Therefore the product is at most pi^2/4.

Write H_Q(t)=sum_{a<=t,gcd(a,Q)=1}1/a. The unique split of every integer into its Q-prime-supported part v and its Q-coprime part a gives
```
H(t)=sum_{n<=t}1/n <= H_Q(t) prod_{p|Q}(1-1/p)^(-1),
so H_Q(t) >= (phi(Q)/Q) H(t) >= (phi(Q)/Q) log t  (t>=1).
```
Then (sum over b in this display means the integer index, not the multiplicative function)
```
sum_{n<=z} t_Q(n)/n = sum_{a<=z,(a,Q)=1} H(z/a)/a
 >= sum_{a<=z,(a,Q)=1} log(z/a)/a
 = integral_1^z H_Q(t) dt/t
 >= (phi(Q)/Q) (log z)^2/2.
```
All statements with real z use a<=floor(z); the integral equality is exact for all z>=1. Combining yields
```
G_j >= (2/pi^2)*(phi(Q)/Q)*(log z)^2
    = sigma^2 L^2/(2*pi^2)*(phi(Q)/Q).
```
Use 2|N and gcd(j,N)=1, so Q/phi(Q)=(N/phi(N))*(j/phi(j)); substitution proves S18. This proof uses absolutely convergent Euler products and retains local roots when p|Q; the product gain is not a heuristic singular series. Constants and inequalities are uniform even if Q varies with N,j.

## Consequences (new): adaptive weighted and unweighted mass
Mertens' product and sum theorems give for all sufficiently large P, uniformly N in the sector,
```
N/phi(N) <= 4 log L,       sum_{sqrt P<q<=P^T}1/q < 1.
```
For the first, use p<=L in the full Mertens product; p>L dividing N contribute logarithm <=log N/[(L-1)log L]=o(1). The second follows from log(2T)+o(1)<1. Since m>=P/(2L), the contribution of H2 from any J meeting H2>=delta*m for fixed delta>0 enforces
```
S(J)=sum_{j in J}1/phi(j) >= delta*sigma^2*L/(320 log L).       (M18)
```
Indeed S18's error is eventually <=delta*m/2, and 2*pi^2<20. In particular adaptive families of full cofactors with S(J)=o(L/log L) are excluded at positive density. If j>=P^beta, their cardinality must diverge accordingly.

A further unweighting substantially improves H17 of cycle17. Set w(n)=n/phi(n), H(J)=sum_{j in J}1/j. For each integer k>=2, w(n)^k=sum_{d|n} a_k(d), where a_k is squarefree multiplicative with a_k(p)= (1-1/p)^(-k)-1. Hence
```
sum_{n<=X} w(n)^k/n <= H(X) prod_{p<=X}(1+a_k(p)/p)
 <= e H(X) (4 log(2k))^k                                 (k sufficiently large).
```
For p<=2k bound 1+a_k(p)/p by (1-1/p)^(-k), then apply Mertens to get (4 log(2k))^k. For p>2k, -k log(1-1/p)<=k/(p-1)<=1 and exp(x)-1<=2x on 0<=x<=1, giving sum_{p>2k} a_k(p)/p <=2k sum_{n>2k}1/[n(n-1)]=1. These constants are uniform in X. Take k=ceil(4 log log L), W=8 log(2k), X=P^rho. Then
```
sum_{n<=X,w(n)>W} w(n)/n <= e H(X) W*2^(-k)=o(L/log L).
```
Thus S(J)<= W H(J)+o(L/log L) for every adaptive subset J. With (M18) this yields, for large P,
```
H(J) >= delta*sigma^2*L/(5120 log L log(2k)),   k=ceil(4 log log L).   (U18)
```
Compared with H17's L/(log L)^2, this has denominator (log L)*(order log log log L). If every j>=P^beta, |J|>=P^beta H(J).

## Consequences (new): normal order in covered actual exact-double rows
For integer j odd, write omega(j) for number of distinct prime factors and Omega(j) for total count with multiplicity. Fix theta in (0,1], Y=exp(L^theta), X=P^rho. For T(j) either omega_{p<=Y}(j) or Omega_{p<=Y}(j), uniformly in t in [1/2,3/2],
```
sum_{j<=X odd} t^T(j)/phi(j) <= C_rho * L^(1+theta*(t-1)).      (E18)
```
Proof: extend the nonnegative sum to all odd integers with primes <= X. For each p<=min(X,Y), p>=3, the local factor is
- distinct: 1 + t*p/(p-1)^2,
- with multiplicity: 1 + [t/(p-1)]/(1-t/p),
and for p>Y it is the distinct formula at t=1. All have logarithm t/p+O(p^-2) on the fixed t range (with constant uniform including p=3), and the unmarked logarithm is 1/p+O(p^-2). Mertens sum over p<=X, p<=min(X,Y) yields log L+O_rho(1), theta log L+O_rho(1) respectively (theta fixed, including theta=1). No probabilistic independence of actual rows is assumed.

Put ell=log L, choose epsilon=3 sqrt(log ell/(theta ell)); eventually 0<epsilon<=1/2. For T(j) outside ((1-epsilon)theta ell,(1+epsilon)theta ell), use t=1±epsilon in E18. In either tail,
```
S(J_bad) <= C_rho * L * exp(-theta ell * psi_±(epsilon)),
psi_+(e)=(1+e)log(1+e)-e, psi_-(e)=(1-e)log(1-e)+e.
```
Both psi>=e^2/3 for 0<=e<=1/2, by integrating second derivative 1/(1±e)>=2/3. Consequently S(J_bad)=O_rho(L/ell^3). By S18 the number of covered actual rows in either bad set is O_{rho,sigma,theta}(m/ell^2)+o(m). For any fixed finite list of theta cuts, outside o(m) rows simultaneously for distinct and total counts,
```
|T(v)-theta log L| <= 3 sqrt(theta (log L) log log L)
```
with v the whole low cofactor of an actual exact double. In particular theta=1 implies Omega(v),omega(v)=(1+o(1))log L. The same method gives control of repeated factors stronger than just subtracting the two windows: using t=2, the Euler factors of 2^(Omega(j)-omega(j))/phi(j) have first term 1/p and O(p^-2) remainder (p>=3); hence total harmonic mass is O(L). The set with Omega-omega>=3 log log L has mass O(L/(log L)^(3 log 2)); S18 makes its covered row count o(m). This measures multiplicity count, not the absolute size of the squareful part.

Smooth/rough partition: fix 0<gamma<=rho, v=b*d uniquely with b P^gamma-smooth and d all prime factors >P^gamma. For b<=Y0,
```
sum_{v<=X,b<=Y0} 1/phi(v)
 <= (sum_{b<=Y0}1/phi(b)) prod_{P^gamma<p<=X}(1+p/(p-1)^2)
 <<_{gamma,rho} 1+log Y0.
```
The equality of phi factors uses gcd(b,d)=1. The finite sum is <=e(1+log Y0) from the divisor identity w(n)=sum_{e|n} mu^2(e)/phi(e), since product (1+1/[p(p-1)])<=exp(1). The rough product is O(1) by Mertens. Therefore any cutoff with log Y0=o(L/log L) contributes o(m) covered rows. This strengthens cycle17's threshold log Y0=L/(log L)^3 to any smaller-than-critical scale L/log L.

## Source audit, scope and unresolved lock
* Montgomery–Vaughan, *Multiplicative Number Theory I: Classical Theory* (2007), §2.2, Theorem 2.7(d),(e), prime reciprocal sum and Mertens product. Primary textbook PDF inspected https://ndl.ethernet.edu.et/bitstream/123456789/23715/1/Hugh%20L.%20Montgomery.pdf ; see also proof of Theorem 2.12 (Turán), §2.4, for the ordinary normal-order context. Our weighted harmonic Euler estimates are proved here; ordinary natural density results cannot simply be applied to adaptive reflected rows.
* Tao, *254A, Notes 4: Some sieve theory* (2015), Selberg sieve equations (29)–(36), Lemma 29, Theorem 30; primary https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/ checked by previous cycle, diagonalization and exact hypotheses pinned there. This note only replaces its G_j estimate, not the exponential-sum step. Cycle16 Graham–Kolesnik and Montgomery–Vaughan derivative/ET dependencies remain as before.
* Exact rational Python checks accompany note; local Lean/lake unavailable as of this cycle. Neither Python finite checks nor asymptotic sieve are claimed Lean-certified. Euler product evaluation uses standard absolutely convergent zeta product and zeta(2), zeta(4).
* First remaining lock: even in covered staircase profiles a positive-density family with weighted cofactor mass comparable to L and typical prime-factor counts remains possible. Most globally necessary exact-double centers are not known to lie in the covered profiles. No control of exact triples/partial rough marks is inferred. Eliminate genuinely harmonically thick typical cofactors uniformly at actual reflected target N, or enlarge dispersion to the complementary sector plus a sharper decisive bound. Neither Goldbach nor Lemma Omega closed. No workflow or paid API changes.

## Addendum: cancellation of the N singular factor on whole coprime families
The last two consequences can actually be strengthened further by retaining (j,N)=1 in the Euler moment. Set M(N)=N/phi(N). For marked T as above, include only odd j coprime N in E18. The Euler factors at primes dividing N are omitted. Since 2|N, the factor at 2 costs just 2 in M(N). For other primes the logarithm of the product times M(N) is bounded by
```
[1+theta(t-1)] log L
 + (1-t) sum_{p|N, 3<=p<=min(Y,X)} 1/p
 + sum_{p|N, p>X}1/p + O_rho(1).
```
The remainder is uniform in t∈[1/2,3/2], and sum_{p|N,p>X}1/p=o(1) since log N=O(L), X=P^rho. The middle sum is O(log log L): split at L, use ordinary Mertens below L, divisor count above L. Thus
```
M(N) sum_{j<=X,(j,N)=1} t^T(j)/phi(j)
 <= C_rho L^(1+theta(t-1))* exp(C |1-t| log log L).
```
Put ell=log L. For 1<=u<=sqrt(log ell) and t=1±u/sqrt(theta ell), the exponential factor exp(C |1-t| log ell) is uniformly bounded (in fact tends to 1). Apply the same Chernoff calculation with epsilon=u/sqrt(theta ell), then S18:
```
number of covered actual exact-double rows with |T(v)-theta ell|>u sqrt(theta ell)
 <= C_{rho,sigma,theta} m exp(-u^2/3)+o(m).
```
The o(m) is uniform over u in this interval since S18 already uniformly allows adaptive J. For ANY positive u(P) tending to infinity use this bound at min(u(P),sqrt(log ell)); the excluded count is o(m). Thus the scale of concentration has been improved to sqrt(log log P) times an arbitrarily slowly diverging factor. This is a deterministic uniform bound for the covered arithmetic cohort, not a central limit assertion. The same cancellation with T=Omega-omega and fixed t=2 (first-order local logarithm is 1/p, not t/p) gives M(N) times its weighted Euler moment O(L). Hence for ANY w(P)→∞ the count with Omega(v)-omega(v)>w(P) is o(m).

Likewise for the smooth part, set B0=max(Y0,L) and assume B0<=X (larger cutoffs need no asymptotic conclusion here). The unrestricted b<=B0 coprime-N sum is bounded by the product over p<=B0, p∤N of (1+p/(p-1)^2). The full product is O(1+log B0) by Mertens, and removing p|N gains the factor prod_{p|N,p<=B0}(1-1/p), because 1+p/(p-1)^2 >= p/(p-1). The remaining factor M(N) restricted to p>B0 is <=exp(log N/[(B0-1)log B0])=O(1). Together with the O_{gamma,rho}(1) rough-product constant (no coprime requirement needed in that factor), this proves
```
M(N) sum_{j<=X,(j,N)=1, smooth_part_gamma(j)<=Y0} 1/phi(j)
 <<_{gamma,rho} 1+log(max(Y0,L)).
```
Hence S18 gives O_{gamma,rho,sigma}(m*(1+log(max(Y0,L)))/L)+o(m) actual covered rows. In particular **every subpolynomial cutoff Y0=P^{o(1)} gives o(m)**, not merely exp(o(L/log L)). For any fixed delta>0 and cohort >=delta*m choose sufficiently small fixed c>0 (depending only on gamma,rho,sigma,delta and the uniform constant in this inequality) so that Y0=P^c gives <=delta*m/2 rows for large P. Thus at least delta*m/2 covered centers must have P^gamma-smooth portion of the full low cofactor exceeding P^c. No lower bound is asserted on c independent of the prescribed delta,gamma,profile. This is a substantial new structural restriction but still compatible with genuinely thick smooth-part families. The same covered-sector and exact-double caveats remain.

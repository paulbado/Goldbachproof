# Complexity pruning, smooth-modulus transfer and a signed discrepancy obstruction

27 December 2026. Continuation of 08af878, 8833701 and aba4f737 on PR #138. This note gives two unconditional pruning steps and proves that the remaining discrepancy cannot be controlled by an absolute-value estimate at the required Goldbach scale. It does not obtain the necessary signed one-sided bound.

Notation: P prime, L=log P, ell=log L, 2P<=N<=4P even, D=floor(sqrt(P)/L^B), X=N-3 as before. I={odd primes i<=P:gcd(i,N)=1}, B_m=#{i in I:i=N mod m}, E_m=pi(P)/phi(m). The coefficient lambda(m) is the lcm coefficient of U_D W_{D,1} W_{D,200}, is squarefree-supported and satisfies |lambda(m)|<=7^omega(m). Put
  delta_m=lambda(m)(B_m-E_m),
  Delta(P,N)=sum_{D<m<=X,(m,N)=1}delta_m.
From aba4f737 and the previous proposed transfer, Goldbach for N=3p+3 would follow asymptotically from Delta>=-2.6 P/L^2.

## 1. All high-complexity moduli can be pruned in absolute value

Set R=floor(30 ell). The following is stronger than controlling the composite detector score: it bounds the entire absolute discrepancy mass of the indicated coefficients, including cancellations inside rows:
  sum_{D<m<=X,(m,N)=1,omega(m)>R}|delta_m|=O(P/L^5).
Indeed a=N-i is odd and the map i->a is injective; if a contains such a squarefree modulus then omega(a)>R. For each a,
  sum_{m|a}|lambda(m)| <= sum_{m|a,squarefree}7^omega(m)=8^omega(a).
Thus the B_m contribution is bounded by
  sum_{a<=4P,omega(a)>R}8^omega(a)
    <=2^(-R) sum_{a<=4P}16^omega(a)
    << P L^(15-30 log 2) = O(P/L^5.7).
Here the elementary divisor expansion of c^omega(n) gives sum_{n<=x}c^omega(n)<<_c x(log(2x))^(c-1). The expected contribution is at most
  pi(P) 2^(-R) prod_{q<=4P}(1+14/(q-1))
    << P L^(13-30 log 2)=O(P/L^7.7)
by Mertens. In particular, all m>D with largest prime factor <=exp(L/(70 ell)) can be removed at this cost, since such m necessarily have omega(m)>=log D/(L/(70 ell))>R for sufficiently large P. This is uniform in N, and independent of the earlier composite transfer.

## 2. Extend the smooth-modulus controlled sector to P^0.524

Julia Stadlmann, On primes in arithmetic progressions and bounded gaps between many primes, arXiv:2309.00425v3 (22 February 2025), Theorem 1, https://arxiv.org/pdf/2309.00425, gives the exponent 1/2+1/40-epsilon on squarefree smooth moduli, uniformly in the integer residue a, with arbitrary logarithmic saving in the sum of absolute AP errors. Choose epsilon=0.001; there is a fixed delta0>0 for which the smooth-modulus sector
  H(P)={m squarefree: m<=P^0.524, every prime divisor q<P^delta0}
satisfies for every A>0
  sum_{m in H(P),(m,N)=1,D<m}|delta_m| <<_{A,B} P/L^A.
Proof: Theorem 1 applied with x=P and a=N estimates the unweighted absolute discrepancies against pi(P; (i,m)=1)/phi(m), uniformly in N. Replacing this main term by E_m costs at most omega(m)/phi(m); removing 2 and prime divisors of N costs at most 1+omega(N) per modulus. Summing with |lambda|<=7^omega over m<=P^0.524, either correction is O(P^0.524 L^7) by the elementary mean-value bound. To insert the weight in the theorem's error use Cauchy-Schwarz and Brun-Titchmarsh exactly as in 8833701:
  sum |lambda| error <= (sum error)^(1/2)(sum |lambda|^2 error)^(1/2),
  sum |lambda|^2 error << (P/L) prod_{q<=P}(1+49/(q-1)) << P L^48.
Taking a sufficiently strong input log-saving yields the claim. All subsets of this sector obey the same absolute bound.

Together with the suitable three-factor sector F(P) of 8833701 and complexity pruning, the remaining discrepancy is supported on
  D<m<=X, (m,N)=1, omega(m)<=R,
  m not in F(P) or H(P) (i.e. m belongs to neither set).
In particular P^+(m)>exp(L/(70 ell)). The union of the removed sectors has aggregate absolute error O(P/L^5). The 0.524 exponent applies ONLY to the specified smooth moduli, not arbitrary moduli. We do not assert a specific numerical value of delta0.

## 3. Absolute-value control of the remaining discrepancy is impossible at the required scale

Write Delta_+=sum max(delta_m,0), Delta_-=sum max(-delta_m,0) over the remaining sector. We prove uniformly in N that
  Delta_+ >> P ell/L^2,    Delta_- >> P ell/L^2.
The constants are positive, possibly very small, depending only on the fixed chosen exponent intervals and s=200. Consequently the sum of absolute discrepancies is not O(P/L^2) even after the above pruning. The proof constructs two disjoint near-P modulus blocks with opposite coefficient signs, for which nearly all harmonic expected mass lies on moduli with B_m=0.

In both blocks restrict to gcd(m,N)=1 and P/sqrt(L)<m<=P. Since N>=2P, these are in (D,X]. They lie outside both earlier distribution sectors for large P, and have bounded omega. Put x_q=log q/log D, w_A=1-sum_{q in A}x_q, v_A=w_A^s for any allowed subset A of prime factors having product<=D, s=200. A singleton has w_q and v_q.

### Negative coefficient block (three primes)

Choose distinct primes r1, r2 with exponents in (0.300,0.310], (0.320,0.330], respectively. Choose r3 prime in (P/(sqrt(L) r1 r2), P/(r1 r2)]. Its exponent lies in [0.36-o(1),0.38], disjoint from the first two. Every singleton is <=D and every pair >D. Therefore in the defining lcm sum the three divisors must be the three different singletons, and
  lambda(m)=-sum_{i!=j} w_{r_i} v_{r_j} <= -6*(0.2)^(s+1).
All singleton w's are >=0.2 for sufficiently large P. The coefficient is strictly negative.

### Positive coefficient block (four primes)

Choose primes r1,r2,r3 in exponent intervals (0.018,0.019], (0.090,0.091], (0.398,0.399], respectively. Choose r4 prime in (P/(sqrt(L)r1r2r3),P/(r1r2r3)]. Its exponent is in [0.491-o(1),0.494], disjoint from the others. The allowed subsets of the four primes consist of the empty set, the four singletons and the three pairs among J={r1,r2,r3}. Indeed each pair in J has exponent <=0.490<0.5, the full J has exponent >0.506>0.5, and every pair containing r4 has exponent >0.509-o(1)>0.5. All inequalities persist for D=P^(1/2)/L^B.

Let T=sum_{q in J} x_q>1. In an lcm triple covering all four primes, r4 must be selected alone by exactly one of the three divisor positions: if two positions select r4, the remaining divisor cannot cover J. Compute the remaining two-factor lcm sums over J. For each choice of pair A in the second position, the first position must use the missing singleton or one of its two pairs. For a linear weight this signed sum is 1-T; for a constant weight it is 1. If the second position is a singleton j, the first must be its complementary pair, with positive sign. Therefore the exact coefficient is
  lambda(m)=(T-1) sum_{A subset J,|A|=2} v_A
             +sum_{j in J} w_{J\{j}} v_j
             +w_{r4}(sum_{j in J}v_j-sum_{A subset J,|A|=2}v_A)
             +v_{r4} T.
All terms are nonnegative: pair weights v_A are <= their constituent singleton weights and the three pairs can be matched injectively to distinct constituent singletons. In particular
  lambda(m)>=w_{r2 r3} v_{r1} >=0.01*(0.95)^s
for all sufficiently large P, because x_{r2}+x_{r3}<= (0.49+o(1))/0.5 and x_{r1} <=0.038+o(1). Thus the coefficient is strictly positive. This formula uses exactly the original weights, with no approximation other than bounding constants.

### Harmonic expected mass and removal of hit moduli

In each block the product has a unique labeled factorization by disjoint exponent intervals. For fixed first r-1 primes with product k, the last prime is in an interval of multiplicative ratio sqrt(L) with both logarithms comparable to L. The classical PNT with logarithmic saving and partial summation gives uniformly
  sum_{P/(sqrt(L)k)<q<=P/k, q prime, q not dividing N} 1/(q-1) >> ell/L.
At most O(1) primes in any of these intervals divide N, since all primes are >=P^0.018 and N<=4P, so their removal is negligible. The reciprocal-prime sums over the first exponent intervals are bounded above and below by positive constants via Mertens, even after the coprimality restriction. Hence in each block
  sum_m 1/phi(m) >> ell/L, and sum_m E_m >> P ell/L^2,
by PNT.

We next show the expected mass on hit moduli (B_m>0) is negligible in each block. For such a hit write a=N-i=h k q with q the last prime and h<=4sqrt(L), since m=kq>P/sqrt(L). We may use the previous uniform two-linear-form upper sieve for i=N-hkq prime and q prime, applied to fixed hk coprime to N (as gcd(a,N)=1), and hk odd. Here hk<=4sqrt(L)P^0.64, well below 4P/Z with Z=P^(1/(3R)), R=floor(30 ell). With h_0(t)=prod_{q>2,q|t}(q-1)/(q-2), its bound is
  count(q) << h_0(N)h_0(hk) R^2 P/(hk L^2),
from the earlier two-linear-form sieve note (the full logarithm log(P/hk) would even eliminate the R^2 loss). Summing over h<=4sqrt(L) and the fixed first prime factors, using h_0(hk)<=h_0(h)h_0(k), h_0(h)<<1+ell, reciprocal prime sums O(1) on each exponent interval, sum_{h<=4sqrt(L)}1/h=O(1+ell), and h_0(N)<<1+ell, gives
  sum_m B_m << P(1+ell)^5/L^2
in each block. This is just an upper bound, with no conjectural pair estimate.
For m>P/sqrt(L), m/phi(m)<<1+ell, so E_m<< (1+ell)/sqrt(L). As the number of hit moduli is <=sum_m B_m,
  sum_{m in block,B_m>0} E_m
    << P(1+ell)^6/L^(5/2) = o(P ell/L^2).
Consequently sum_{m in block,B_m=0} E_m >> P ell/L^2.

On these unhit moduli, delta_m=-lambda(m)E_m exactly. Thus the negative coefficient block contributes positive discrepancy mass >>P ell/L^2, while the positive coefficient block contributes negative discrepancy mass >>P ell/L^2. This establishes both lower bounds in section 3, specifically within the still-uncontrolled sector.

## 4. Consequence for the attack

All these estimates hold for the family N=3p+3 as well as for the full band, since exclusion of N's prime factors was already uniform. No estimate for the individual positive or negative discrepancy total can prove Delta>=-2.6 P/L^2 by separately bounding the negative part: the negative part alone exceeds any fixed multiple of P/L^2 asymptotically. Nor can a triangle-inequality estimate of the residual yield that target.

The precise missing step is a cancellation between the two signed discrepancy masses (with the additional contributions of all other remaining moduli). The positive singular-series main term from aba4f737 still stands, but controlling its true error requires a signed comparison, not absolute equidistribution all the way to X. The new proof does not give that comparison. The two pruning statements and discrepancy lower bounds use no earlier full-composite transfer and no GRH/EH. They rest on the cited distribution theorem, classical PNT/Mertens and the prior two-linear-form upper sieve. Proof on paper; independent audit and Lean formalization have not been done, no literature novelty claimed. No change to main.

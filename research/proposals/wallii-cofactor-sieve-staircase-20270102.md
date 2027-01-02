# Mur II: staircase of pointwise composite-modulus sieve levels and marked overload transfer

- **Author (lane):** ChatGPT sieves/distribution, PI Idriss Olivier Bado, cycle 15, 2027-01-02.
- **Source:** PR121 2dc40068e90027d2ae75299251c05e335859d657; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Task:** issue #1/Mur II actual marked q,d incidence with rough common occupancy.
- **Status:** new uniform PAPER estimates derived from prior stationary CRT Type I/II proof; not independently Lean-certified, not effective P0, not a closure of Mur II, M2/M3, Omega or Goldbach. No H++, F, EH, paid calls or reruns.
- **Dependencies:** cycle14 wallii-small-cofactor-marked-reciprocal-sieve §§1–3, cycle13 wallii-extended-stationary-terminal §2 and cycle11 wallii-unweighted-reciprocal-terminal §§2–6 (stationary CRT Type I/II bound, Selberg switch); cycle13 marked-overload-composite-moduli and cycle14 rough-common-occupancy §§1–4. The analytic estimates themselves remain paper dependencies.

## 1. Statement: extended and nonrectangular levels

P tends to infinity through primes; N even, P^(5/3)<=N<=P^(42/25), L=log P,m=pi(P)-1. For fixed profile (rho,sigma,T,lambda) below, J ANY subset of integers P^lambda<j<=P^rho (include j=1 if lambda=0), and I_j ANY interval in (P^(2/3),P^T], all adaptive to N, count H=number of triples i odd prime <=P, j in J, q prime in I_j, jq|(N-i). Then uniformly

 H <= 2(P-2)/(sigma L) * sum_(j in J,(j,N)=1) [1/phi(j)] sum_(q in I_j prime) 1/q + o(P/L^C)       (1)

for every fixed C>0. Exact main term; no assumed bounded harmonic mass. The first four profiles extend the rectangular range from .02 in cycle14 to .12. The last five extend further for corresponding q bands, up to j=P^.27 and q<=P^.75. They are useful for canonical large-low-prime marks; no distribution claimed for the uncovered region.

|rho|sigma|T|lambda|t0|split|h0|h|u|theta|
|---|---|---|---|---|---|---|---|---|---|
|.05|.069|1|0|.872|.909|.038|.121|.244|.9|
|.08|.04|1|0|.872|.909|.038|.121|.244|.9|
|.10|.02|1|0|.872|.909|.038|.121|.244|.9|
|.12|.003|1|0|.87|.91|.04|.124|.248|.9|
|.15|.016|.95|.12|.83|.88|.05|.117|.248|.9|
|.19|.01|.90|.15|.79|.84|.045|.101|.248|.9|
|.22|.006|.85|.19|.77|.81|.04|.077|.248|.9|
|.245|.006|.80|.22|.743|.77|.024|.052|.248|.9|
|.27|.004|.75|.245|.725|.735|.011|.025|.248|.9|

All profiles have max aggregate exponent <=.999. Even after total P^.0004 loss the saving is a fixed positive power. For j intervals overlapping endpoints use strict lower and weak upper, endpoints may be included separately in preceding band.

## 2. Proof: corrected exception deletion and exponent dictionary

Cycle14's restriction j<z=P^(sigma/2) was convenient but unnecessary. Discard ALL prime labels i<=z or i|N. There are O(z+log N) of these (at most log N/log 2 prime divisors N). For each, at most two distinct q>P^(2/3) divide N-i (three would exceed P²>N), and j choices <=tau(N-i)=P^o(1) uniformly. Hence discarded incidences O((z+log N)P^eps)=o(P/L^C). For remaining prime i, if gcd(j,N)>1 and j|N-i, that gcd has a prime dividing i, so i|N, impossible. Hence gcd(j,N)=1 and i coprime to j. This is the new step permitting rho>sigma/2, with no dependence on which cofactors selected.

The exact switch with n_-=N-P-1, n_+=N-3 counts all positive b with n_-<jq b<=n_+. For squarefree s<=P^sigma,coprime to j, q>s, count one class b=N*(jq)^(-1) mod s. Cycle14 formula A_(j,s)=V_j/s+E_(j,s), V_j=(P-2)/j * sum_q 1/q remains exact. Estimate E trivially up to q<=P^t0, then dyadically using ET frequency H0=P^h0 up to q<=P^split, H=P^h above split; clipping to I_j preserves interval product support. Let x dyad scale, a=5/3,b=42/25, phase F=k*n/(j*s*x), n=n_±~N. Type I bound sqrt(s)(x^(2u)*sqrt(F)+x/sqrt(F)). Type II stationary CRT bound with s1=s/gcd(s,kN), M>=c sqrt(x), MB~x, B>=c x^u, R~min(B,x/(F*s1^theta)) is as in cycle14. For clarity, hypotheses are rechecked on each profile:
 F/B >=const P^(a-rho-sigma-3T/2);
 x/(F*s1^theta) >=const P^lambda*x²/(kN).
Thus both lower exponents 2t0+lambda-b-h0 and 2split+lambda-b-h, plus phase a-rho-sigma-3T/2, must be strictly positive. Lower bound j>=P^lambda is essential in high-rho bands (for lambda=0 use j>=1). For R small fixed fraction of min, shifted phase F'=F ell/B between 1 and CM. The nonzero inverse coefficient test unchanged by j^-1, degenerate s0 CRT block treated by normalized L1 <=2^omega(s0), nondegenerate prime s2 frequencies by Weil, stationarity shells then earlier II estimate. All t0<split<T, u<1/4, 0<theta<1; thus prior decomposition applies with F re-scaled and x upper P^T.

Sum 3^omega(s)|E_(j,s)| over all j,s before adaptive selection; all j exponents >-1. For Type I first x^(2u-1/2) use lower t0; all positive x powers use upper T. ET h for upper k powers is also >=h0. The complete exponent array is
 t0+rho+sigma,
 split+rho+sigma-h0,
 T+rho+sigma-h,
 sigma+(b+h)/2+t0*(2u-1/2)+rho/2,
 2sigma+3T/2-a/2+3rho/2,
 (b+h)/2+sigma*(1+theta)/2+rho/2,
 7T/8+sigma*(5-theta)/4+rho,
 T*(1-u/2)+sigma+rho,
 5T/4-a/4+5sigma/4+5rho/4,
 3T/4+5sigma/4+rho,
 T/2+sigma+rho (prime powers).
Every entry <=999/1000 exactly (checker), and all three phase/shift margins positive; smallest is .002. Divisor powers, logs and weight factors absorb fixed exponent .0004. This proves aggregate discrepancy o(P/L^C), uniformly in adaptively clipped windows. In particular no growing union of nonuniform o(1)'s.

Cycle14 Selberg diagonalization on squarefree l<=z with gcd(l,j)=1, g(l)=1/l gives energy 1/G_j, G_j>=phi(j)/j*log(z+1); weights <=1. Errors sum over squarefree s=[l,e] with multiplicity <=3^omega(s) (above). Since exceptional i discarded and remaining i coprime j, the omitted sieve primes dividing j are harmless even when j>z. Together log(z+1)>=sigma L/2 and divisor switch prove (1).

## 3. Stronger transfer by weighting overload rather than counting incidences

In prior actual internally robust BF core, active high q<=U=P/L^5, q does not divide N (would have only owner q), t=log q/L, x_q=q n_q/m, c=1.02. Coprime Brun-Titchmarsh uniformly gives x_q<=2(1+o(1))/(1-t). Therefore each positive overload incidence w=t(1-c/x_q)_+ <= f(t)+o(1), f(t)=(1-c/2)t+(c/2)t² positive increasing for t>=2/3. Use (1) for all upper subintervals and integrate (finite layercake exact, uniform error from (1)). For any profile, marked incidences subset of its counted triples, their total weight W <= [2/sigma A(T)+o(1)]m*sum_(distinct j)1/phi(j)+o(m), where
 A(T)=(1-c/2)(T-2/3)+(c/4)(T²-4/9).
This follows by weighted partial summation on prime reciprocals with t>=2/3, or fixed finite partitions and then refinement. For bounded harmonic mass the multiplicative o becomes additive o(m); if harmonic mass>1 the lower harmonic conclusions below are automatic. A(1)=61/200 exactly, replacing previous log(3/2)=.405465... by .305.

For cycle13 total marked weight >=.0018m, split at d_i<=P^rho. If larger-divisor marks carry <.0009m then the distinct smaller canonical d_i have harmonic mass asymptotically >=.0009*sigma/.61. Example rho=.05,sigma=.069 yields >.000101 eventually (improves old .0001 despite 2.5x range in exponent); rho=.12,sigma=.003 yields >.000004 eventually. For cycle14 rough common occupancy weight >=.0012m, same argument split at .0006m; at rho=.12 either large marks carry >=.0006m or harmonic mass >.0000029 eventually.

Crucial exact canonical-divisor improvement: if we multiply factors in decreasing order until first product exceeds B=P^beta, and selected d>B², then d is itself a single prime. Indeed if multiple factors selected, last factor <= preceding product<=B, so d<=B². Thus large-divisor alternative is genuinely a PRIME d_i>P^rho, not merely a prime factor >P^(rho-beta) as in cycle14. Applies to beta=.002 or .00205 and all profiles. The rough common-occupancy lower bound y_d>kappa on the same core thus becomes genuine large low prime cohort occupancy in that alternative, and two exclusive cohorts remain as before. No contradiction to arithmetic: these possibilities are not excluded. On small marks use RS (3.42) j/phi(j)<=5(1+loglog P) eventually, giving #distinct d_i>=harmonic_lower*P^beta/[5(1+loglog P)].

For the staircase, partition J by successive rho bounds; for each of the last five bands count covered marks q<=P^T with interval I_j=(P^(2/3),P^T]. The sum of profile caps is a valid upper on all covered marks; remaining large marks satisfy d_i prime and lie above staircase (e.g. d_i>P^.27 or d_i>P^.245 with q>P^.75). This is a genuine nonrectangular uniform bound supplementing cycle14, not a claim of joint cancellation or arbitrary masks.

## 4. Bibliographic audit and first remaining lock

Reopened primary Montgomery–Vaughan, Multiplicative Number Theory I, Thm16.3 p.558 (https://public.websites.umich.edu/hlm/math775/ch16.pdf), arc discrepancy for arbitrary finite points. Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Thm2.1–2.2 pp.7–8 (https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf): monotone first derivative and comparable nonzero second derivative; text extraction of source images unavailable this cycle, prior pinned proof locates assumptions. Harcos, Weil's bound for Kloosterman sums Thm1 (https://users.renyi.hu/~gharcos/weil.pdf), prime p>2 and both nonzero args; zero-frequency -1 and p=2 elementary. Montgomery–Vaughan The large sieve Thm2 (1.10) (https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), coprime residue and interval length >q, met by core pin q<=P/L^5. Rosser–Schoenfeld Thm16 (3.42) (https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf). Prior proof's stationary CRT/Vaughan bound is inherited rather than reproduced anew, no Hughes reflected assumption. All new exponents exact rational, canonical claim checked 237356 relaxed finite cases; these do not certify asymptotic analysis. Lean/lake absent locally; not formalized. 

First remaining lock: rule out enough of the actual prime-pair residual region above the staircase, or bound harmonic mass of adaptive small marks using genuine joint common-occupancy and smooth-core constraints. The present estimate allows large total mass for arbitrary marks. No finite test or rare-exception count closes Mur II.

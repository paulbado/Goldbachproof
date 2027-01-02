# Wall II: complementary smaller-high cofactor sieve without stationary CRT

- PI Idriss Olivier Bado / ChatGPT sieve lane, Jan 2 2027, cycle16; PR121 source 07e4be97cc088c15e196de4626b98bdadb872757; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; issue #1/M2-M3.
- Status: paper uniform upper sieve, new complementary profiles from an ordinary second-derivative Type II estimate, not Lean certified or effective P0; inherited divisor-switch, Type I and Selberg steps of cycle14–15. No H++, F, EH or closure.
- Dependencies: wallii-small-cofactor-marked-reciprocal-sieve §§1–3 (cycle14), wallii-cofactor-sieve-staircase §§1–2 (cycle15), wallii-full-high-bathtub-wedge (cycle15). No prior stationary CRT Type II assumption used in the NEW profiles.

## Statement
P prime tending to infinity, N even in [P^(5/3),P^1.68], L=log P, m=pi(P)-1. For each fixed profile below, J arbitrary subset {1,...,floor(P^rho)}, I_j arbitrary interval inside (sqrt P,P^T], both adaptive at N. H counts (i,j,q) with i odd prime<=P, j in J, q prime in I_j, jq|(N-i). Then uniformly for every fixed C>0,
 H <= 2(P-2)/(sigma L) sum_{j in J,(j,N)=1} 1/phi(j) sum_{q in I_j}1/q + o(P/L^C).
This extends prior cutoff q>P^(2/3) into balanced lower sector and reaches j<=P^.44 for q<=P^.59. Not merely same method with better exponents: the old stationary criterion x/(F s1^theta) need not grow, so this proof uses straightforward Fourier L1 and a fixed short shift instead.

|rho|sigma|T|t0|h|r|u|maximum exponent|
|---|---|---|---|---|---|---|---|
|.30|.018|.70|.60|.065|.118|.20|.9805|
|.35|.012|.65|.56|.055|.096|.18|.9761|
|.40|.004|.63|.55|.044|.086|.16|.99275|
|.42|.002|.61|.53|.039|.078|.16|.995|
|.44|.001|.59|.53|.033|.066|.13|.998|

## Proof
Discard i<=z=P^(sigma/2) or i|N as cycle15, now at most THREE distinct high q>sqrt P divide each N-i (four exceed P²), j choices at most divisor bound P^o(1). Error O((z+log N)P^eps). Thereafter coprime j,N. Same exact switch A_(j,s)=V_j/s+E_(j,s) with s squarefree <=P^sigma, gcd(s,j)=1, q>s; V_j=(P-2)/j sum_q 1/q. Sum errors before adaptive selection. Trivial floor errors for q<=P^t0, else clipped dyadic q~x, ET with H=P^h as prior. Need sum over all j,s of discrepancies; weighted frequencies 1/k, k<=H; n=N-P-1 or N-3, F=k*n/(j*s*x). Type I via Vaughan cutoff x^u, same proof of cycle14:
 S_I << P^eps sqrt(s) [x^(2u) sqrt(F)+x/sqrt(F)].

NEW Type II: split both variables dyadically MB~x with larger M>=c sqrt(x), smaller B>=c x^u; set R=floor(P^r) (strict r<u*t0). Cauchy in M followed by van der Corput differencing in B, R<=B/2 eventually, gives diagonal x²/R and correlation shifts 1<=ell<R. For fixed b,b+ell, m in interval intersection from clipped product constraints. Correlation real phase is (kn/(js))*(1/b-1/(b+ell))/m, whose second derivative is comparable to (F ell/B)/M² uniformly (k>0). Periodic coefficient includes inverses mod s and nonunit indicators; it is bounded by 1 and its normalized finite Fourier expansion has L1<=sqrt(s) by Parseval/Cauchy. Add each Fourier linear term to the real phase; its second derivative is unchanged. Standard second derivative test bounds m sum by O(sqrt(s)[sqrt(F ell/B)+M/sqrt(F ell/B)]), WITHOUT F ell/B<=M and WITHOUT stationary-shell restrictions. Divisor coefficient factors P^eps; the Cauchy step removes all m-dependent arithmetic coefficients. Summing ell using sum sqrt(ell)<<R^(3/2), sum 1/sqrt(ell)<<sqrt R, one obtains
 |S_II|² << P^eps x² [ 1/R + sqrt(s)*sqrt(F R/B)/M + sqrt(s)*sqrt(B/(F R)) ].
Indeed off-diagonal prefactor MB/R, sum over ell and B choices of b; divide by x². There is no need for any Weil bound, since Fourier L1 uses only periodic boundedness. Substitute MB~x and B<=C sqrt x, take square roots:
 |S_II| << P^eps [x R^-1/2 + x^(3/8)(kn/j)^(1/4)R^(1/4)
                  + x^(11/8)s^(1/2)(kn/j)^(-1/4)R^-1/4].
Use partial summation as in cycle14 to remove Lambda log weights, prime powers O(P^(T/2) log²P). All j exponents >-1. Sum s<=P^sigma with 3^omega(s), j<=P^rho. Total exponent array after ET weighted sums:
 t0+rho+sigma,
 T+rho+sigma-h,
 sigma+(b+h)/2+t0(2u-.5)+rho/2,
 2sigma+3T/2-a/2+3rho/2,
 T+rho+sigma-r/2,
 sigma+3T/8+(b+h+r)/4+3rho/4,
 3sigma/2+11T/8-(a+r)/4+5rho/4,
 T/2+rho+sigma.
Here a=5/3,b=42/25; each <=.998 exactly, with r<u*t0 margin >=.002. Fixed exponent .0005 absorbs all divisor/log/partition losses; uniform error o(P/L^C). Type I first uses x>=P^t0 (exponent 2u-.5<0), all other powers use x<=P^T. Same Selberg diagonalization as cycle15 on s squarefree, sieve radius z, omitting primes dividing j; G_j>=phi(j)/j log(z+1), weights <=1, aggregate remainder multiplicity <=3^omega(s). This proves cap. No growing union of nonuniform little-o.

## Joint application
Cycle15 forces >.0015m centers with >=2 high q,r and full-low v>P^.0665; choose smaller high q <=P^((1.68-.0665)/2)=P^.80675. For each such center any low divisor j is valid. Covered profiles give pointwise bound for those centers with selected mark j and q in profile. If mark is prime j in fixed strip P^lambda<j<=P^rho, harmonic mass <=log(rho/lambda)+o(1), q reciprocal <=log(2T)+o(1). Thus e.g. .30/.70 profile and strip (.299995,.30] bounds centers by <.00075m (using log(a/b)<=a/b-1), so at least .00075m high-residual centers MUST lie outside that joint narrow strip, if selected marks are prime; if not prime they are automatically outside. More generally if >.0015m all lie in some one such profile their selected distinct marks must have harmonic mass >=.0015*sigma/[2log(2T)]-o(1). These are honest exclusions of concentration, not a claim the full residual corridor is covered. Larger d and q outside complementary staircase remain unbounded.

## Bibliography, checks, first gap
Primary Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Thm2.2 p.8 (publisher PDF screenshot reopened this cycle) (https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf) second derivative test comparable nonzero derivative, and elementary differencing inequality (same text Lemma 2.5 p.10, publisher screenshot reopened; shifted-sum Cauchy inequality verified); MV Multiplicative Number Theory I Thm16.3 arc discrepancy (https://public.websites.umich.edu/hlm/math775/ch16.pdf). Exact hypotheses given above. Prior cycle14 Selberg square and Type I proof dependencies remain auditable paper, not Lean. Checker: rational exponents, strict shift, strip constants, exact finite divisor-switch diagnostic. Remaining lock: pointwise restriction of actual full-low cofactor marks to sufficiently small harmonic mass or stronger uncovered band estimate. No paid calls, no rerun/push or main edit.

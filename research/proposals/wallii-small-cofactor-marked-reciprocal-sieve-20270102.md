# Mur II — pointwise small-cofactor marked composite-modulus cap

- **PI / lane:** Idriss Olivier Bado / ChatGPT sieves and distribution.
- **Date:** 2027-01-02, 14 UTC.
- **Source:** PR121 88caf3ec12a3368830a7a05f2228fd4f91d2204a, main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Status:** new uniform asymptotic PAPER upper bound for actual marked composite-modulus incidence with an adaptive set of small cofactors and separately adaptive q-windows. Conditional consequence for hypothetical BadFamily. No H++, no new axioms, no pointwise bound on arbitrary large low-cofactors, no effective P0, no closure of Mur II, M2/M3, Ω or Goldbach.
- **Dependencies:** cycle 13 wallii-extended-stationary-terminal-20270102.md §2 and cycle 11 wallii-unweighted-reciprocal-terminal-20270102.md §§2–6 (reciprocal prime-supported Type I/II and Selberg); cycle 13 wallii-marked-overload-composite-moduli-20270102.md §§A–C (marked overload). This is a new simultaneous cofactor extension, not merely tuning the earlier single-q theorem. No average over N.

## 1. Exact target and result

P tends to infinity through primes, N even, 5/3 <= log_P N <= 42/25, m=pi(P)-1, L=log P. Put rho=.020 and sigma=.092. Let J be ANY subset of {1,...,floor(P^rho)}, potentially selected using the actual rows at N. For each j in J choose ANY interval I_j contained in (P^(2/3),P], with real endpoints that may depend on both N and j. Count marked incidences

    H = #{(i,j,q): i odd prime <=P, j in J, q prime in I_j, jq | N-i}.

There is a uniform estimate, directly in true prime reciprocal mass:

    H <= [2(P-2)/(sigma L)] sum_(j in J,(j,N)=1) [1/phi(j)] sum_(q prime in I_j) 1/q + o(P/L^C),       (1)

for every fixed C>0 on the error term. More precisely C can be arbitrary independently of J, all endpoints and N, because the estimates below give power saving; the main factor is P-2 rather than mL. For fixed 2/3<=a<b<=1 and every I_j in (P^a,P^b], if sum_j 1/phi(j)=O(1), this yields

    H/m <= (2/sigma) log(b/a) sum_(j in J) 1/phi(j) + o(1).      (2)

Without the O(1) assumption, keep (1) as stated or use a multiplicative o(1) on the coefficient in (2). In particular this is uniform over small-low-divisor marks chosen adaptively, and allows composite modulus jq>P, e.g. j near P^.02 and q near P^.99. No bound is claimed for arbitrary per-q masks with cancellation: any subcollection only inherits the positive upper bound for its containing interval. For an arbitrary product cutoff Dmin<jq<=Dmax, choose I_j intersected with (Dmin/j,Dmax/j]; thus this moving product constraint is covered without a union bound.

## 2. Divisor switch and uniform aggregate discrepancy

Set n_-=N-P-1, n_+=N-3. For each j, count all pairs (q,b) with q prime in I_j, b positive integer, n_-<j q b<=n_+. For squarefree s<=P^sigma and gcd(s,j)=1, divisibility s|(N-jqb) is equivalent to b = N*(jq)^(-1) mod s, because q>P^(2/3)>s. This holds even if s shares prime factors with N. With r a representative in [0,s), the exact count for each q is

    floor((n_+/(jq)-r)/s)-floor((n_-/(jq)-r)/s).

Write A_(j,s)=V_j/s+E_(j,s), V_j=(P-2)/j sum_q 1/q. Each floor discrepancy per q is at most 2. For any fixed C>0 we prove

    sum_(j<=P^rho) sum_(s<=P^sigma,s squarefree,(s,j)=1) 3^omega(s)|E_(j,s)| = o(P/L^C),   (3)

where each I_j is arbitrary. On q<=P^.88, count floor errors trivially, exponent .88+rho+sigma=.992 after divisor/log losses. For q>P^.88 split at P^.9 and dyadically, clipping to I_j. For a dyad of size x (x<=q<=2x up to clipped endpoint constants), use ET frequency cutoffs H0=floor(P^.025) in the lower part, H1=floor(P^.113) in the upper part (x>=P^.9/2). ET for both floor sums, by integrating arc discrepancy over the fractional-part distribution, gives

    |E_(j,s)| << x/H + sum_(k<=H) (|S_+(j,s,k)|+|S_-(j,s,k)|)/k,
    S = sum_(q prime in clipped dyad) e(k n/(j s q)-kN * j^(-1) q^(-1)/s).

Uniformly n=n_±~N. The key point is the real phase parameter F=k n/(j s x) (j in denominator), while the periodic inverse coefficient is kN*j^(-1) mod s, whose gcd with s is exactly gcd(kN,s). The proof of prior terminal theorem can therefore be transferred with F rescaled, not simply with an unexamined larger range of moduli.

Put u=.226, theta=.7. Apply the same Vaughan decomposition with U=V0=x^u (u<1/4), using Lambda and partial summation, prime powers removed at O(P^.5 L^2). Type I uses m<=x^(2u); periodic Fourier L1 norm <=sqrt(s), so its second derivative estimate is

    |S_I| << P^eps sqrt(s)(x^(2u) sqrt(F)+x/sqrt(F)).

For Type II, use dyads MB~x, M>=c sqrt(x), x^u<<B<<sqrt(x). Correlation after Cauchy in M and vector differencing in B with shift ell has second derivative ~ (F ell/B)/M². Put s1=s/gcd(s,kN), s2=s1/gcd(s1,ell), s0=s/s2. Nonunits vanish, and since s is squarefree the CRT blocks are coprime; the s0 indicator has Fourier L1 <=2^omega(s0), whereas each s2 Fourier coefficient is <=2^omega(s2)/sqrt(s2), by prime Weil for nonzero frequency and the exact -1 for zero frequency. The inverse coefficient's nonzero condition is unchanged by j^(-1), a unit modulo s. Given F'=F ell/B between 1 and CM, at most O(s2 F'/M+1) frequencies approach stationarity within 1/s2 since the derivative is monotone and changes by O(F'/M). For them the second derivative test contributes O(M/sqrt(F')); the others use distance j0/s2 and first derivative test O(s2/j0) summed logarithmically. The resulting m-correlation is bounded by

    P^eps (sqrt(s2 F')+M/sqrt(s2 F')+sqrt(s2)log(2s2)).

Use R comparable to min(B,x/(F s1^theta)), with small fixed constants so R<=cB. Then R<=c x/F, so F'<=CM. Also F/B >= c P^(5/3-rho-sigma-3/2)=c P^.054666...; x/(F s1^theta)>=c j x²/(kN)>=c x²/(kN). Its exponent is at least 2*.88-1.68-.025=.055 on lower part, 2*.9-1.68-.113=.007 on upper part. Thus all R grow by a power, and F' has the needed large lower bound; no assumption on relative primality of N and s. With gcd sum sum_(ell<=R) sqrt(gcd(s1,ell)/ell)<=2 tau(s1)sqrt(R), vector differencing gives exactly the earlier inequality

    |S_II|² << P^eps x² [1/R + sqrt(s1 F R/B)/M + (s1 F R/B)^(-1/2)+sqrt(s)/M].

This proof works on each clipped dyad: the variable m runs in the intersection of product and shifted product intervals, still an interval. Extending full ranges for coefficient-norm bounds costs no endpoint-dependent error. Splitting into cases F s1^theta>=M and <M, substituting R and taking square roots yields the same six terms as cycle 13, replacing kN by kN/j:

    case 1: (kN/j)^.5*s^((theta-1)/2), x^(7/8)*s^((1-theta)/4), x^(3/4)*s^(1/4).
    case 2: x^(1-u/2), x^(7/8)*s^((1-theta)/4), x^(5/4)*s^(1/4)*(kN/j)^(-1/4), x^(3/4)*s^(1/4).

The replacement by N/j is valid in the algebra also for nontrivial gcd(s,kN); all powers of s1 have been bounded by the same worst-case s as in cycle 13. Sum j^(-1/2), j^(1/2) and j^(1/4) separately, rather than multiplying each term by a worst-case P^rho. All powers exceed -1. Write a=5/3, b=42/25, h=.113. After summing s,j, with ET weights 1/k and divisor factors, we get these exponents in P:

| Contribution | exponent |
|---|---|
| low trivial | .88+rho+sigma = .992 |
| ET lower | .9+rho+sigma-.025 = .987 |
| ET upper | 1+rho+sigma-h = .999 |
| I first | sigma+(b+h)/2+.88(2u-1/2)+rho/2 = .95626 |
| I second | 2sigma+3/2-a/2+3rho/2 = .8806666... |
| II case1 diag | (b+h)/2+sigma(1+theta)/2+rho/2 = .9847 |
| II stationary corr | 7/8+sigma(5-theta)/4+rho = .9939 |
| II case2 diag | 1-u/2+sigma+rho = .999 |
| II corr second | 5/4-a/4+5sigma/4+5rho/4 = .973333... |
| II final | 3/4+5sigma/4+rho = .885 |
| prime powers | 1/2+sigma+rho = .612 |

All are <=.999 exactly; allow a total exponent loss .0004 for divisor factors, fixed dyad/log factors and coefficient bounds. The resulting power saving proves (3) for arbitrary fixed C. These pointwise summations do not require J predictable or independent of N, or I_j common among j. This is the crucial uniformity distinction from summing an individual little-o statement over a growing set.

## 3. Selberg switch with composite j

Take z=floor(P^(sigma/2)). Discard i<=z: for any row at most two distinct q>P^(2/3) divide N-i (a third entails product>P²>N), and #j dividing N-i is at most tau(N-i)=P^o(1) uniformly; hence discarded incidence O(z P^eps)=o(P/L^C). For sufficiently large P, j<=P^.02<z. For i>z prime, gcd(i,j)=1; so if gcd(N,j)>1, jq|N-i is impossible. Restrict to coprime N,j. Even when j is composite or not squarefree, all sieve primes dividing j already do not divide i=N-jqb; omit them. Sieve weights supported on squarefree l<=z coprime to j, with lambda_1=1 and g(l)=1/l. Set

    G_j(z)=sum_(l<=z,squarefree,(l,j)=1) 1/phi(l) >= [phi(j)/j] log(z+1).

For the lower bound, decompose each integer n<=z uniquely as a*b where all prime factors of a divide j and gcd(b,j)=1. Extend the a sum to infinity to obtain sum_(n<=z)1/n <= (j/phi(j)) sum_(b<=z,gcd(b,j)=1)1/b. Group the latter by rad(b)=l and extend each group to all b with that radical (sum=1/phi(l)); harmonic sum >=log(z+1). Selberg diagonalization with gcd(l,e)=sum_(v|gcd(l,e))phi(v) gives quadratic energy exactly 1/G_j using lambda_l=mu(l) (l/phi(l)) G_(lj)(z/l)/G_j(z). Its absolute value <=1 because all multiples a*b with a|l, b<=z/l squarefree coprime to lj occur in G_j(z), yielding G_j(z)>= (l/phi(l))G_(lj)(z/l). Thus total error in the square majorant is bounded by the absolute sum (3) with multiplicity at most 3^omega(s). The upper bound for each j is V_j/G_j(z)+the remainder, and log(z+1)>=sigma L/2. Summing proves (1). All discarded small labels were treated once globally with the divisor bound, not by assuming terminal uniqueness.

## 4. Quantitative use for the actual marked overload

Cycle 13 yields total overload >=.0018m on actual marked (i,q) with q>P^(2/3), canonical low divisor d_i>P^.002 obtained by multiplying descending prime factors of v_i until first crossing, unique large q. Its weight is <=1. Split these marked incidences by d_i>P^.02 versus d_i<=P^.02. If the first class has weight >=.0009m, each such row has a low prime factor r>P^.018: the last added factor exceeds P^.02/P^.002=P^.018, since the preceding product is <=P^.002; the largest is at least that factor. Otherwise >=.0009m weight is borne by bounded low d_i. Let J be the distinct d_i of that latter class (adaptive), with I_j=(P^(2/3),P]. From (1), the true harmonic mass satisfies uniformly for large P

    sum_(j in J) 1/phi(j) >= .0001,

since .0009 * sigma/(2 log(3/2)) > .000102. This inference does not assume that mass bounded: if it exceeds 1 it is automatic; otherwise use (2). In particular using Rosser--Schoenfeld Thm16 (3.42) and direct small n check gives j/phi(j)<=5(1+log log P) for j<=P. Hence

    #J >= .00002 * P^.002 / (1+log log P).

The low divisors counted here are distinct, not qd products, and each is carried by at least one actual overfull high-prime incidence. This is a new necessary dichotomy: either large-low-prime marked overload >=.0009m with r>P^.018, or a spread of distinct genuine small low divisors with bounded below reciprocal mass. It does not give a contradiction: that much harmonic mass is arithmetically possible, and r>P^.018 is not prohibited. No general per-prime conditional upper on arbitrary overfull masks was assumed.

## 5. Bibliographic and status audit

Primary sources reopened this cycle: Montgomery–Vaughan, Multiplicative Number Theory I, chapter 16 Thm16.3 p.558 (arc discrepancy for arbitrary finite multisets; https://public.websites.umich.edu/hlm/math775/ch16.pdf); Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Thm2.1 and 2.2 pp.7–8 (monotone first derivative and comparable nonzero second derivative; https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf); Harcos notes, Weil's bound for Kloosterman sums, Thm1 p.1 (prime moduli and both nonzero arguments; at zero frequency evaluation -1, p=2 trivial; https://users.renyi.hu/~gharcos/weil.pdf); Rosser–Schoenfeld, Approximate formulas for some functions of prime numbers, Illinois J Math 6 (1962), Thm16 (3.42), p.72, https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf. No direct inference from Hughes (its fixed-shift and subpower band limitations already logged). Vaughan identities, derivative stationary shell and Selberg machinery inherited as specified, not newly independently formalized.

**First unsupported estimate:** extend this cap to the full canonical d_i<=P^.502 or exclude the remaining marked reciprocal spread/high-low-prime alternative on the actual near-full smooth core. The bound alone is an upper for positive marked windows, not a relative signed asymptotic for arbitrary moduli; neither finite checking nor model agreement is closure. Companion checker uses exact rational arithmetic for exponent inequalities and log margin, checks finite congruence switch, cofactor-adaptive enumeration and Selberg energy for small relaxed samples. Local Lean/lake test unavailable if executable absent; no paid calls, no rerun or push by this lane.

Checker execution completed: all listed rational margins passed; 54,829 finite congruence-switch cases and 667 exact Selberg-energy/support cases passed. This is only a check of finite arithmetic and constants, not verification of the analytic asymptotic. No executable Lean or lake found in the session.

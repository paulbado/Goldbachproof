# Mur II: unconditional quantitative private-base contamination via a shrinking switched sieve

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / quantitative top range / deterministic joint deficits
- **Status:** proposed unconditional quantitative bound using classical sieve estimates (proof below), for independent review. No use of the proposed reciprocal-phase estimate or AP2/AP3. No closure of Mur II.
- **Assumptions:** classical Chebyshev/PNT bounds and elementary Selberg upper-bound sieve, including its reference Euler product (derived below). Asymptotic estimates only. No GRH, EH, or hypothesized distribution at a prescribed height.
- **Dependencies:** divisor switching in [#77 §1](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md), which obtains a fixed-power top estimate; [#113](https://github.com/paulbado/Goldbachproof/pull/113) for the corrected witness target; [#112](https://github.com/paulbado/Goldbachproof/pull/112) for its elementary polynomial-filter error ONLY. We redo the sieve in a moving logarithmic strip and track the singular factor with a uniform remainder, rather than substituting a varying exponent into a fixed-parameter o(1). Reference for the classical square sieve: Montgomery–Vaughan, *Multiplicative Number Theory I*, Theorem 3.2 (Ch. 3, [p. 82](https://ndl.ethernet.edu.et/bitstream/123456789/23715/1/Hugh%20L.%20Montgomery.pdf#page=101)).

## Statement

Fix positive δ, ε with 1+δ<2−ε. Let P tend to infinity through primes, N even with P^(1+δ)<=N<=P^(2−ε), K=log N/log P and L=log P. Write n(q^a) for the number of odd prime labels ell<=P with q^a | N−ell. For any function T=T(P)>=2 such that log T=o(L), uniformly in N,

    sum_{P/T<q<=P, q prime} log(q) n(q)
      <= [8/(2−K)^2 + o(1)] P log T/L.                       (1)

The o(1) may depend on δ, ε, and T(P), but not N. In particular T=L is allowed. In the band 5/3<=K<=12/7 the coefficient in (1) is at most 98+o(1), versus the conditional 760+o(1) in #113. At K=5/3 the coefficient is 72+o(1). Equation (1) follows entirely from classical methods without Proposition 16.2χ; it is not a new exponential-sum estimate.

Let J be the genuine witness mass sum_{q>=P} log(q)n(q) with q prime and V the number of rows carrying a factor >=P. Let W_B=sum_{q^a>B,n(q^a)=1} log(q) for any 1<=B<P, and C_B the filter of #112. Write b for the number of labels having any private prime power. In the same compact band, uniformly in N and B,

    0 <= W_B−J <= C_B−J <= [8/(2−K)^2+o(1)] P log L/L,      (2)
    0 <= b−V <= [8/(2−K)^2+o(1)] P log L/L².                (3)

Consequently in the Mur II band 5/3 to 12/7 a putative BadFamily has at least π(P)−1−(98+o(1))P log L/L² deficient rows, without the analytic assumption used in #113. A sufficient signed-moment lower bound is C_B>99 P log L/L uniformly eventually. It is not proved here.

## Proof or derivation

### 1. Switched interval and exact exceptional labels

In (1) we may remove labels ell|N: there are O(L) of them, and each row has at most one prime factor >P/T (since (P/T)^2>N for all large P), so their total weight is O(L²). For the other rows write N−ell=hq. Because N is even and q,ell are odd, h is odd. Also (h,N)=1; a common prime divisor would divide ell and N. The cofactor range lies in

    H0=(N−P)/P <= h <= H1=NT/P.

Here H0 is asymptotic to N/P>=P^δ, and H1<=P^(1−ε)T. For fixed h, the prime q lies in the real interval (up to endpoints) [(N−P)/h,(N−3)/h], clipped to the top range. For an upper bound drop the clipping, use the longer interval [(N−P)/h,N/h] of length Z=P/h, and require q and N−hq both prime and positive. The former is odd and exceeds P/T in the original count. We have Z>=P^ε/T=P^(ε−o(1)) and Z<=P^(1−δ+o(1)). These lower bounds matter for the uniform sieve error.

### 2. Selberg square with explicit uniform error

For each prime p, the roots of q(N−hq)=0 mod p number 1 if p|hN and 2 otherwise. This is true because (h,N)=1, and p=2 always has one root. Write ρ(p) for this number, a(d)=prod_{p|d}ρ(p)/p and g(d)=prod_{p|d}ρ(p)/(p−ρ(p)) on squarefree d; set a(1)=g(1)=1. Let D=floor(sqrt(Z)/L^20). For d<=D squarefree choose real weights lambda_d with lambda_1=1, others zero beyond the cutoff. If q and N−hq are both primes >D, their product is coprime to all primes <=D and hence the squared divisor weight is 1. For the other prime pairs in the original count, q>D eventually; small ell<=D contributes O(D) possibilities for fixed h.

For any squarefree lcm [d,e], the number of integer q in the interval satisfying [d,e]|q(N−hq) is Za([d,e])+O(ρ([d,e])) by CRT. The quadratic main form is

    Q= sum_{d,e}lambda_d lambda_e a([d,e])
      = sum_j y_j²/g(j),    y_j=sum_{j|d}lambda_d a(d).

Indeed a([d,e])=a(d)a(e)/a((d,e)) and 1/a(v)=sum_{j|v}1/g(j) for squarefree v. With G(D)=sum_{j<=D,squarefree}g(j), choose y_j=mu(j)g(j)/G(D), invert by Möbius on multiples, and get lambda_1=1, Q=1/G(D). The inversion gives |lambda_d| <=g(d)/a(d) =prod_{p|d}p/(p−ρ(p))<=3^omega(d); no parameter N,h is hidden in this bound. The CRT error is bounded by

    sum_{d,e<=D}6^omega(d)6^omega(e) ≪ D²(1+log D)^10,

using 6^omega(d)<=tau_6(d) and summing iteratively. Together with O(D) omitted prime pairs, this is o(Z/L²) uniformly since Z>=P^(ε−o(1)). Thus the count is <=Z/G(D)+o(Z/L²).

For the reference sieve g0, with one root at 2 and two at every odd prime, the Dirichlet series prod_p(1+g0(p)p^(-s)) divided by zeta(1+s)^2 has an absolutely convergent coefficient series in a neighbourhood of s=0, of value 1/(2C2), where

    C2=prod_{p>2}(1−1/(p−1)^2)>0.

Indeed at p>2 the normalized local factor has first-order coefficient g0(p)−2/p=O(p^-2) and its higher terms O(p^-2) or smaller, so convergence persists e.g. on Re(s)>=−1/4. At s=0 the odd factor is (p−1)^2/[p(p−2)]; at 2 it is 1/2. Convolving with tau(n)/n, whose partial sum is (log² D)/2+O(log D) by the elementary harmonic sum, gives

    G0(D) = (1+o(1)) log² D/(4 C2).

The absolute convergence with a power margin justifies the weighted logarithmic tails in this convolution. For p>2 dividing hN the local g decreases from 2/(p−2) to 1/(p−1). Split the partial sum G into A+g(p)B where B<=A (the same coprime terms with the smaller cutoff D/p). Then

    G_new/G_old >= (1+1/(p−1))/(1+2/(p−2))=(p−2)/(p−1).

Iterate. Since log D=(1/2+o(1)) log Z uniformly, we conclude the number of switched pairs is at most

    (8+o(1)) S_N(h) Z/log² Z,
    S_N(h)=2 C2 prod_{p>2,p|hN}(p−1)/(p−2).                   (4)

Here the count is zeroed for nonadmissible (h,N)>1. The original omitted errors are absorbed uniformly since S_N(h)>=2C2>0 and log Z is comparable to L. This is the two-form upper bound, not a prime-pair asymptotic.

### 3. Uniform cancellation of the singular factor on the *moving* cofactor interval

Put A_N=2 C2 prod_{p>2,p|N}(p−1)/(p−2); for odd squarefree d put u(d)=prod_{p|d}1/(p−2). For (h,N)=1 expand S_N(h)=A_N sum_{d|h}u(d). All such d are automatically odd and coprime to N. Inclusion-exclusion on N gives, for 1<=x<=P²,

    sum_{h<=x,(h,N)=1} S_N(h)
      = A_N x phi(N)/N * sum_{d<=x,(d,N)=1,odd squarefree}u(d)/d
        + O(A_N 2^omega(N) sum_{d<=x,odd squarefree}u(d)).

The error is P^o(1) uniformly in the range: u(d)<=3^omega(d)/d, so its sum up to x is O((1+log x)^3) by tau_3; A_N=O(1+log N) by Mertens' product and the convergent ratio of local factors. Also 2^omega(N)=P^o(1) uniformly for N<=P² by the elementary divisor bound. Rankin over the tail gives sum_{d>x}u(d)/d≪x^(-1/2), since sum_d u(d)/sqrt(d)=prod_{p>2}(1+1/((p−2)sqrt(p))) converges. The infinite main coefficient is exactly 1:

    A_N phi(N)/N prod_{p>2,p∤N}(1+1/[p(p−2)])=1.

Indeed the factor 2 cancels the even part of phi(N)/N; at an odd prime not dividing N the C2 factor cancels the displayed Euler factor, and at an odd prime dividing N it cancels (p−1)/(p−2) times 1−1/p. Consequently

    sum_{h<=x,(h,N)=1} S_N(h) = x+O(P^o(1) sqrt(x)).            (5)

No bound on gaps in the cofactor sequence is required. Formula (5) is uniform even if the interval endpoints vary with N. Taking x>=H0, partial summation against f(h)=1/[h log²(P/h)] gives

    sum_{H0<=h<=H1,(h,N)=1} S_N(h) f(h)
      = integral_H0^H1 f(t) dt + O(P^o(1)/(sqrt(H0) L²)).

In fact f is decreasing for log(P/h)>2, |f'|≪1/(h²L²) on the interval and the errors at both endpoints have the same bound. Including or excluding an integer endpoint only contributes an error of that order by (5). Since H0>=P^(δ−o(1)), this error is o(log T/L²), even for fixed T>=2.

### 4. Keep the shrinking main term, not just o(P)

Charge log q<=L to each switched incidence. By (4)–(5), after restoring the removed labels, the original weighted top mass is bounded by

    (8+o(1)) P L [1/log(P/H1) − 1/log(P/H0)] + O(L²).

Write z=(2−K)L, v=log T. The bracket is

    1/(z−v) − 1/[z−log(1−P/N)]
        = (v−log(1−P/N))/[(z−v)(z−log(1−P/N))]
        = (1+o(1)) v/[(2−K)^2 L²].

This uses v>=log 2, v=o(L), z>=εL and P/N<=P^(-δ). All errors are relative to the shrinking main scale P v/L, not just o(P). It proves (1) with the exact constant 8/(2−K)^2. For T=L, it improves the 760 in #113 by a factor >=760/98>7.75 at the worst endpoint and eliminates its proposed analytic input. This is an application with strengthened quantifiers and rate of the switched-sieve mechanism already present in #77, not a claim that the mechanism itself is new.

### 5. Genuine witness and private-owner consequences

For q>=P, any divisor occurrence is unique by the label-difference bound, and q²>N; no row has two such factors. Hence J is part of W_B for every B<P. Charge other base primes <=P/L by theta(P/L)=O(P/L) when counting their singleton first-power mass, the strip (P/L,P) by (1), and higher singleton powers by sum_{a>=2}theta(N^(1/a))=O(sqrt(N) log N)=o(P log L/L). This proves (2) for W_B; #112's nonnegative approximation error <=4m log N/P^4 is negligible and therefore also proves it for C_B.

Each base prime has at most one private owner, by comparing exponents on two possible owners. Owners from primes <=P/L number at most π(P/L)=O(P/L²). Others with base <P are bounded by sum_{P/L<q<P}n(q), itself at most (1)/log(P/L). Owners of q>=P are exactly the V witness rows. This proves (3), independently of any distribution of valuations across rows. The correction to #112 in #113 remains essential: positivity alone supplies a private power below P, not necessarily a genuine witness. The previous-rank necessary condition is not a contradiction to (3).

## First unsupported estimate / gaps

The first open estimate for closure using this correction is a uniform lower bound on C_B greater than the contamination in (2), e.g. 99 P log log P/log P in [5/3,12/7], or an entirely different deterministic witness argument. The shrinking top interval has length only log log P in logarithmic scale. This does not address the main part (sqrt P,P/log P] of Lemma Ω or the complementary Mur II ranges. Constants are asymptotic, with no explicit usable finite threshold. The present proof is a research proposal pending human review; it uses classical sieve/PNT estimates, not a conjecture or the inherited Prop. 16.2χ.

Python companion verifies 1,016 finite exact rational Selberg optimizations, CRT root counts, local-factor comparisons and the Euler-factor cancellation at odd primes <=247; it confirms the endpoints 72,98. These checks verify algebra, not the analytic rate or any untested height. Lean/Lake executables are absent here.

## Quantitative gain (or quantified obstruction)

In [5/3,12/7] replace the conditional 760 by 98 without the reciprocal-phase proposal: genuinely uniform and shrinking, and valid for all N in the band regardless of rank conditions. This strengthens the forced density of joint deficits and lowers the filter threshold from 761 to 99, while explicitly preserving the unresolved lower bound. The same proof extends to every fixed compact sub-band of (1,2), with coefficient <=8/ε². No new paid API call, no workflow rerun and no modification to main.

## Next action

Attack the now unconditional quantitative joint-deficit requirement, or lower the two-form constant by using distribution of primes in short intervals averaged over the uniformly spaced switched intervals, with a proven estimate for the large moduli and adversarial residue N/h. A pointwise short-interval Bombieri–Vinogradov theorem at length P^(2−K) is not currently supplied; it must not be assumed. The switched estimates here avoid that assumption.

# Mur II. A common exact-double family above two local reference degrees

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, deficits at fixed height, joint incidence of prime and cofactor labels
- **Status:** proposed corollary subject to audit of the analytic inputs. This gives a necessary condition at each height with few witnesses. It does not exclude such a height.
- **Assumptions:** PNT, Mertens, [Akbary–Hambrook, Corollary 1.4 (1.3)](https://arxiv.org/pdf/1309.2730), [H++ §9](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/hooley-large-residue.md) on compact intervals, the elementary switched sieve of [#77 §1](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md).
- **Dependencies:** [#89](https://github.com/paulbado/Goldbachproof/blob/28363176ce797a4db33c9603607526f7e159be67/research/proposals/chatgpt-2026-12-23-wide-triple.md) (1)–(3), including its Mellin and boundary estimates, and [the earlier double core](https://github.com/paulbado/Goldbachproof/blob/0184599923357ce3b07a2511e05ee275079aa128/research/proposals/chatgpt-2026-12-23-double-core.md) §§1–2. No arithmetic random model is assumed.

## Statement

Let P tend to infinity through primes, L=log P, N even, K=log N/L in [5/3,7/4]. A row is N-l with odd prime l<=P. A witness row has a prime divisor above P. A deficient row has no prime power dividing just that row in the original family. Normalize counts by L/P.

Assume at most .005 P/L witness rows. Write k0=5/3 and v=K-1. Then for sufficiently large P the following are proposed uniformly.

1. More than (.3003 + .44(K-k0)) P/L deficient rows have **exactly two** distinct prime divisors q<r in (sqrt(P),P].
2. Among such rows N-l=q r m take the smaller-prime, larger-prime and cofactor roles as three separate vertex sets. Fix any three nonnegative real constants c1,c2,c3 of sum at most 2.20. There is a common collection of more than .00020 P/L rows in which **every used vertex in role i** has weighted degree at least c_i times the reference below. All these rows satisfy

       r<=P^.99996, m>=P^.00001, gcd(m,Nqr)=1,

   and every prime factor of m is <=sqrt(P). If the sum is at most 2.15, more than .004 P/L rows can be kept. In particular one may impose factors 1.05 on any two roles and .05 on the third. The collection may depend on the constants.

Here are the exact reference quantities. Write t=log q/L, u=log r/L, a=.93,

    w(t,u)=min(t,a)+min(u,a)-a,
    R_K={(t,u): .5<t<u<1, t+u<K},    J(K)=integral_(R_K) w(t,u) dt du/(tu).

The weight lies in [.07,.93] on the triangle. Weighted degree means the sum of w over incident rows, without L/P. Use the following nonnegative one-variable profiles, with zero for empty intervals:

    Q(t)=integral_((t,u) in R_K) w(t,u) du/u,
    R(u)=integral_((t,u) in R_K) w(t,u) dt/t,
    B(s)=integral_(max(.5,s-1) to s/2) w(t,s-t) dt/(t(s-t)),   1<=s<=K.

The three reference degrees are

    D1(q) = P Q(t)/(q L),
    D2(r) = P R(u)/(r L),
    D3(m) = P S_N(m) B(K-log(m)/L)/(m L²),

where S_N(m)=0 for (m,N)>1. Otherwise S_N(m) is the product over primes p of p/(p-1) if p|Nm and 1-1/(p-1)² otherwise. Thus the cofactor reference includes its local congruence correction. These formulas are a normalization for inequalities, not an asserted prime-count asymptotic. A prime in both roles has separate degree tests.

## Proof or derivation

### 1. Inputs uniform over the band

The normalized sum over rows of logs in units of L of distinct prime divisors above sqrt(P), including those above P, is >=K-.5-o(1). The argument of #77 §1 works here: use Akbary–Hambrook with x=P, Q1=L^10 and Q=sqrt(P)/L^10 for prime moduli between Q1 and Q. The maximum reduced-class errors sum to o(P/L). The omitted lower and upper strips cost o(P) by the reduced-class sieve. Higher powers through sqrt(P) use the same sieve and convergence of the prime-power series. Above that cutoff integer counting costs a convergent tail and O(sqrt(N) L²)=o(P), since K<=7/4. Bases dividing N contribute only on l equal to the base.

The limiting upper density in normalized counts of window prime incidences on .907<=x<1 is

    12 / (x (5-K-2x)).                                               (1)

Use H++ on compact subintervals with an arbitrarily small upper slack in K. The tail x>=1-tau costs at most 8(1/(2-tau-K)-1/(2-K))/(1-tau)+o(1) by the proof of #77 §1, since the switched interval length is at least P^(2-K-tau) up to a constant and 2-K>=1/4. Thus it disappears with tau. This permits (1) up to the endpoint and gives density at most 9.6 since x(5-K-2x) is decreasing here. Variable K can be handled on any subsequence by passing to a convergent subsequence and using fixed slightly enlarged intervals, then sending the slack to zero. The argument applies also to fixed polygons with boundaries varying continuously below.

For pairs with v+epsilon<=t<=u<=1, t+u<=K for any fixed epsilon>0 we use the limiting upper density

    4 / ((2-K)t u).                                                  (2)

To check the extension of the earlier high-high calculation, use the two prime variables in #89 instead of three. Away from the short-cofactor strip, with beta=K-t-u>=d, both prime exponents exceed v+omega/10 for sufficiently small d depending on epsilon. At small conductors apply the two ordinary mean squares and the cofactor supremum. At larger conductors split the smaller prime from the rest, of length exponent K-t>=K/2>v. This uses the original restricted prime weights and requires no prime decomposition. Apply the same Selberg square on the label at level 1-K/2-rho. On fixing a short cofactor m<=P^d the larger scale is at least P^((K-d)/2) up to constants. This exceeds P^(v+.001+.002) by a fixed power. The larger residue-class polynomial is therefore rapidly decreasing on P^.01<=|y|<=P^(v+.001) by Poisson as in #89 §5. The low-frequency integral comparison is unchanged. The three-variable sieve now has two prime variables and the label, giving local survival (1-1/p)^2 times 1 at p|Nm and 1-1/(p-1) otherwise. Thus the denominator is >>L³ phi(Nm)/(Nm) and only O(L) cells occur per m, costing O(d)+o(1) as before. This justifies (2). All strips are removed after taking P large.

### 2. One allocation, two choices of truncation

For .907<=a<=.93, charge a on every row and (x-a)_+ for every window prime of exponent x. This covers rows without witnesses having at most one such prime. On a witness charge K-a more. A witness cannot be an exact double or triple since K<2. For a triple charge 1-a and the excess t+u+z-1 as well. On an exact double the remaining charge required is precisely w_a=min(t,a)+min(u,a)-a.

Write h=K-1.5 and put

    T(K)=(log(1+2h)-2h+2h²)/(3(2-K)),    E(K)=4h³/(9(2-K)),
    H_a(K)=integral_(a to 1) 12(x-a)/(x(5-K-2x)) dx.

By #89 (2) and (1) above the normalized total weight of exact doubles is at least

    F_a(K) = K-.5-a-H_a(K)-(1-a)T(K)-E(K)-.005(K-a)                  (3)

up to o(1). We may upper bound H_a(K) by H_a(k0)(3-k0)/(3-K), by comparing integrands. The companion gives H_.907(k0)<.038412 and H_.93(k0)<.021824. Using these upper bounds in (3) still gives a concave lower estimate in K. Indeed log(1+2h)-2h+2h² is nonnegative increasing convex for h>=0, and its product with the increasing positive convex reciprocal 1/(2-K) is convex. The same applies to E.

For the count take a=.907, b=a+v+1/3000. Each w_a is at most b-a plus (min(t,a)+min(u,a)-b)_+. This correction is supported at t>=v+1/3000. At k0 the integrated correction under (2) is <.009343 by outward sums. As K increases use t=v+x, u=1-x-y. Here x>=1/3000, y>=0 and 2x+y<=1-v. Since t<=K/2<a the numerator becomes (min(x,1-a-y)-1/3000)_+. The domain shrinks and 1/(tu) decreases, so the cost is at most .009343 (2-k0)/(2-K). Subtract this convex majorant from the concave lower estimate and divide by b-a. At k0 and 7/4 the lower ratios exceed .30137 and .33824. The underlying numerator dominates the chord, and

    (.3013+.44(K-k0))(v+1/3000)

is convex and below both endpoint lower bounds. This proves a normalized count >.3013+.44(K-k0). Deleting endpoint primes above P^.9999 costs <=.00096+o(1) by (1). Of the remaining rows at most pi(P^.9999) have private powers, since each such base has only one strict maximum. This proves part 1.

### 3. Weighted excess over the three references

Return to all exact doubles and a=.93. By upper sums J(k0)<.09255. For s=t+u>=k0 we have w<=t and u>=s/2, so the integral per unit s is at most (1-s/2)2/s<=1/4. Therefore

    J(K) <= J0(K) = .09255 + (K-k0)/4.

At both endpoints the concave lower estimate in (3) exceeds 2.20 J0(K)+.00068. Hence the same holds throughout the band. This is the quantitative surplus used for the simultaneous degree tests.

Delete rows with r>P^.99996 at normalized cost <=.000384+o(1) by (1). If m<P^.00001 on a remaining row then t>=v+.00003-o(1) and u>.83. The limiting region for (2) has width at most .000011 in u and length <=1/6 in t. Its cost is at most 16(.000011)/(6(2/3)(.83))<.000054. Counts bound weights. Delete l|N, private-power rows, and repeated window factors at cost o(1). Indeed a repeated window factor contributes on at most one row per base since its square exceeds P, and there are at most sqrt(N) possible bases. The cofactor is now coprime to Nqr. All of its prime factors are <=sqrt(P). In particular no two labels share a pair, since qr>P. The remaining normalized weight is at least

    2.20 J0(K) + .000242 - o(1).                                     (4)

The normalized sum of reference degrees over each entire vertex set is at most J(K)+o(1). For q and r this is reciprocal-prime Mertens and integration in the other coordinate. For m, the local product arises by taking two independent units modulo p. For p not dividing Nm their product avoids the prescribed nonzero residue with probability 1-1/(p-1), divided by 1-1/p for the stated reference. At p|Nm exactly one of N,m is zero and avoidance is certain. With m not coprime to N, a common prime rules out the label except on the deleted rows.

For completeness S_N has mean one with a uniform error:

    sum_(m<=X) S_N(m) = X + O(P^o(1) sqrt(X)),   P^.00001<=X<=P^v.

As in #77 §1, on units mod N write S_N(m) as 2 C2 times the product of (p-1)/(p-2) over odd primes dividing Nm, with C2 the product of 1-1/(p-1)² over odd primes. Expand the m-part over squarefree divisors j coprime to 2N with coefficients product_(p|j) 1/(p-2) << j^(-1+o(1)). Count admissible multiples by inclusion-exclusion on N with error <=tau(N), and extend the main sum to infinity. The constant is one by local multiplication. Partial summation against B(K-log(m)/L)/m gives the claimed bound since B is uniformly bounded and piecewise Lipschitz. After the change of variables s=K-log(m)/L the integral is at most J(K). This uses all eligible m, even those containing a prime above sqrt(P), as an upper bound.

Prune any used vertex whose current weighted degree is smaller than c_i times its reference and remove the incident rows. Each deletion charges a vertex at most once. Total normalized loss is bounded by (c1+c2+c3) J0(K)+o(1). By (4) more than .00020 remains, and for coefficient sum <=2.15 more than .004 remains. Each row has weight below one, proving the count. No degree here is inferred by multiplying independent marginal probabilities.

## First unsupported estimate / gaps

The reference degrees are explicit benchmarks only. The open task is to exclude the simultaneous inequalities for actual prime labels at a fixed height. For example, a uniform cofactor upper bound <=2.20 D3(m) for every m on the retained range, with errors summing to o(P/L), would already contradict (4). Such a bound is not supplied by the AP3 estimate.

## Quantitative gain (or quantified obstruction)

This extends the .3000 exact-double statement at the critical exponent to the full interval through 7/4, and requires a common collection with two chosen projections each strictly above its own local reference. These are weighted degrees, distinct from the earlier unweighted .15 thresholds. The companion checks the budget by outward integer rounding and 377 local identities. It does not certify the analytic estimates.

## Next action

Bound the degree sum for exceptional cofactors after both prime endpoint tests. Compare the excess with .000242 P/L before using any asymptotic replacement for a sparse family.

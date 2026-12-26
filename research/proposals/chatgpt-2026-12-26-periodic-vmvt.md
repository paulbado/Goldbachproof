# Mur II. A periodic Vinogradov mean value estimate and a pointwise height cutoff of 9.70

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, deterministic complementary heights and large residues
- **Status:** proposed proof for independent review. Asymptotic, no explicit starting P. This is a pointwise exclusion on a complementary band.
- **Assumptions:** [Heath-Brown, arXiv:1601.04493v3](https://arxiv.org/pdf/1601.04493), Lemma 3 p.10 with the collision count of Lemma 1 p.6, and Theorem 1 for the inherited endpoint. [Bourgain, Demeter and Guth, Theorem 1.1](https://arxiv.org/pdf/1512.01565) at the critical moment. PNT, weighted Mertens, usual divisor bounds, Poisson summation, Montgomery–Vaughan Brun–Titchmarsh (BT), [Akbary–Hambrook Corollary 1.4 (1.3)](https://arxiv.org/pdf/1309.2730#page=3). No Iwaniec linear sieve input.
- **Dependencies:** [#72 §§1–2](https://github.com/paulbado/Goldbachproof/blob/82c7a127a128471337b3e52d0fca76c434d0b485/research/proposals/chatgpt-2026-12-23-reciprocity-periods.md) for the normalization, with a different Selberg split below. [Polynomial strip §§1–3](https://github.com/paulbado/Goldbachproof/blob/b438ed07dc3567dbab490be5fa82492f73151c0b/research/proposals/chatgpt-2026-12-26-polynomial-strip.md) and its dependency [#100 §§1–2](https://github.com/paulbado/Goldbachproof/blob/45ec1303dd3a736afc04f34d31eff3497250ced8/research/proposals/chatgpt-2026-12-26-period-shifts.md) only for the short endpoint, larger heights and powers. No API estimates, stochastic model or exceptional-set input.

## Statement

Fix B>=9.70. As P tends to infinity, let L=log P, N any even integer with 9.70<=K=log N/L<=B. Put I equal to the odd prime labels up to P, n(d)=#{l in I : d divides N-l}. The proposed conclusion, uniform in these heights, is

    sum_(q prime <=P, j>=1) log q n(q^j) <= (K-.005+o_B(1)) P.          (1)

Consequently at least (.004/B) P/L distinct labels l give a prime factor strictly above P in N-l for all sufficiently large P. In particular there is no BadFamily in this band. To infer the unrestricted cutoff one must also have a fixed polynomial ceiling on bad heights, or a separate exclusion for higher heights. The old #72 numbers were 10.20 with Selberg and 9.80 with factorization. The improvement here uses ordinary Selberg.

## Proof or derivation

### 1. Bounded periodic coefficients inside the critical moment

Suppose f is smooth on an interval of integer length X, with kth derivative between lambda and A lambda after possible conjugation, k>=3 fixed, A fixed and A lambda<=1/4. Let b(n) be any m-periodic complex sequence of modulus <=1. Put H=floor((A lambda)^(-1/k)), 2s=k(k-1). On any subinterval I' the following estimate holds:

    |sum_(n in I') b(n) e(f(n))|
      << H + X^(1+eps) [m (X^(-1)+lambda+lambda^(-2/k) X^(-2))]^(1/(2s)), (2)

where e(z)=exp(2 pi i z), with constants depending on k,A,eps. We only need H<X, the other case being trivial. The key is to put the m possible coefficient sequences inside the moment. Splitting into short progressions before Taylor expansion would instead change the derivative by m^k.

Translate the full interval to [0,X]. Average translates by h=1,...,H as in Heath-Brown (11), discarding O(H) boundary terms to keep n+h in the full interval. For each n group the fractional parts of f^(j)(n)/j!, 1<=j<k, into half-open cells of side H^(-j). Index their left endpoints by a_j/H^j. Keep the residue c=n mod m as an additional coordinate. The weight in the translated sum is exactly b(c+h).

Replacing Taylor coefficients by these endpoints modulo integers leaves a phase whose derivative in h is O_k(1/H) throughout [0,H], by Taylor's theorem applied to f' and A lambda H^k<=1. Partial summation thus bounds the original sum by O_k(H) plus a constant times

    H^(-1) max_(1<=Y<=H) sum_(a,c) D(a,c) |S(a,c;Y)|,

where D counts starting points and S is the sum over 1<=h<=Y of b(c+h) e(sum_j a_j h^j/H^j). The maximum is outside the sum because the endpoint term and the integral of the partial sums divided by H have uniform coefficients in the upper bound.

We have sum D<=X and sum D² bounded by the number of derivative-neighbour pairs from Heath-Brown Lemma 1: equality of cells implies distance <=2H^(-j) in each coordinate. Dropping residue equality here is an upper bound. Lemma 3 therefore gives

    sum D² << (X + lambda X² + lambda^(-2/k)) log(2X).

For each c, finite orthogonality gives sum_a |S|^(2s) <<_k H^s J_(s,k-1)(H). In fact the power-sum differences must vanish modulo H^j. Their integer values are bounded by s H^j, hence there are O_k(1) possible vectors of multiples. For each such vector discard the bounded weights and use Cauchy on the two representation counts to bound it by the zero-difference count. The critical Vinogradov mean value theorem gives J << H^(s+eps). Hölder with exponents s/(s-1), 2s and 2s on D^(1-1/s), D^(1/s) and |S| proves (2) after summing over c and adjusting epsilon. This proof is independent of the subsequent reciprocal phases.

### 2. A split of the actual Selberg square

Take Q=P^(1-u), 2Q<=P, tau=10^(-9)<=u<=.30. Write D=P^(u+r), where r>0 is chosen by cell below. Use the smooth nonnegative majorant W of [0,1] from #72 §1, of compact support and integral W0 arbitrarily close to 1. For each prime q in (Q,2Q] sieve the odd integers l=N mod q with weight W(l/P). The odd squarefree indices i,j<=sqrt D have coefficients lambda_i, lambda_1=1. The main quadratic form is

    sum lambda_i lambda_j/[i,j] = sum_d phi(d) (sum_(d|i) lambda_i/i)^2

with brackets denoting lcm. Setting the inner sums to mu(d)/(phi(d)G), G=sum_(odd squarefree d<=sqrt D) 1/phi(d), and inverting gives cost 1/G, coefficients <=i/phi(i) in modulus and G~(log D)/4. The latter follows by removing zeta(1+w) from the Dirichlet series, with local correction 1/2 at two and 1 at zero at the other primes. Labels below the index cutoff cost at most O(sqrt D log N) in the log-weighted bound. Throughout D<Q.

Put X_q=P W0/(2q). For odd squarefree d<=D the signed count minus X_q/d is exactly

    R_d(q)=P/(2dq) sum_(h nonzero) (-1)^h W_hat(hP/(2dq)) e(h n inv_q(d)/q),

where n=N/2, inv denotes a modular inverse and W_hat uses e(-xy). This is Poisson on the odd multiples of d as in #72 §2. If the sum of the signed errors over q with log weights saves a fixed power against P, PNT gives, after W0 decreases to one,

    P^(-1) sum_(Q<q<=2Q prime) log q n(q)
        <= (2/(u+r)+o(1)) log(2)/L.                                   (3)

For the first 23 cells below, group by d=[i,j]=a and put s=1. Otherwise set s=i, g=(s,j), a=j/g. Then (s,a)=1 by squarefreeness and d=sa. The inner coefficient at fixed s,a is

    lambda_s sum_(g|s, ga<=sqrt D) lambda_(ga).

Extend coefficients by zero off their support. This identity groups exactly the terms in the square. Both s and a are <=sqrt D, and coefficients are divisor-bounded. They may depend on s. Without squarefreeness the claimed coprimality fails already at i=2,j=4 (or i=3,j=9 for odd indices).

### 3. The signed remainder

On dyads s comparable to S and a comparable to A put E=AS and truncate at J=16 E Q P^(xi-1) with xi=10^(-13) by rapid decay. Empty ranges are harmless. Remove the prefactor P/(2EQ). The remaining smooth weight and its q derivative are O(1) and O(1/Q) by Schwartz decay. Apply Cauchy in (q,s) to remove the prime weight. Enlarge the second square to all integers q in the dyad coprime to s, retaining (a,q)=1 inside. The first squared factor is at most QS P^o(1).

On expansion set a_i=g v_i, g=gcd(a_1,a_2),

    m=s g v_1 v_2,    l=h_1 v_2-h_2 v_1.

The phase on (q,m)=1 is e(n l inv_q(m)/q). When l=0 the number of tuples per s is O(AJ log(2A)), by summing over the maximum V of the coprime v_i, with O(V) pairs, O(A/V) choices of g and O(J/V) common multipliers. The resulting diagonal costs at most

    P^(xi/2+o(1)) sqrt(P Q S).

For s=1 use u>=tau. Otherwise S<=sqrt D and (u+r)/2<u-.00005 since u>=23/4000 and r<.0056.

When l is nonzero, reciprocity leaves the m-periodic bounded weight 1_((q,m)=1)e(-n l inv_m(q)/m) times e(n l/(m q)). Set t=1-u and F=n|l|/(mQ). Since |l|<=4JA/g and m>=SA²/g up to constants,

    N/(2QD²) <= F << P^(K-1+xi).

Here m<=D^c with c=2 for s=1 in the unsplit version and c=3/2 in the split version. In contrast to the progression method, apply (2) on the **whole** q dyad. The derivative parameter is comparable to F Q^(-k) with a fixed sign after conjugation. Use an integer-length enclosing interval with endpoints comparable to Q. Partial summation removes the smooth weights. The savings from the three terms in (2), before epsilon, are bounded below by

    [min(t, k t-fmax, 2 fmin/k) - c(u+r)] / [k(k-1)]                    (4)

if P^fmin<=F<=P^fmax. The H term saves at least fmin/k up to constant factors. The checks below guarantee the derivative is small enough for (2) and H<Q.

With q-sum bounded by Q P^(-G+eps), summing over O(S A² J²) tuples and taking Cauchy back costs

    << P^o(1) P/(EQ) sqrt((QS)(S A² J² Q P^(-G+eps)))
    << P^(1+r+xi+(-G+eps)/2+o(1)).

We use eps=10^(-12) and G>2r+10^(-9). This proves (3), including all divisor weights. Only a fixed finite set of derivative orders is required.

### 4. Explicit budgets

For 9.70<=K<=25 use the height bands [a,b] in the companion, with boundaries in hundredths given by

    970 971 973 975 980 985 990 995 1000 1005 1010 1015 1020 1030 1050
    1075 1100 1120 1150 1200 1250 1300 1400 1530 1600 1800 2000 2200 2500.

On u in ((j-1)/4000,j/4000], j=1,...,1200, put U=j/4000, t0=1-U, c=2 through j=23 and 3/2 thereafter. With e0=10^(-6), fmax=b-1+e0 and fbase=a-1-2U-e0 use a k between 8 and 45 and set

    w=k(k-1)+c,
    r=.4999 min((t0-cU-e0)/w, (k t0-fmax-cU-e0)/w,
                (2 fbase/k-cU-e0)/(w+4/k)),
    fmin=fbase-2r.

The script chooses a witness k numerically and verifies the inequalities rationally, at U in (4). All 33,600 cells pass with r in (0,.0056), fmin>8 and G-2r>1.58 times 10^(-7) in the tested selection. The assertion only needs 10^(-9).

Use the polynomial-strip estimate (1) at a=1-tau above P^(1-tau). This costs at most (1600/9)25² tau+o(1)<.0002. Its §3 gives o(P) for all higher powers with bases above P^.998. For smaller bases the ones in P/q^j+1 above sqrt P cost O_B(P^.998 L), the reciprocal tail converges for j>=2 with log weight, and through sqrt P use BT in reduced classes giving O(P/L). Nonreduced classes only allow the label equal to the base, at total cost O_B(L²) for bases dividing N.

For first powers through sqrt(P)/L^10 use BT up to L^10 then Akbary–Hambrook (1.3) with x=P, Q=sqrt(P)/L^10 and least-prime cutoff L^10. The latter maximal errors sum to o(P/L) by direct substitution. Weighted Mertens and PNT give cost .5+o(1) in units of P. From there to P^.70 use BT and partial summation, costing 2 log(.5/.30)+o(1). Summing (3) in dyads gives the integrals of 2/(u+r) over the cells. One can enlarge up to the next full dyad at a boundary or cover a partial dyad by BT there, at o(1) normalized cost since tau is fixed. Include the full first cell as an overcount. The final upper budget is

    .5002 + 2 log( (5/3) product_j (U+r_j)/(U-1/4000+r_j) ) + o(1).

The script rounds the product upwards after every step and bounds the exponential from below by its positive Taylor sum through order 110. The narrowest observed margin before reserving .005 is above .00692 on [9.70,9.71].

For 25<=K<=B take a=1-1/(100K²) in the polynomial strip. Use its smooth proof, uniform for a in this compact subset of [.998,1). BT through P^a after the small-prime range gives total budget at most

    .5 + 2 log(50 K²) + 16/9 + o_B(1).

At 25 this is below 24 and the derivative is 4/K<1 thereafter. This proves (1). The product log mass of all rows is (K+o_B(1))P by PNT and every row costs at most BL. Subtraction proves the witness claim.

## First unsupported estimate / gaps

Review requested for the joint Hölder step in (2), the squarefree lcm regrouping and the cells with u near zero. The proof is for fixed B. It uses no prior ceiling. Applying it at B=959, for instance, does not prove such a ceiling. The first remaining band below this cutoff has no contradiction from this calculation, and the critical height 5/3 is far outside the derivative margins. Constants in the mean value theorem are not evaluated.

## Quantitative gain (or quantified obstruction)

On the same compact range the proposed deterministic cutoff decreases by .50 relative to ordinary Selberg in #72 and .10 relative to its factorable variant. The key cost of the periodic weight is m^(1/(k(k-1))) instead of replacing Q by Q/m in the derivative scales. This does not resolve Lemma Ω, Wall II or Goldbach.

## Next action

Test whether one can reduce the periodic cost in (2) for reciprocal phases by estimating translated polynomial sums jointly over the residues. The companion tests exact lcm coefficients, reciprocity and finite derivative collisions. Lean covers scalar implications only.

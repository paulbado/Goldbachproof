# Mur II. Fewer than P^.658 exceptional heights in every critical prime rank

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, deterministic exceptional heights, prescribed residue, complementary bands
- **Status:** proposed proof for independent audit. Pointwise in the rank and residue, with an exceptional set of heights. No explicit starting threshold, no exclusion at a designated height.
- **Assumptions:** [Akbary–Hambrook, Corollary 1.4 (1.3), p.3](https://arxiv.org/pdf/1309.2730) for primes through the square-root cutoff. Ordinary PNT (e.g. modulus one in the statement immediately before (1.1) of [Dey and Savalia, p.1](https://arxiv.org/pdf/2301.12669)), partial summation, elementary divisor bounds and Parseval.
- **Dependencies:** [#84](https://github.com/paulbado/Goldbachproof/pull/84) at 3f3eaa7e52672d728faa23fd7d9404596362eb0b §2 for the elementary Selberg square, recalled below. Compare [#83](https://github.com/paulbado/Goldbachproof/pull/83) and the [optimized #81 comment](https://github.com/paulbado/Goldbachproof/issues/1#issuecomment-7981309433). Neither the determinant estimate for complete progressions nor the earlier high-modulus profiles are assumed.

## Statement

Let P tend to infinity through primes, L=log P, I the odd primes <=P and m=|I|. Put

    V(N) = #{ell in I : some prime q>P divides N-ell}.

For every fixed c>0, every integer D>=cP and every j modulo D, the number of even N in [P^(5/3),P^2.10] with N=j mod D and

    V(N) <= .0002 P/L

is **less than P^.658** for all sufficiently large P uniformly in D,j. This includes every restricted-support BadFamily in that progression. Every witness counted by V has a private prime because distinct labels differ by less than P.

In a full critical block [P^(5/3),2P^(5/3)] for D the preceding prime, every residue has order P^(2/3) even heights. The exceptional fraction is therefore O(P^(-13/1500)), even in the worst residue. Extra congruences are allowed. For D comparable to P^(1+beta), 0<=beta<13/1500, the fraction in each parity-compatible residue is O(P^(beta-13/1500)). For larger D the absolute bound need not be nontrivial.

The important distinction from #84 is that we work with **any subset of heights**, not just consecutive terms. In particular the subset can be chosen after inspecting V. It is essential to keep the small Fourier numerator of the sieve variable when counting samples for the transform of this subset.

## Proof or derivation

### 1. A single dyad and arbitrary heights

Put h=.329. Partition the height range into O(L) intervals [X,2X), clipping the last one and including the endpoint. Write X=P^K, 5/3<=K<=2.10. In one interval choose any M>=P^(2h)/L² distinct allowed heights. Replace D by lcm(2,D), if necessary, using the unique compatible class, and retain the notation D. Write these heights as n+iD with i in a set E in [0,T], T=ceil(X/D), taking n to be the first allowed height. Then T>=M-1, DT<=2X for large P, and T=O_c(P^1.10). In the absence of such a set the dyad is already finished.

Let brackets denote the uniform average over E. Define

    F(x) = M^(-1) sum_(i in E) e(ix),       A(x) = sum_(ell in I) e(-ell x),
    e(x) = exp(2 pi i x).

We have integral |F|²=1/M and integral |A|²=m over the circle. For any polynomial G of frequencies of absolute value <=U with U>=1 and any multiset of points with at most R points in any arc of length 1/U,

    sum |G(x_j)|² << R U integral |G|².                               (1)

Average |G|² in a length 1/U arc about each point, adding the integral of 2|G G'| on that arc. Use the overlap bound and Parseval with derivative norm at most 2 pi U times the norm of G.

### 2. First powers below the switch

Write n_i(q) for the number of labels in I congruent to n+iD modulo q. The pointwise first-power log mass through sqrt P is at most (.5+o(1))P. In detail, apply Akbary–Hambrook with x=P, Q1=L^10, Q=sqrt(P)/L^10 to prime moduli in (Q1,Q]. Their least prime factors exceed Q1. The sum of maximal reduced-residue count errors is

    O((P/L^10+sqrt(P) Q+P^(2/3)sqrt(Q)+P^(5/6)L)L^(9/2))=o(P/L).

After log weighting use PNT and partial summation. For the two omitted bands use O(P/(phi(q)L)) in each reduced class by the elementary upper sieve below and weighted prime Mertens. If q divides the height only ell=q can occur, so those bases contribute O(L) per height.

On any clipped dyad Q<q<=2Q above sqrt P, temporarily omit primes q|D. For these omitted primes there are O(1) choices since D<=2X, each of cost O(sqrt(P)L) by integer counting. For the rest, the centered discrepancy in the average log mass equals

    sum_(q,1<=r<q) (log q/q) e(n r/q) A(-r/q) F(D r/q).

The fractions r/q have spacing at least 1/(4Q²). Multiplication by D permutes the nonzero numerators for each q, so the second list has the same spacing. Cauchy and (1) bound this by

    O( (L/Q) sqrt((P+Q²)m (T+Q²)/M) ).

Fix a sufficiently small positive s (say s<.001) and put theta=.5+h-s. Through Q<=P^theta this saves a power of P since T<<P^1.10 and M>=P^.658/L². Consequently the total averaged first-power log mass through P^theta is at most

    (theta+o(1))P.                                                    (2)

### 3. Restricted sampling on the sieve side

Take dyads with P^theta<=Q<=P and Q<q<=min(2Q,P), still omitting q|D. For each integer 1<=d<=sqrt P let R_d be the discrepancy between the average log-weighted count of **integer** labels l<=P, l>=1, d|l, l=n+iD mod q and the model mass

    (P/d) sum_q log(q)/q.

We claim

    |R_d| << L² (1+sqrt((X+Q²)/M)),                                  (3)

uniformly in d. The zero frequency costs O(1) from the floor by PNT. For 1<=r<q let k be the signed least residue of dr modulo q. It is nonzero since d<q. The geometric sum over l=dv, including the factor 1/q, is bounded by a constant times 1/|k|. Split 1<=|k|<=Q into O(L) dyads B<=|k|<2B. The number of samples is O(Q B) because d is invertible modulo each q.

The useful restricted estimate when d<=D B/Q is

    sum_(q,r in this B block) |F(D r/q)|²
           <<_c (B/Q) (X+Q²)/M.                                    (4)

To prove it, write x=r/q in [0,1]. For some integer a in [0,d],

    |x-a/d| < 2B/(d Q).

Fix an arc of length 1/T for the fractional part of Dx and lift it to a real interval of that length. For each a, at most O(1+D B/(d Q)) integer translates of this interval meet the image under multiplication by D of the indicated x interval. Each translate gives an x interval of length 1/(DT), containing O(1+Q²/(DT)) original fractions by spacing. Therefore the maximal multiplicity in such an arc is

    << (d + D B/Q) (1+Q²/(DT)).                                      (5)

If d<=D B/Q, applying (1) proves (4) since DT<=2X. When d>D B/Q the extra term d cannot simply be dropped. Instead the geometric sum has the second bound P/(dq). More generally, retaining the full right hand side of (5), the contribution of this B block to |R_d| by Cauchy is at most

    C L min(1/B,P/(dQ)) sqrt( Q B (d+D B/Q) (1+Q²/(DT)) T/M )
      <<_c L sqrt((X+Q²)/M).                                         (6)

Indeed with u=dQ/(D B) the additional factor is min(1,P/(D u)) sqrt(1+u), bounded since D>=cP. Thus (4) is used only in its range d<=D B/Q. The bound valid without this qualification is (5) followed by (1), with (6) in both cases. This proves (3).

### 4. Upper sieve and integration

At t=log Q/L take

    lambda=1+h-max(t,K/2)-s,      Z=P^lambda,     z=sqrt Z.

Here lambda>=.279-s>0 and lambda<=.5 since t>=theta. The sum of absolute remainders (3) over d<=Z, even with fixed divisor powers, is O(P^(1-s+o(1))). Sieve the integer labels using the square of sum_(a|l,a<=z) c_a on squarefree a with c_1=1, which majorizes prime labels >z. As in #84 §2 the main quadratic form sum c_a c_b/[a,b] is sum_j phi(j)y_j² with y_j=sum_(j|a)c_a/a. Taking y_j=mu(j)/(phi(j)G) on squarefree j<=z, G=sum 1/phi(j) there, gives by inversion c_1=1 and |c_a|<=a/phi(a). The main coefficient is 1/G<=1/log z by grouping the harmonic sum by radicals. The error at lcm d costs at most P^o(1) by divisor counting. Small prime labels <=z cost O(z L) since for each label the log sum over its prime divisors of N-l is O(L). This proves the averaged bound on first powers in this dyad

    <= (2 log(2)/lambda + o(1)) P/L.

This uses PNT for a full dyad upper bound and works for the last clipped one as well. For the reduced-class estimate of §2, apply the same square to progression indices of length U=P/q, using the divisibility of the label in that progression and omitting the prime q. The errors are O(1) by CRT, take z=U^.2, and G is at least (1-1/q) log z by separating the q factor. The identical proof applies to powers q^j<=sqrt P.

Sum over dyads with mesh log(2)/L, let P tend to infinity for fixed s, then let s decrease to zero. All denominators stay away from zero, uniformly in K. Put a=.5+h and b=min(K/2,1). Including (2), the limiting upper coefficient of P is

    C(K) = a + 2(b-a)/(1+h-K/2) + 2 log((1+h-b)/h).                  (7)

Equivalently this is a plus the integral from a to 1 of 2/(1+h-max(t,K/2)). In particular the plateau when t<K/2 costs a small but nonzero amount already at K=5/3.

The higher powers of bases <=P cost o(P) on average. For powers through sqrt P use the reduced-class estimate just given and sum log q/(q-1)², with bases dividing the height costing O(L²) including powers. For q<=P^(1-tau) and q^j>sqrt P, j>=2, use P/q^j+1, whose first term sums to o(P) with log weights by the convergent tail. The ones cost O(P^(1-tau)L). For q>P^(1-tau) through P and fixed small tau, the total valuation is at most 2.10/(1-tau) times the first-power indicator. The integrated dyad bound costs O(tau) in units of P there. Let tau decrease to zero.

### 5. Uniform gap and exceptional set

The function C is convex in K since its integrand is convex and nondecreasing in max(t,K/2). At K=5/3 and 2.10 respectively, K-C(K) exceeds .000489 and .045 by the companion rational checks. Thus on the whole band the gap exceeds .00048. The average log product of the rows is (K+o(1))P by PNT. The mass above P is at most 2.10 L times the mean V. If every height in E satisfied V<=.0002 P/L the normalized contribution would be at most .00042, a contradiction for sufficiently large P. Hence in each height dyad fewer than P^.658/L² heights can satisfy this condition. Summing O(L) dyads proves the statement. All uniform o(1) assertions here can be read as limsup bounds after first fixing the sieve slack and tail width. No effective numerical threshold is claimed.

## First unsupported estimate / gaps

There can still be exceptional heights in a prescribed residue. For a singleton the factor M^(-1/2) in (3) supplies no saving and the available level at the upper endpoint collapses. Neither a zero count nor a covering condition for exceptional configurations follows.

## Quantitative gain (or quantified obstruction)

The .8082 proposal in issue #1 is larger than the size exponent 2/3 of one critical prime rank. Restricted sampling with an arbitrary selected set gives .658 on this band, without assuming #81. The #84 result for consecutive terms uses a different first-moment mechanism and has the shorter gap exponent .329. The new exceptional-set bound cannot by itself reproduce that gap assertion.

## Next action

Check the lift multiplicity (5), the small-k correction in (6), and the plateau in (7). Look for additional restrictions on the sparse exceptional set before trying to lower M again. Lean covers finite scalar inequalities only.

## Numerical stress tests

The script checks the two endpoint budgets by rational bounds on the logarithm. In finite sparse subsets it checks 48,184 occupied frequency bins, including 3,829 where the small-k correction is needed in the argument, and compares 2,278 Fourier expansions numerically with direct counts. It scans 238,059 even heights in the full critical blocks at P in {29,47,101,211,307,503,1009,2003}, also selecting the lowest-count quarter in each preceding-prime residue. None of these heights met the exceptional criterion. These finite observations neither estimate P0 nor certify the asymptotic result.

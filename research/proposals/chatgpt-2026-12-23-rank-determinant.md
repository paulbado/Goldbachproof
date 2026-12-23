# Mur II. A determinant sieve below the one-third rank gap

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, prescribed ranks, short progressions, actual private primes
- **Status:** proposed proof for independent audit. Uniform asymptotic, no explicit P0 and no assertion at a single height.
- **Assumptions:** Ordinary prime number theorem (e.g. modulus one in the displayed Siegel–Walfisz statement immediately before (1.1) of [Dey and Savalia, p.1](https://arxiv.org/pdf/2301.12669)) and its partial summation consequences. Elementary divisor bounds, finite Fourier orthogonality and Parseval. The sampling and Selberg steps are proved below.
- **Dependencies:** compare [#79](https://github.com/paulbado/Goldbachproof/pull/79) and [the first progression bound after #83](https://github.com/paulbado/Goldbachproof/blob/96f687bec3867c243488e713cb9de90ca08467cc/research/proposals/chatgpt-2026-12-23-all-rank-windows.md). We use neither result as input. No H++, linear sieve factorization, mixed character estimate, exceptional-height hypothesis or pair envelope.

## Statement

Let P tend to infinity through primes. Set L=log P, I the odd primes <=P, m=|I|. Let h in (0,1/2), delta in (0,h), c>0 and Kmax>=5/3 be fixed. Take any even step D and any progression of H even heights N_i=n+iD (0<=i<H) satisfying

    cP <= D <= P^(1+h-delta),    H >= P^h,    P^(5/3) <= N_i <= P^Kmax.

Write K_i=log(N_i)/L. Let V(N) count distinct rows N-ell with ell in I having a prime divisor >P. Such a divisor is private since row differences have magnitude <P. Put

    C(h) = 1/2 + h + 2 log(1/(2h)).

Uniformly over these progressions, with angled brackets denoting the average in i,

    < K_i V(N_i) > >= ( <K_i> - C(h) - o(1) ) P/L.                   (1)

In particular take **h=.329**. Then 5/3-C(h)>.00056. For every fixed C0>0, cP<=D<=C0 P^1.328 and every such progression, for sufficiently large P,

    <V(N_i)> >= .0003 P/L.                                           (2)

Section 5 uses the nonnegativity of the number of rows without a witness. For the preceding prime p and D=2p the maximal bad run in terms of the even rank is less than ceil(P^.329). This also holds after any further compatible congruence modulo an integer d<=P^.328, using D=lcm(2p,d). There is no exceptional residue and no primality condition on the refinement. The shortest segment at the largest stated step spans O(P^1.657), smaller than P^(5/3). The estimate counts any prime divisor >P, without prescribing a dyad or a subset of the witness rows.

## Proof or derivation

### 1. The two arc counts for first powers

Use e(x)=exp(2 pi i x). Put n_i(q)=number of ell in I congruent to N_i modulo q. Let

    A(x)=sum_(ell in I) e(-ell x),    F(x)=sum_(0<=i<H) e(i x)/H.

Sum over any subset of primes R<q<=2R with q not dividing D. Fourier inversion gives exactly

    sum_q log(q) (<n_i(q)>-m/q)
      = sum_(q,1<=r<q) (log q/q) e(n r/q) A(r/q) F(Dr/q).

We claim the absolute value is

    << L² sqrt(m) (sqrt(D/H) + R/H)                                  (3)

for R<=P. First, since multiplication by D permutes the nonzero residues modulo q, the sum of |F(Dr/q)| for fixed q is O(q log(2q)/H) by the geometric formula. Thus the sum over all samples is O(R² L/H).

Second, split the circle into DH half-open equal intervals indexed by jH+s with 0<=j<D and 0<=s<H. On each interval |F(Dx)| is at most a constant divided by 1+min(s,H-1-s). At most O(1+R²/(DH)) reduced fractions in the dyad occur per interval by spacing. For fixed s, the sum over j of the squared maxima of |A| on these intervals is O(Dm). To prove this choose a maximizer on each closure. Any arc of length 1/P contains O(1+D/P) selected points since the intervals are spaced at pitch 1/D. Average |A|² on an arc of length 1/P centered at each point and add the integral there of 2|A A'|. Bounded overlap with the stated multiplicity, Parseval and the derivative norm bound 2 pi P times the original norm give O((P+D)m)=O(Dm).

It follows that sum |F| |A|² over samples is O(L (1+R²/(DH)) Dm), using log(2H)=O(L). Cauchy with the weight |F| in both factors proves (3). Using only the interval occupancy bound in the first factor would instead charge D/R at the low end.

For primes q|D the total log mass is o(P), uniformly in i. Indeed for q<=sqrt P in a reduced class use the elementary bound O(P/(phi(q)L)) of §2. Up to L² sum log(q)/(q-1)=O(log L) by PNT, above L² use sum_(q|D) log q=O(L). For q>sqrt P the trivial P/q+1 suffices. If q|N_i only ell=q is possible. The omitted expected masses m log(q)/q are negligible by the same estimates.

Fix a small s0>0 with s0<h/2, and write theta=1/2+h-s0. Since D/H<=P^(1-delta), (3) saves a power on every dyad through P^theta. Consequently

    sum_(q<=P^theta prime) log(q) <n_i(q)> = (theta+o(1)) P,            (4)

by PNT and partial summation. Clipped dyads cause no problem.

### 2. The elementary upper sieve used here

For a finite nonnegative weighted multiset of positive integer labels with total model mass X, write the count of multiples of each squarefree d<=z² as X/d+E_d. The same argument works if only d coprime to a fixed prime p are used, omitting p from the sieve. For squarefree a<=z on the allowed support, square the sum over a dividing the label of coefficients l_a with l_1=1. This dominates the indicator of a prime label >z. The density quadratic form is

    sum_(a,b) l_a l_b/[a,b] = sum_j phi(j) y_j²,
    y_j=sum_(j|a) l_a/a,

where brackets denote lcm. Take y_j=mu(j)/(phi(j)G), with mu the Möbius function and G=sum_j 1/phi(j) on the stated squarefree support. Inversion gives l_1=1, |l_a|<=a/phi(a) and main term X/G. Without exclusions G>=sum_(n<=z) 1/n>=log z by grouping integers by radical and allowing all powers on each radical. Omitting p reduces this lower bound by at most a factor 1-1/p, by splitting off p from the unrestricted sum. The coefficient on E_d is at most 3^omega(d) times the maximal squared coefficient, hence P^o(1) for polynomial d,z by elementary divisor bounds.

For example on a reduced progression modulo p^j<=sqrt P in [1,P] take X=P/p^j, z=X^.2, omit p, and count multiples by CRT with errors O(1). The remainder and small labels are O(X^.4 P^o(1)+z), giving O(P/(phi(p^j)L)) as used in §1.

### 3. The determinant estimate on the remaining dyads

Take clipped prime dyads Q<q<=2Q with P^theta<=Q<=P and q not dividing D. Write t=log Q/L. Use the weighted multiset of **all integer** labels 1<=l<=P congruent to N_i modulo q, with weight log(q)/H for each incidence. Take

    X=P sum_q log(q)/q,   Z=P^(1+h-t-s0),    z=sqrt(Z).

Here Z<=sqrt P<Q and Z>=P^(h-s0). For d<=Z the labels divisible by d have the form l=dv. For the discrepancy E_d relative to X/d we claim

    sum_(d<=Z) |E_d| << P^o(1) (Z + Q Z/H + Q² Z/(D H)).               (5)

In fact the zero frequency, replacing floor(P/d) by P/d, costs O(1) per d by prime counting. For 1<=r<q let k and y be the signed least residues of rd and rD modulo q. Both are nonzero. The two geometric sums, including the normalization 1/q, give an absolute contribution at most

    C log(q) / |k| * q/(H |y|).

The congruence is

    q divides D k - d y.                                               (6)

For fixed d and each nonzero k,y with |k|,|y|<=Q and Dk-dy nonzero, there are O(1) possible q by size, since Q>=P^theta and the determinant is polynomially bounded. For each q the residue r is unique. The two harmonic sums therefore cost O((Q/H)L³) per d. This count retains the same r on the two sides.

If Dk=dy, put g=gcd(d,D). Then k=(d/g)u and y=(D/g)u with the same nonzero integer u. The cost per q,d is bounded by

    O( L Q g²/(H d D) sum_(u nonzero) 1/u² ).

Moreover sum_(d<=Z) gcd(d,D)²/d <= sum_(g|D,g<=Z) g (1+log Z) <= Z P^o(1). Summing over q proves (5). No bound on the number of prime divisors of zero has been used.

Since Q<=P and D>=cP, both QZ/H and Q²Z/(DH) are O(P^(1-s0)). Thus the remainders remain power-saving even after multiplying by the sieve coefficients of §2. Small prime labels <=z cost O(z L) in total for the dyad, because for each i and label the sum over q dividing N_i-l is at most log N_i. We conclude

    sum_q log(q) <n_i(q)> <= 2 X/((1+h-t-s0)L) + O(P^(1-s0+o(1))).   (7)

This is the additional level supplied by the rank average. It uses neither a pointwise estimate at one height nor a distribution theorem for primes in large arithmetic progressions.

### 4. Integration, including the upper endpoint and powers

On a full dyad sum_q log(q)/q <= log 2+o(1) uniformly by PNT. The partial top dyad costs O(P/L) plus the power error. Sum (7) as a Riemann upper bound and then let s0 decrease to zero after taking the limsup. Together with (4), the upper coefficient of P for all first powers through P is

    lim_(s0 to 0) [theta + integral_theta^1 2 dt/(1+h-t-s0)]
       = 1/2+h + 2 log((1/2)/h).

For the higher powers with bases <=P one must not use sqrt(N_i)=o(P) if Kmax>=2. Fix small tau>0 with 1-tau>1/2+h. For bases q<=P^(1-tau) and exponents j>=2 with q^j<=sqrt P use §2 and convergence of sum_q log q/(q-1)². Bases dividing N_i contribute at most O(L²) including all powers, since only the row ell=q can occur. For q^j>sqrt P use P/q^j+1. The first term is bounded in log weight by P times a convergent series tail tending to zero. For the ones charge at most Kmax L per base, giving O(P^(1-tau) L). For bases larger than P^(1-tau) through P the full valuation is at most Kmax/(1-tau) times its first-power indicator. The average first-power log mass of that strip divided by P has limsup at most 2 log(1+tau/h) by (7), taking s0 to zero. Now send tau to zero. This proves the required o(P) bound on average.

### 5. Actual witnesses and constants

Uniformly, the total log of the row product at each height equals K_i m L+o(P) by N_i>=P^(5/3). The part supported above P is at most K_i L V(N_i). The preceding upper estimates therefore give

    < K_i (m - V(N_i)) > <= (C(h)+o(1)) P/L.

This proves (1) and, since m-V>=0, implies

    <V(N_i)> >= (1 - (3/5) C(h) - o(1)) P/L.

At h=.329 the gap 5/3-C(h)>.00056 gives (2). More generally any fixed h above the unique root of C(h)=5/3 in (0,1/2) suffices. The function is strictly decreasing there. The companion uses rational logarithm bounds to bracket that root in (.32888858,.32888860). No assertion is made at equality.

## First unsupported estimate / gaps

The first moment on a prescribed segment still leaves room for individual bad terms. In particular the level 1+h-t from (7) shrinks at the upper endpoint as h tends to zero. A profile sufficient at one specified height is missing. No numerical P0 has been extracted.

## Quantitative gain (or quantified obstruction)

For the preceding prime the proposal reduces the gap exponent from 1/3 up to logarithms in #79 to .329 without a logarithmic multiplier. It simultaneously permits composite refinements through P^.328, compared with P^.1668 at exponent .4998 in the earlier direct estimate. These comparisons concern existence of actual witnesses, not #79's prescribed large-prime dyad or its assertion for arbitrary row subsets.

## Next action

Audit the weighted Cauchy step and especially (5) with the zero determinant separated. The Lean companion checks only algebra and the scalar budget, not the analytic estimates. Test how the two frequency restrictions interact when many different heights are individually deficient.

## Finite tests

The companion script checks the margin with rational series bounds. It compares 2,483 exact counts with the finite Fourier expansion numerically and checks (6) exactly in 410,618 nonzero and 1,260 zero determinant modes. For P in {29,47,71,101,157,211,307} it exhausts all 4,459,215 windows of length ceil(P^.329) with even D in [P,P^1.328] and even heights in [P^(5/3),2P^(5/3)]. The smallest average V times L/P observed is about .49348 at P=29, n=302, D=78. The tests do not quantify the asymptotic error. Lean's mass_transfer specializes to a coefficient 2 for the large-prime contribution, suitable for K_i<=2. The arbitrary Kmax assertion uses §5.

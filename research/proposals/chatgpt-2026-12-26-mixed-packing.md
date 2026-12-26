# Mur II. A certified mixed fourth-moment bound on the number of deficient grid anchors

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, fixed heights and collective deficits
- **Status:** proposal with self-checked moment derivation and exact rational polynomial certificates. No closure of Wall II.
- **Assumptions:** PNT, Mertens, elementary divisor estimates, Akbary–Hambrook [Corollary 1.4, (1.3), arXiv:1309.2730](https://arxiv.org/pdf/1309.2730#page=3). The switched sieve is inherited from #77 and grid extraction from #103.
- **Dependencies:** [#103 packing §§1–3,5](https://github.com/paulbado/Goldbachproof/blob/2dd5034d4d90361faab10eda7dc6d44ebf17d7bd/research/proposals/chatgpt-2026-12-26-packing.md), [#77 §1 (1)](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md), and the comparison with the control in [#103 supplement](https://github.com/paulbado/Goldbachproof/blob/a1701bd3f3077eb4713905a8278a4d1fbb60c922/research/proposals/chatgpt-2026-12-26-grid-control.md). No API estimate.

## Statement

Let P tend to infinity through primes, L=log P, N even, K=log N/L in [5/3,7/4]. Let V count labels l (odd primes <=P) for which N-l has a prime divisor above P. Let A count distinct deficient labels belonging to at least one grid as in #103 (1), but with both axes bounded by P^.99999 instead of P^.9998. Keep every other condition in that grid assertion: the two dimensions, the lower bound on the axis factors (N-P)/P^.99999, a prime factor above P^.099 on each axis, no shared prime above P^.099 between different axis entries, all labels distinct and all rows deficient.

The following uniform pointwise inequalities are proposed.

| height exponent interval | lower bound for (V+A)L/P | lower bound for AL/P if VL/P<=.005 |
|---|---:|---:|
| [5/3,1.69] | .1149 | .1099 |
| [1.69,1.71] | .0766 | .0716 |
| [1.71,1.73] | .0441 | .0391 |
| [1.73,1.75] | .0196 | .0146 |

Inequalities are strict for sufficiently large P. This improves the previous uniform .006 anchor bound near the critical height, by more than eighteen times on [5/3,1.69]. It also raises the sufficient witness-scarcity threshold for having grids. No assertion is made that the grids are impossible.

## Proof or derivation

### 1. Mixed log moments at the allowed modulus level

Use the normalized sum (L/P) sum over all labels. For a row set x=S_v with v=.1248, and y=S_g-S_v with g=.2495, where S_t is the sum of log_P q over distinct prime factors L^12<q<=P^t. Thus x,y>=0 and x+y<=log_P(N-l)<K.

For the nine monomials x^i y^j with exponents

    (0,0),(0,1),(0,2),(1,0),(1,1),(2,0),(2,1),(3,0),(4,0)

we have iv+jg<.5. In expansion of each monomial the distinct prime factors give a squarefree modulus d<=P^(iv+jg). Collect coefficients at each d, including repeated indices before taking distinct prime factors. Their total per modulus is bounded by an absolute constant, because the degree is at most four and each log weight is at most one. The least prime factor exceeds L^12. By (1.3), with Q=P^(.5-c0) and Q1=L^12, the summed maximal error times L/P tends to zero for any fixed c0>0. All nonreduced moduli correspond to labels dividing N, whose entire monomial mass is o(1); equivalently the squarefree expansion on each such row is bounded by the original log polynomial. In the model main term omit the primes dividing N at cost o(1) since their number is O(L) and every prime under consideration exceeds L^12.

In this way the main terms may be calculated using independent Bernoulli indicators with expectations 1/(q-1). This is a finite algebraic device for the evaluated moments, not an independence assumption on actual rows. For either log interval (a,b] the cumulant of fixed order k tends to (b^k-a^k)/k by partial summation of Mertens; all terms with at least two factors 1/(q-1) sum to o(1). For a=0 the actual lower cutoff is L^12, which contributes o(1) to the weighted integral. Equivalently this follows by partitioning the positions in the moment expansion by equal primes. The moments M_k(a,b) obey the recurrence

    M_0=1,
    M_k=sum_(r=1..k) binom(k-1,r-1) (b^r-a^r)/r * M_(k-r).

The two prime sets are disjoint, so the normalized monomial sum is M_i(0,v) M_j(v,g)+o(1), uniformly in N. For example E x² y = 1.5 v²(g-v), with all contributing moduli below P^.4991, even though a full fourth moment of S_g would be inaccessible.

### 2. Polynomial lower bounds

For each upper height exponent B from the table put h=.99999 and c=B-3h/2. Take a polynomial F(x,y) in the ordered monomials of §1. Its coefficients, **before subtracting .0008 from the constant coefficient**, are those in the adjacent certificate. They are fixed rationals with at most five decimal places. The certificate proves, on the entire triangle 0<=x,y, x+y<=B,

    F(x,y) <= 0   if x+y<=c,
    F(x,y) <= 1   if x+y>=c.

These are exact inequalities. Write x=st, y=s(1-t) with t in [0,1] and s in either [0,c] or [c,B]. After an affine change of s to [0,1] the resulting polynomial has degree at most four in each variable. Its coefficients in the tensor product Bernstein basis are computed by the identity

    u^i = sum_(k=i..4) binom(k,i)/binom(4,i) * binom(4,k) u^k(1-u)^(4-k)

in each coordinate. Since these basis functions are nonnegative and sum to one, nonpositive coefficients certify the upper bound after subtracting the desired constant. Whenever this fails the rational mid-point de Casteljau algorithm subdivides the rectangle in alternating coordinates. It terminates on the four pairs of rectangles with respectively 58, 56, 74 and 71 terminal boxes. This avoids relying on the numerical search that suggested the coefficients.

The normalized sum of F is evaluated from §1. The exact rational lower bounds are .1168, .0786, .0463, .0220 for the four B. Hence **at every such height** more than the corresponding fraction, up to o(1), of all labels have S_g>c.

### 3. From the moment to actual deficient anchors

For K<=B, we have K+g<2h and g<h/2. If the row has no prime above P^h, then S_g>c ensures the packing criterion of #103 §1: its total log size above g is at most K-S_g<3h/2. Thus it has a split with both ends <=P^h. Delete all witnesses and all rows with a prime in (P^h,P]. The latter cost at most T=8/h(1/(1+h-B)-1/(2-B))+o(1), exactly #103 (2). That expression increases with B and its four values are below .000833, .000952, .001098 and .001281.

Remove rows permitting an entirely P^.099-smooth side of size at least (N-P)/P^h. The fifth factorial moment proof in #103 §3 is unchanged: since 5/3-h>.666, their normalized count is below .000541+o(1). Remove repeated primes above P^.099 and any remaining row having a private power, costing o(1) as in that proof. All the remaining rows have splits eligible for #103 §5.

If at least .0005 P/L of these labels belonged to no grid, apply #103 §5 to the subset of unused rows, obtaining a grid and a contradiction. The argument is unchanged because h<1 is fixed and both interval lengths are polynomial in P; the threshold may be larger than in #103. More precisely, letting E be the rational moment lower bound, we obtain

    (V+A)L/P >= E-T-.000541-.0005-o(1).

The adjacent script checks these rational comparisons and provides strict slack at each tabulated boundary. No averaging in N is used.

## First unsupported estimate / gaps

The grid upper bound conditioned on scarcity of witnesses remains missing. As explained by the control in the #103 supplement, a simple prohibition of grids at arbitrary heights is untenable. The present certificate strengthens the necessary condition but does not prove any pointwise upper bound on these larger anchor populations, conditional or unconditional. It gives no explicit numerical threshold in P. The previous Lean proof of packing does not formalize these new analytic moments or the Bernstein certificate.

## Quantitative gain (or quantified obstruction)

The upper band now gives .0146 rather than .006 normalized anchors under the same .005 witness hypothesis; the critical interval through 1.69 gives .1099. The fourth mixed moment is possible because its largest used squarefree modulus is below sqrt(P); it does not require a fourth moment of all the primes up to P^.2495. All arithmetic comparisons in the certificate use fractions. A separate 100,000-point random test found no scalar violation, but the rational Bernstein proof is the certificate.

## Next action

Seek an upper estimate for grids with an anchor satisfying S_g>c, preferably retaining the mark consisting of the small primes. Any comparison with a density model must account for the multiplicities of split choices and the common height. In the critical band an upper bound below .1099 with witness scarcity would contradict the new lower bound.

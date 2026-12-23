# Mur II. A sub-square-root gap in consecutive even heights and a bound for every step

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, deterministic gaps, small rank steps, large residues
- **Status:** proposed proof for independent audit. No isolated-height exclusion, numerical P0 or solution of Goldbach.
- **Assumptions:** ordinary PNT and partial summation, elementary divisor bounds, Parseval, smooth Fourier inversion and finite differences. We derive the required form of the classical Vaughan prime sum estimate in §2.
- **Dependencies:** [#84](https://github.com/paulbado/Goldbachproof/blob/3f3eaa7e52672d728faa23fd7d9404596362eb0b/research/proposals/chatgpt-2026-12-23-rank-determinant.md) §§1–3 for the determinant idea, sampling and elementary Selberg square. [#77](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md) §1 for the elementary switched two-form bound at the upper edge. No sparse-height or high-level prime distribution assumption. Companion of #91, independent of its energy bound.

## Statement

Fix 0<epsilon<1/3. Let P tend to infinity through primes, L=log P and I the odd prime labels <=P. Set

    V(N)=#{l in I : N-l has a prime factor strictly above P}.

For an arbitrary progression of H even integers N_i=n+iD, i=0,...,H-1, D a positive even integer, in [P^(5/3),P^(2-epsilon)], take a line in the table with P^b<=D<=P^B and H>=ceil(P^h). For all sufficiently large P, uniformly over the progressions, we propose

    average_i V(N_i) >= c P/L.                                           (1)

| b | B | h | a (internal cutoff) | c |
|---|---|---|---|---|
| 0 | .100 | .492 | .692 | .0014 |
| 0 | .200 | .521 | .660 | .0011 |
| 0 | 1.530 | .531 | .648 | .0009 |
| .500 | 1.466 | .467 | .717 | .0012 |
| .600 | 1.440 | .441 | .741 | .0009 |
| .750 | 1.400 | .401 | .776 | .0018 |
| .900 | 1.358 | .359 | .809 | .0026 |
| 1 | 1.328 | .329 | .829 | .0003 |

Thus (1) includes D=2 and H=ceil(P^.492). The third line actually applies to **every** possible step in its height band for large P, since (H-1)D<=P^(2-epsilon) gives D<=2P^(1.469-epsilon). For any line, a fraction at least c/4 of the terms have V>=c P/(2L), since V<2P/L eventually. A factor above P is private as two labels differ by less than P.

The last line is for comparison with #84. Extending its determinant argument naively to small D incurs Q²Z/(DH) in the discrepancy, which loses the desired level already at D=P^.9. We remove this term on compact prime bands by restricting the gcd in the Selberg square and smoothing the label. A different low-frequency argument is needed to get below .5 at D=2.

## Proof or derivation

### 1. Initial setup

Split into progressions with length between ceil(P^h) and twice this number by distributing any remainder. Retain the notation H. Write e(x)=exp(2 pi i x), G(x)=sum_(l in I) e(-l x), M=#I and K_i=log N_i/L. We estimate the mean, over i, of the sum over l in I of the logs of the prime bases <=P dividing N_i-l, initially without multiplicities.

Omit q|D. Their first-power contribution is o(P) uniformly. In reduced classes for q<=sqrt P use the bound O(P/(phi(q)L)) from #84 §2, obtained by the Selberg square on the index progression with cutoff (P/q)^.2 and q omitted. The log-weighted reciprocal sum over q|D is O(log L) by splitting at L² and using log D=O(L). Nonreduced classes allow only l=q. For q>sqrt P use P/q+1 and the divisor count. Their omitted main terms are likewise negligible.

For any clipped prime dyad Q<q<=2Q with q not dividing D, the exact difference from the first-power model M sum_q log(q)/q is

    sum_(q,1<=r<q) (log q/q) e(nr/q) G(r/q) F_H(Dr/q),                  (2)

where F_H(x)=sum_(0<=i<H) e(ix)/H. With a smooth nonnegative weight W(i/H) summed over all integers i instead, replace F_H by the corresponding transform and multiply the model by its value at zero. We use this smooth option only to upper bound the original first-power count. Take W supported on a fixed compact interval, >=1 on [0,1], with integral arbitrarily close to 1. The extended terms are counts in residue classes and are nonnegative regardless of the extended heights.

Fix a small slack s>0 and put theta=a-s. The weight model up to P^theta costs (theta+o(1))P by PNT after shrinking any smooth enlargement. We justify an upper bound of this size for the mean.

### 2. Small steps via a prime sum on the actual sampled arcs

For the first two lines use their given B. For the third use B=.234 here if D<=P^.234. The choices satisfy

    h>=.492,     a<=h+1/5,    2a<=1+h-B.

Use smooth W in (2). Its transform is O_A((1+H||x||)^(-A)) for every fixed A by summation by parts with finite differences. Thus for xi=s/10 we need only the signed residues y of Dr modulo q with

    1<=|y|<=q P^xi/H.

There are no such residues for q<H P^(-xi). Each y determines one r. For these samples take T=ceil(3Dq/|y|). Dirichlet approximation (pigeonhole) gives a reduced fraction b'/j with 1<=j<=T and |r/q-b'/j|<=1/(jT). Writing Dr=mq+y, it cannot equal m/D since their distance from r/q would be |y|/(Dq)>1/T. Therefore

    1 <= |m j-D b'| <= j |y|/q+D/T,
    q/(2|y|) <= j <= 4Dq/|y|.

Here D/T<=|y|/(3q). In particular j>=H/(2P^xi) and j<=8P^(B+a), with B+a<1 in the indicated cases. Keeping |y| in the upper bound is important.

We use the estimate, for |x-b'/j|<=1/j² and coprime numerator and denominator,

    |G(x)| << P^o(1) (P/sqrt(j) + P^.8 + sqrt(P j)).                    (3)

Here are details to check the range and constants in the exponents. The points kx with k in an interval of length <=j/2 have spacing >=1/(2j) by comparison with k b'/j. For 1<=k<=j/2 they also have that separation from zero. Take the Möbius and von Mangoldt functions truncated at U=P^.4, denoted by mu_0 and Lambda_0. Stars are Dirichlet convolution and 1 is the constant function. The exact identity is

    Lambda = Lambda_0 + mu_0 * log - mu_0 * 1 * Lambda_0
             + (mu-mu_0) * 1 * (Lambda-Lambda_0).

The first term is trivial. The next two reduce by partial summation and divisor counting to sums over k<=U² of min(P/k,1/||kx||), up to subpower losses, taking 1/0 as infinity. Up to j/2 these cost O(j log(2j)). On dyads k comparable to R>=j/4 split into intervals of length <=j/2. Each costs O(P/R+j log(2j)) by spacing, hence the total is bounded up to logs by P/j+U²+j.

In the last term group the first two factors together. Both variables are >U. On dyads of lengths R,S with RS<=P the coefficients are divisor bounded and R,S<=P^.6. Cauchy on the first variable, expansion of the inner square and the geometric sum on the common index interval give a squared bound up to subpower factors of

    R S [R + sum_(1<=l<=2S) min(R,1/||lx||)]
       << P^o(1) P (R + S + P/j + j).

This uses the same spacing in blocks of size j/2. The product cutoff only intersects intervals. These bounds hold uniformly for any upper limit <=P. Removing proper prime powers costs O(sqrt(P)L²), and partial summation removes the log weights. This proves (3) for the required j, which tend uniformly to infinity.

The first term of (3) is absorbed in P^.8 for small s. Summing the other two over y, using sum_(k<=Y) k^(-1/2)<=2 sqrt(Y), the per-dyad cost in (2) is at most

    P^o(1) [P^.8 Q P^xi/H + sqrt(P D) Q P^(xi/2)/sqrt(H)].

The exponents are at most 1-s+xi and 1-s+xi/2 respectively. This proves the required power saving with no lower restriction on D.

### 3. Remaining steps

For the third line with D>=P^.234 use b=.234 here. For subsequent lines use the given b. Each satisfies

    a<=h+min(b,1)/2,    B<1+h.

Use sharp F_H. As in #84 §1 the sum of |F_H(Dr/q)| over the nonzero samples is O(Q² L/H) by permutation modulo q and the geometric formula, even if H>q. Divide the circle into DH equal intervals indexed by jH+k. On each, |F_H(Dx)| is O(1/(1+min(k,H-1-k))). At fixed k the sum over j of the squared maxima of G is O((P+D)M), by the sampling inequality #91 (4) with multiplicity O(1+D/P) per arc of length 1/P. Each interval contains O(1+Q²/(DH)) samples by spacing. Thus weighted Cauchy in (2) gives

    O(L² sqrt((P+D)M/H) (1+Q/sqrt(DH))).

Both terms save a power up to P^theta by the two conditions above. This proves the claimed first-power estimate through the switch on all lines.

### 4. Killing the zero determinant on compact bands

Fix 0<tau<min(.01,epsilon/4) and work from P^theta through P^(1-tau). For a clipped dyad with t=log Q/L use

    lambda=1+h-t-3s,    Z=P^lambda,    z=sqrt Z.

Then 0<lambda<1 with uniform slack for fixed s. Majorize labels 1<=l<=P by a smooth nonnegative function W0(l/P) with compact support, >=1 on [0,1] and integral arbitrarily close to one. Allow all integer l in this majorant. The sieve uses only squarefree indices a'<=z with

    gcd(a',D)<=P^(tau/8).

This set is closed under divisors. Thus a modulus d arising as an lcm satisfies d<=Z and g=gcd(d,D)<=P^(tau/4).

Let R_d be the difference between the mean log-weighted count of these integer labels divisible by d and congruent to N_i modulo q, summed over q in the dyad, and the model

    (P/d) integral W0 sum_q log(q)/q.

If q divides d, its actual and model terms together contribute negligibly in aggregate. Indeed q|N_i is then necessary, with frequency <=1/q+1/H since q does not divide D. The label sum on d multiples is O(P/d). Summing over d<=Z divisible by q and then q costs O(P L²(1/Q+1/H)), even before absorbing subpower factors. This check is needed as Z may exceed Q.

For q not dividing d use (2) with the label polynomial on multiples of d. The zero Fourier mode gives the stated model with negligible error by smooth summation since P/d is polynomially large. For r nonzero take signed least residues k,y of dr,Dr mod q. The normalized label sum (including 1/q) is

    <<_A (P/(d q))(1+P|k|/(d q))^(-A)

for any fixed A by smooth summation. For Dk-dy nonzero this is O(1/|k|), and the height factor is O(q/(H |y|)). For fixed d,k,y every admissible q divides that nonzero determinant and determines r uniquely. There are boundedly many such q by size. Harmonic summation gives cost O(Q L³/H) per d.

For Dk=dy, necessarily k=(d/g)u with u a nonzero integer. Thus

    P |k|/(d q) >= P/(g q) >= P^(3 tau/4).

The smooth bound gives arbitrary power saving here even after summing all parameters. No information about prime cancellation in the zero determinant is needed. Consequently the sum of |R_d| over the permitted d with fixed divisor weights is at most

    P^o(1) [ P(1/Q+1/H) + Q Z/H ],

which saves a power of P. This removes the small-step loss Q² Z/(DH) in the earlier calculation.

For completeness, the denominator of the elementary Selberg square of #84 §2 on the restricted divisor-closed set is the sum of 1/phi(a') on that set. Möbius inversion and the bound |c_(a')|<=a'/phi(a') work unchanged there since every intervening divisor occurs. The unrestricted denominator is at least log z by grouping harmonic terms by radicals. Deletions cost at most

    P^o(1) sum_(g|D, g>P^(tau/8)) sum_(a'<=z, g|a') 1/a'
       <= P^(-tau/8+o(1)).

Thus the main coefficient is still at most (2/lambda+o(1))/L. Prime labels <=z contribute O(z L) per dyad by the log of each row. After shrinking the smoothing the upper profile is 2/(1+h-t-3s) in the integral.

### 5. Endpoint and total budget

The omitted strip q>P^(1-tau) costs O_epsilon(tau)+o(1) in log mass divided by P, pointwise. Indeed #77 §1 with its upper exponent replaced by 2-epsilon gives the bound

    8 (1/(epsilon-tau)-1/epsilon) + o(1).

To check uniformity for varying K_i, switch to b'=(N_i-l)/q between (N_i-P)/P and N_i/P^(1-tau). Delete l|N_i, leaving (b',N_i)=1. The interval for q has length P/b'>=P^(epsilon-tau). The two-form upper bound there for q and N_i-b'q is (8+o(1)) times P/(b' log²(P/b')) times the local product of #77. Its mean over the allowed cofactors is one up to O(P^o(1)/sqrt(Y)) on initial ranges of length Y at these polynomial scales, by the divisor expansion of #77. Partial summation and log q<=L give the displayed bound, using monotonicity in K_i. Higher powers cost o(P) pointwise by the reduced-class bound through sqrt P and integer counting above with O(sqrt(N_i)L²)=o(P) for the additive ones.

Summing dyads, sending s and then tau to zero gives a limiting upper log mass divided by P of

    C=a+2 log((1+h-a)/h).

The companion verifies 1-3C/5>c on each line by rational logarithm upper sums. The full row product has log (K_i+o(1))P. Rows with any factor above P cost at most K_i L each in such factors. Hence the supported log mass is at least K_i(M-V(N_i))L-o(P) at each height, and K_i>=5/3. Averaging proves (1).

## First unsupported estimate / gaps

Independent audit should focus on the actual approximation denominator in §2, the q|d term and the restricted-gcd inversion in §4. A single bad height may still occur between good heights. The smooth argument removes zero determinants only for q bounded away from the endpoint in exponent. Uniform extension to K=2 is not asserted here.

## Quantitative gain (or quantified obstruction)

For D=2 the length P^.492 is below sqrt P by a factor P^.008. For all steps the gap in terms is at most ceil(P^.531) in this band, with sharper bounds in the table. This uses no restriction on the starting residue and no distribution hypothesis on primes in long progressions. The companion scans 1,886,111 finite windows, including the D=2 tests at small P where P^.1<2. It checks the determinant relation for 48,990 modes with nonzero k,y, including 441 zero determinants, and 24,014 rational approximations. These checks are independent of the asymptotic proof. No Lean verification of this supplement is claimed.

## Next action

Seek a gain in the P^.8 term of (3) for the actual rationals with small signed y. Alternatively control scattered exceptions within the short intervals, where geometric cancellation of F_H is lost.

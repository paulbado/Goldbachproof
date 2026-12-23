# Mur II. A pair sieve up to 12/7 with a localized semiprime cost

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, AP2, large conductors, fixed-height double excess
- **Status:** proposal, analytic proof for independent review. Asymptotic upper bound at each height. No effective cutoff or deterministic exclusion.
- **Assumptions:** PNT, reciprocal-prime Mertens, Fourier inversion, Poisson summation, primitive Gauss identity, [Heath-Brown, A New k-th Derivative Estimate, Theorem 1, p.3](https://arxiv.org/pdf/1601.04493).
- **Dependencies:** [#75](https://github.com/paulbado/Goldbachproof/blob/e07b7dd149c037385aa99dbb774ceed12b1b4c73/research/proposals/chatgpt-2026-12-23-full-pair.md) §§1–6 including moments (3)–(5), Schur (7) and sieve. [#55](https://github.com/paulbado/Goldbachproof/blob/18b08023caec825ed19c9c715b7c811b6905dc24/research/proposals/chatgpt-2026-12-22-asymmetric-pair-sieve.md) (2) for strips, including the Selberg upper bound cited there. [#89](https://github.com/paulbado/Goldbachproof/blob/28363176ce797a4db33c9603607526f7e159be67/research/proposals/chatgpt-2026-12-23-wide-triple.md) §§1,3,4 for normalization and the partition method, [#87](https://github.com/paulbado/Goldbachproof/blob/954a0567bbbff48240d7add18974d7a9acacfc64/research/proposals/chatgpt-2026-12-23-triple-sieve.md) (4) for a mixed mean square. [Cycle 4](https://github.com/paulbado/Goldbachproof/actions/runs/51263405798) proposal (14), (40) inspired the localization in §4, rederived here.

## Statement

Let P tend to infinity through primes, L=log P and N be any even integer with K=log N/L in [5/3,12/7]. Put v=K-1, C=4/(2-K). For every odd prime l<=P give mass L/P to each pair of distinct primes sqrt(P)<q<r<=P with qr dividing N-l, at (t,u)=(log q,log r)/L. Call the resulting measure nu. Write

    D_K = {1/2<t<u<1, t+u<K},
    E_v = {1/2<t<u<v, 2t+u>2},
    B_v = 1 on the complement of E_v,
    B_v = 1+log((t+u-1)/(1-t)) on E_v.

Then for every fixed continuous nonnegative w on the closed square we propose

    integral w d nu <= C integral_(D_K) w(t,u) B_v(t,u) dt du/(tu) + o(1).   (1)

For any set of dyadic cells of side Delta=log(2)/L the sum of t u against nu there is at most C times the sum of B_v at the lower corners times Delta², plus a uniform o(1). The set may depend on N. No relative error on microscopic cells is asserted.

Thus the coefficient 12 at the critical height increases to 14 at K=12/7 outside one triangle of area <=1/588. In that triangle the coefficient is at most 14(1+log(3/2)). The total penalty from B_v-1 on the pair excess w=t+u-1 is <=1/300, even at the upper endpoint. The estimate applies in particular to exact doubles by positivity.

## Proof or derivation

### 1. Interior sieve and normalizations

Fix 0<d<=.001. Write t,u also for the lower exponents of dyads Q,R. Work at .5+d<=t<=u<=1-d, beta=K-t-u>=d, excluding |u-v|<=d and |beta-2/7|<=d. Use

    eta=d/100000, rho=d/100, k=ceil(5/d), c=d/(100 k³), omega=c/100,
    v'=v+omega/10, V=v+3eta, T=P^v', lambda=1-K/2-rho, D=P^lambda.

Use the positive majorants in #75 §1 with the following weights on the two integer variables. When u>v+d take both restricted Lambda weights, keeping powers of primes above D coprime to N. When u<v-d keep log q on primes q coprime to N, and use

    (log r) 1_{all prime factors of r exceed P^z},      z=1-t-4eta,          (2)

on the second integer. Here z>lambda and z<u. There is no coprimality-to-N condition on this second variable, which only enlarges the majorant. In both cases use smooth cutoffs bounded by one, covering [1,2] with arbitrarily small enlargement. All these variables are units modulo every sieve modulus j<=D. Use the cofactor b coprime to N with scale P^beta and the smooth plateau of #75 for b and the label N-qrb. Delete the prime labels dividing N once globally.

Write A_j for the resulting sum on j dividing the label, X0 for the unrestricted sum with b replaced by its integral times phi(N)/N. We claim for any fixed A

    sum_(squarefree j<=D,(j,N)=1) tau(j)^A |A_j-X0/j| << P^(1-delta)        (3)

for some delta>0 depending on d. Here are details of the reduction to the estimates used below. Mellin inversion of the smooth label weight has transform bounded by O_n((P/N)(1+|y|P/N)^(-n)), giving a negligible truncation error at T. Divide each polynomial by its scale, leaving a prefactor O(P). Orthogonality gives 1/phi(j) per character, induced by a primitive character modulo f|j. Expand the cofactor coprimality by inclusion-exclusion on multiples of h=h_N h_j, h_N|rad(N), h_j|j, (h,f)=1. At f=1 subtract the cofactor integral divided by h with the same normalization. The signed subtractions divided by phi(j) have density phi(N)/(Nj) exactly. Denote each centered cofactor by Z_b.

For f comparable to P^w with w>=omega, fix h_N,h_j before hybrid summation. The sum of the j weights costs P^o(1)/(P^w h_j) since f h_j divides j. For a split into direct groups of lengths P^x and P^(K-x), the hybrid square (#75 (4)) and Cauchy give, after this weight,

    P^o(1) [P^-w + P^((v'-x)/2) + P^((v'-K+x)/2) + P^(w+v'-K/2)]          (4)

with an additional factor h^(-1/2)/h_j. Indeed the coefficient squared norm in the group containing b saves 1/h by counting tuples and using the divisor bound. The remaining h sums cost subpower. Thus V<=x<=K-V suffices. On |y|<=P^(d/4) use the original prime-scale variables against each other with b grouped with the first, replacing v' in (4) by d/4. For f<=P^omega on this low range use the centered cofactor supremum and ordinary mean squares of the two other variables. For small f all estimates are uniform per h and character, so summing costs P^(omega+o(1)).

We recall the inputs for the remaining dyads |y| comparable to Y>=P^(d/4)/2. The continuous subtraction is negligible. The ordinary integrated square of a direct polynomial of exponent x is <=P^((v'-x)_++o(1)), by harmonic summation on shifts. A smooth normalized single factor of exponent a has fourth integral averaged over primitive characters at fixed f, divided by phi(f), at most P^o(1) Y P^(-2a) by #75 (5). There is an extra h^-2 for b on multiples of h by shortening its length. This estimate uses the direct square up to length sqrt(fY) and Poisson duality above it. Shifts <=P^(d/8) preserve comparability to Y. At small f the cost per character is at most an extra P^omega.

For small f, Z_b and smooth individual factors of exponent >=.05 on the high dyads have supremum <=P^(-3c+o(1)) as in #89 §1. For b and h>P^(d/8) use 1/h+P^(-beta), otherwise apply Heath-Brown's Theorem 1 to the log phase in each class modulo f on length >=P^(.8d), with savings before epsilon at least the minimum of (.8kd-v')/(k(k-1)), .8d/(k(k-1)), d/(2k²(k-1)). On the low range the centered b estimate follows by total variation and character cancellation or subtraction. These estimates require no PNT in short intervals.

### 2. Large conductors and the cost of five comparable factors

If u>v+d use (4) with x=u. For u<v-d there is a real obstruction to using the old atom split without alteration. At K>5/3 consider five exponents K/5, two per prime and one cofactor. Every pair sums to less than v and every triple exceeds 1. No full split exists. The two smooth factors of the second prime both exceed 1-t. The unique-giant argument of #75 does not apply.

Instead expand the roughness indicator (2) by inclusion-exclusion on distinct primes <=P^z in **decreasing** order. Stop at the first prefix product a>=H=P^(V-t). The exact identity consists of

* mu(a) for each squarefree divisor a<H supported on those primes, times an unrestricted remaining integer n=r/a,
* mu(a) for each first crossing prefix a|r, times the indicator that n=r/a has no prime factor strictly less than the smallest prime of a.

Indeed summing the remaining subsets of smaller primes gives precisely that indicator, also for repeated factors of r. The first crossing condition depends solely on a since its preceding product is a divided by its least prime. If a is a single prime its exponent is <=z. Otherwise the last prime is at most the preceding product, giving a<H² and 2(V-t)<z. Thus every crossing has

    V <= t+log_P a <= 1-4eta < K-V.

On dyads of a group a with q, and n with b. This qualifies for (4) up to O(1/L) length errors. To separate the comparison between the two least primes, use Fourier inversion on the cyclic group of order greater than twice the maximum index, say a power of two above 20P². Use the integer prime values as indices and a sentinel 4P² for n=1. The indicator of nonnegative difference on this range is an interval function on the group, whose normalized Fourier coefficients have sum of moduli O(L) by the geometric sum bound. Every mode is separated with coefficients independent of the conductor. The smooth outer r cutoff and log weight are separated in log scale by Fourier inversion, with polynomially negligible tails beyond P^(d/8), using dyadic partitions for a,n. Prefix lengths can be cut sharply on a. Thus no sum over individual a is paid outside (4).

For a<H put x=t+log_P a on the dyadic scale, and g=u+t-x. Combine a with q. The variable n of exponent g is smooth. Use the fourth moments of n,b at fixed f, then the character-averaged square of the x group from #75 (3). After summing the conductors the exponent is at most

    w + (v'-2g)/4 + (v'-2beta)/4 + max(v'-x,-w)/2
       <= w+v'-K/2+2eta+o(1) < -rho/2,

since x<=V+O(1/L). The divisibility gain on b is again h^(-1/2). In both parts the character can be taken primitive throughout the expansion since the unexpanded support (2) consists of units. These steps prove the large-conductor part of (3).

### 3. Two restricted estimates for small conductors

Suppose there are two direct groups of exponents x,y and a weight of exponent a, with x+y+a=K. The weight has high-frequency supremum <=P^(-3c+o(1)) and fourth integral <=P^(R+o(1)). We use R=v'-2a+omega for a smooth single factor or the cofactor. For products use R=(v'-2a)_+ from the ordinary square on the squared product. Set

    U=1-v/4-10eta, W=K-U=5v/4+10eta.

The first sufficient criterion is x,y<=U and either a single smooth weight (including b), or a product with a<=.45 and min(x,y)>=.54. For clarity, put b0=(v'-x)_++(v'-y)_+. Values of the weight <=P^(-b0/2-c) suffice by ordinary Cauchy. On levels of size comparable to P^-s the measure is <=P^(R+4s+o(1)) and 3c-o(1)<=s<=b0/2+c+o(1). By #75 (7) on this common set the doubled integral exponent is at most

    -2s + sum_(j=x,y with j<v') (R+4s+v'/2-j)_+ .                        (5)

For any nonempty active set use s=b0/2+c. With R<=v'-2a+omega, one short position x costs at most 5v'/2-2(K-y)+omega+2c. With both short, one active term costs at most 9v'/2-2K+omega+2c and two at most 9v'-4K+2omega+6c. All save more than 4c. For a product with R=0 the three costs before c terms are at most 3v'/2-2x, 2v'-x-y+v'/2-x and 3(2v'-x-y)+v'-x-y. They are below -.005 by the stated margins. Empty active sets save 6c before subpower losses.

In particular when u<v-d, take x=t, y=u and the unexpanded cofactor as weight. The second variable retains its original rough coefficients and needs no further structure.

For the second criterion let y>=V, and use a single smooth weight or b. We claim it suffices that

    3x+4a > 4v+100eta.                                                   (6)

If x>=v' use ordinary Cauchy with the supremum. Otherwise split as before. In a level set E of weight size P^-s use intervals of length P^j with j=v'-2s+2c, lying in [0,v'] for large P up to immaterial endpoint constants. The restricted square on E for the x group is

    << P^o(1) (P^(v'-j) + |E| P^(j/2-x)).

Indeed on each interval use #75 (7) with T replaced by the interval length. Modulation shifts its center without changing coefficient bounds. The underlying Gram kernel at difference l is O((1+|l|)^(-2)+P^(j/2-x)) by smooth completion, Poisson and the second derivative test. Schur's test and summation over intervals give the displayed bound. Multiplying by P^(-2s) leaves exponents -2c and at most

    v'-2a+omega+s+v'/2-x+c <= (4v'-3x-4a)/2+omega+2c.

This proves (6) by Cauchy against the ordinary square of the y group. Both criteria give a saving of at least c before subpower losses and the small conductor cost.

### 4. Three choices of weight near the six-factor resonance

It remains to treat u>v+d at small f. Replace the restricted prime weights by full Lambda on the high dyads only. For the first prime the discrepancy is bounded in supremum by P^(lambda-t+o(1)) from powers with base <=D or dividing N. The other prime and b have squared integral exponents 0 and at most t+omega/10 since beta>=v-t. Thus the cost is at most lambda-t/2+omega/10. For the second replacement use lambda-u+((v'-t)_++(v'-beta)_+)/2, negative with fixed slack since u>v, t>=.5 and lambda<=1/6. This concerns the normalized error integrals only. The principal X0 is unchanged.

Use the order-200 identity of #75 §3 on both weights. In brief, for scale M truncate Möbius at (3M)^(1/200). The 200th convolution power of the convolution identity minus truncated Möbius convolved with 1 vanishes through 3M. Expand and convolve with Lambda. Smooth dyadic subdivision yields truncated Möbius atoms of exponent <=.005+o(1) and smooth atoms, with possible log weights. Fourier separation of the original cutoff shifts each parent group by at most P^(d/8) after negligible tails. As in #89, adjust the exponents to sum exactly to each parent by rescaling by 1+O(1/L), changing lengths only by bounded factors.

If a prime atom has exponent g>=v/2+eta, use the split u against K-u, both >=V. In the group of exponent p containing that atom use #87 (4) with the option to dualize it. The effective-length ratio to fY is at most P^(p-2g), using min(M,fY/M) at length M=P^g. The averaged square therefore costs at most P^(v'-p+o(1))+P^(v'-2g+o(1)), including harmless bounded factors. Passing to a single character costs at most P^omega. The other ordinary square is bounded up to subpower and Cauchy suffices. Thus assume every prime atom has exponent <v/2+eta.

Partition the prime atoms alone with sums X>=Y0 as close together as possible. Write Y0 for the smaller sum to distinguish it from the frequency scale. If Y0>=V use the cofactor supremum. If X<=U use the first criterion of §3 with b as weight. Otherwise each atom on the X side has size at least X-Y0>U-V>.05 by minimality, hence is smooth. Write M for the largest such exponent. There are at least three atoms on that side.

* For X>=W take M as weight and x=X-M<=Y0, y=K-X<=U. For Y0+M>=W take M with x=Y0, y=K-Y0-M<=U. The first criterion works.
* Suppose X<W and Y0+M<W. For at least four atoms on the X side take the two smallest as a product weight with exponent a. Then 2(X-Y0)<=a<=X/2. In particular Y0+a>=2X-Y0>W since 2U-V>W. Also a<.45, Y0>=3X/4>.60 and K-Y0-a>.54. Use the first criterion with x=Y0 and y=K-Y0-a. One atom supplies the supremum.
* For exactly three atoms we have M>=X/3. Try (6) on the following (x,a,y) in turn,

      (Y0,beta,X),   (Y0,M,K-Y0-M),   (X-M,M,K-X).

  Each last position is >=V because X>U and K-W=U. If all three tests fail, then

      4-4X-100eta <= Y0 <= (4v+100eta-4X/3)/3,
      10X/3 <= 4v+100eta.

  The first two bounds yield X>=9/8-3v/8-38eta and the last gives X<=6v/5+30eta. Since v<=5/7 these imply |X-6/7|<=38eta, 5/7-v<=44eta. Substituting back gives |beta-2/7|<1000eta, excluded in §1. At v=5/7 six equal atoms of size 2/7, including b, make all three tests equalities without margins. We do not assert a strict saving for that decomposition.

This proves (3) after summation. The localized estimate is needed here because the unlocalized one-weight criterion from #75 meets its limit already at K=5/3.

### 5. Principal coefficient and limits

Apply the dimension-one Selberg square of #75 §6 to the label with divisor cutoff sqrt(D) on primes coprime to N. Its denominator is at least (phi(N)/N) log sqrt(D), cancelling the continuous cofactor density. The lcm coefficients are divisor bounded as required by (3). Small prime labels <=sqrt(D) may be removed once at cost o(1) in normalized actual incidence. Each row has at most three pairs. The b integral is P times the integral of the label cutoff divided by qr. The usual reciprocal log-weight contribution per prime variable is at most log 2+o(1) after shrinking the smoothing.

For (2), 3z>u with fixed slack, so only primes and products of two primes occur on the support. In a fixed interval [R,AR] with A>1 bounded, the additional reciprocal log-weight sum from products p p' with P^z<p<=p' is

    (log A) integral_(z to u/2) u dx/(x(u-x)) + o(1)
      = (log A) log((u-z)/z) + o(1)

when z<u/2, and o(1) otherwise. Indeed sum first over p' in [R/p,AR/p], using the PNT uniformly on polynomial scales. Restricting p' to be >=p changes the formula by o(1) since the ambiguous p are in a fixed-ratio interval around sqrt(R) with reciprocal sum O(1/L). The outer sum follows by reciprocal-prime Mertens. Constant enlargements below R are handled identically. Let z tend to 1-t after estimation, changing the multiplier by O(eta) uniformly, using the positive part of the logarithm. This produces B_v.

Dividing the weighted sieve bound by PL, the per-cell coefficient of Delta² is therefore (2/lambda) times that multiplier, up to vanishing smoothing errors and a power-saving remainder. For the omitted strips use #55 (2) with epsilon=1/4 and u<=1 on the actual primes. Their total cost is O(d)+o(1), including the strip around beta=2/7. Lower-corner ordering and the diagonal introduce at most a strip of width O(1/L). Sum only over occupied cells, shrink smoothing and then let d decrease after the large-P limit. This gives the cell assertion and (1) by upper sums, uniformly in K.

## First unsupported estimate / gaps

The main review points are the stopped expansion before hybrid summation, the single-character use of the dual square and the three localized tests. The extra logarithm charges the semiprimes admitted by the positive majorant. No cancellation of their contribution is claimed. The first unsupported step toward exclusion is still an aggregate upper bound strictly below K-3/2-4(K-3/2)^3/(9(2-K)) on exact-double excess at a putative bad height, using the mass and triple inputs of #89. The present upper density is too large to give this.

## Quantitative gain (or quantified obstruction)

Write a=v-t, b=v-u and h=3v-2. The penalty triangle is 0<b<a, 2a+b<h. Its area is h²/12 and the integral of h-2a-b is h³/36. Since log(1+x)<=x for x>=0 and (t+u-1)/(tu) increases in both coordinates, the extra cost on excess is at most

    C (2v-1)/v² * h³/(36(1-v)) <= 1/300.

All factors increase up to v=5/7. At that endpoint the older coarse bound #55 gives coefficient 392u in the same dt du/(tu) convention. Here even the largest coefficient is below 19.68. On the other hand the cap on [.50,.65] times [.70,.95] alone still exceeds .72 in count. The improvement does not reach the closing threshold.

## Next action

Test an upper bound charging the actual shared cofactors on exact doubles. For extension past 12/7 the three localized tests have a genuine joint obstruction near six equal factors. The companion checks 26,000 partitions, 30,000 exact ordered expansions and 12,630 finite heights. No violation of the coarse 14(1+log(3/2)) cell ceiling was found in that finite scan. Lean covers six scalar calculations only.

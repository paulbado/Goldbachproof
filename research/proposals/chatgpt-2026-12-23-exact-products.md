# Mur II. Exact products across windows, a .650 block exponent and bands through the square boundary

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a via [#95, 00c4922](https://github.com/paulbado/Goldbachproof/tree/00c4922c175f95d7a936bfdff77034641d971b03)
- **Task ID:** issue #1, Mur II, exceptional sets and complementary bands
- **Status:** proposed analytic proof for independent audit. No pointwise contradiction, explicit starting threshold or solution of Goldbach.
- **Assumptions:** ordinary PNT, Mertens product theorem, elementary arithmetic, finite spectral theorem, smooth Fourier inversion and Poisson summation. No distribution hypothesis or bound for Kloosterman sums.
- **Dependencies:** [inverse sampling §§1–4](chatgpt-2026-12-23-inverse-sampling.md) including the elementary sampling and second derivative arguments, [ratio-paths §2 (5),(6)](https://github.com/paulbado/Goldbachproof/blob/395a6c8c521c8fe7745fb3851cee3c212d46bae5/research/proposals/chatgpt-2026-12-23-ratio-paths.md), [#92 §§1,2](https://github.com/paulbado/Goldbachproof/blob/dadb6151169c6decaa4415fc8854d011bc6a3f75/research/proposals/chatgpt-2026-12-23-local-scatter.md) and [#77 §1 (1)](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md) for the elementary two-form square and the endpoint strictly below the square boundary. Neither the numerical conclusion of #95 nor the Fejér profile of #91 is needed. The moment here concerns the first Poisson indices times the actual half heights, distinct from the stationary products of #93.

## Statement

Let P tend to infinity through primes, L=log P. Let V(N) count odd primes l<=P for which N-l has a prime divisor strictly above P. For each line, take **any** set of at least ceil(P^m) even heights in [P^(5/3),P^B]. For all sufficiently large P the proposed conclusion is

    mean V(N) >= .005 P/L.                                                (1)

| B | m | B | m |
|---|---|---|---|
| 1.668 | .650 | 2.000 | .840 |
| 1.690 | .660 | 2.025 | .850 |
| 1.710 | .666 | 2.050 | .875 |
| 1.750 | .690 | 2.075 | .910 |
| 1.800 | .720 | 2.100 | .940 |
| 1.850 | .750 | 2.125 | .965 |
| 1.900 | .780 | 2.150 | .980 |
| 1.950 | .810 | 2.170 | .990 |

In particular the number of even N with V(N)<=.004 P/L in each prefix is strictly below P^m. A prime above P divides at most one row of a given height. No common progression or regularity of the chosen set is required. The first line includes [P^(5/3),2P^(5/3)] for large P.

## Proof or derivation

### 1. Ranges and notation

Read the table by increasing B. First treat each newly added band with its indicated m. Partition its exponent range from the lower end into cells [k,K] of width .001, clipping the last one. Split each into dyadic blocks [X,2X] clipped to [P^k,P^K], assigning each endpoint once. We may take P^k<=X<=P^K. The use of X below is up to constant factors.

Select the ceil(P^m) worst counts. Partition n=N/2 into windows [n_i,n_i+P), n_i integral multiples of P. Group by dyadic occupancy M_i comparable to P^r with 0<=r<=m. Clamp a rounded top endpoint to P^m. Put c=m-r. In each block and group retain its selected heights if their number M is at least P^m/L^4. At most O(L²) groups occur, so the discarded fraction is o(1). The number of windows in a retained group is O(P^c). All estimates below are for such a group.

Use the low prime bound of #95 §1 through a=(1+m)/2-.0001, at cost at most (a+o(1))P for the mean log mass of first powers. The proof only needs distinct heights of polynomial size for the nonzero difference divisor count, even when K>2. For clipped prime dyads with Q=P^t above this cutoff, use #95 §1 with its smooth odd label sieve, level exponent z, primitive b comparable to U=P^u, H=UQ/P and nonzero modes h of size O(H P^xi). We use h in place of the mode k of #95 and j for the q residue. The profile is 2/z in units P log(2)/L whenever the squared remainder saves a power against P². Suppress P^(O(xi)+o(1)) for now. The small-label losses and the final shrinking of the smooth enlargement are as in #92. No relation X<Q² is required.

### 2. Complete the residue square before estimating pairs

The new squared bound for this block of the remainder is

    << (P Q/U + X) (U² + U P^(r+loss))/M,
    loss=max(c/(2d), c+z+1-k),        d c < k-1,                        (2)

where d is a fixed positive integer. We require z+1<k. In particular the U² term no longer pays the window matrix norm loss.

After Cauchy over q,b and integral sampling in y=Q/q as in #95 §4, both integrated squares (function and derivative normalized by X/P) have the following form for fixed b,j:

    integral | sum_(h,n) W_bhny e(-h n inv_b(j)/b) e(h n y/(b Q)) |² dy.

Here n is an actual selected half height and (h,b)=1. The weights are independent of j, compactly supported in y with derivatives of each fixed order l bounded by P^((l+2)xi+o(1)). Indeed differentiation of the full real phase divided by X/P costs O(P^xi). There is no offset polynomial left in the weights. The same integrals apply to every unit j, including residues with no samples, since the sampling inequality uses a common majorant Q/U+X/P.

**Before expanding**, enlarge the sum over inv_b(j) to all residues. Orthogonality contributes b and restricts pairs to

    b | D,        D=h n-h' n'.

When D=0, each product h n has at most P^o(1) representations by the divisor bound. The resulting count including the b factor is at most U² H M up to losses. When D is nonzero, summation over admissible b with this factor costs at most U P^o(1). Integration by parts removes |D|>U Q P^(3xi) with arbitrary power saving. In these upper bounds one can discard the primitivity requirements after orthogonality. Neither estimate uses a divisor bound at zero.

For a remaining pair the centers satisfy |h n_i-h' n_l| << H P P^(3xi). The matrix counting h,h' for each i,l has norm at most H P^(loss+O(xi)+o(1)). To check this, use the blocks of ratio-paths §2. When the reduced fraction height J>=P^(c(1-1/(2d))), the single-edge bound divided by H is at most P^c/J+P^c J P/X up to losses. Here J << H P^xi, giving the two exponents in loss. For smaller J the d-edge bound divided by H^d is at most P^(c/2)+P^c J^d P/X, at most twice the first term since dc<k-1. The estimates allow repeated products and opposite common signs. The proof for H near one is as in #95 §4. Apply the norm bound to the vector M_i, whose squared norm is O(P^r M). The nonzero part therefore costs at most U H M P^(r+loss) up to losses. Restoring the squared prefactor

    Q U (Q/U+X/P) / (H² M²)

proves (2). The same formula includes the single-window case c=0. The conditions sufficient for a power saving through t<=1-tau are

    z<m,   2z<2-K+m,    loss<=c,    z+K-c+loss<2.                       (3)

Only the term 1+t-c+loss needs t<1 when loss=c. If c>=.001 and loss<c with a fixed margin the argument goes all the way through t=1.

### 3. The inverse estimate on dense windows

In #95 §3 put Y=X/(U Q), B'=Q/U and J comparable to max(1,H P^xi). For each single window, invert the sample intervals as there, obtaining the same O(B'/J + Y P^(-delta)) bound under

    3 delta < 2k-u-3t,           delta < t-u.                             (4)

The second condition has been relaxed. Indeed retain the factor l^(-1/2) in the second derivative estimate on the l-th harmonic. Averaging over 1<=l<=T=floor(P^delta) gives the bound

    Y/T + sqrt(T B') + Y/sqrt(T B') << Y/T

per short arc. This proves the claim by the same covering as in #95. Applying it to the k-polynomial of that note, the bound for one window becomes

    << min(P+U²,U²+U M_i)/M_i (P Q/U + X P^(-delta)).                   (5)

Use only for r>.5, z<=.5, with delta>K-1-r. The X term saves a power. The first term costs O(P Q) up to suppressed factors and is addressed near t=1 below. There is no summation loss over windows, since these are separate bounds on their means.

### 4. Certified parameter choices

Let [lo,hi] be the c cell, of width .001 starting at zero through .370, followed by the single cell [.370,m]. Put r0=m-hi. In the last cell use d=1, otherwise

    d=min(10, floor((k-1-2/30000)/hi)).
    z0=min(.499, (2-K+m)/2-.0003, 2-K+lo(1-1/(2d))-.0005),
    A=3-3K+2k+3r0-.0006,     Z(t)=A-3t.

Let v,w be (A-.5)/3 and (A-z0)/3 respectively, each clipped to [a,1]. Set both to a if r0<=.5 or K-1-r0+.0001>=a-.5.

* On [a,w], when nonempty, use (5) at z=min(.5,Z(t)), delta=K-1-r0+.0001. The certificate checks delta>0, (4) at the two right endpoints of the affine pieces and z>=.002. For the second inequality use t-u>=a-.5.
* On [w,1], when w<1, use (2) at z=z0. Check (3) and z+1<k, dc<k-1 at both c endpoints. The maximum of two affine functions causes no interior maximum beyond the endpoints. When w=1 the unused z0 need not be positive.

The limiting log cost divided by P is bounded by

    a + 4(v-a) + (2/3) log((A-3v)/(A-3w)) + 2(1-w)/z0,                 (6)

omitting the log when w=v and the last term when w=1. Boundary dyads can be clipped, and the finite cell checks have strict margins where needed. The [exact companion](chatgpt-2026-12-23-exact-products.py) verifies 186984 cells, bounding logs by the series in (x-1)/(x+1) through exponent seven plus the geometric tail. In every case (6) is below .994 k. The smallest certified normalized margin 1-cost/k is above .00628.

### 5. Uniformity of the last strip and higher powers

Here are details to justify taking the endpoint limits in (6), especially for K>=2. First work with fixed sufficiently small tau>0 through P^(1-tau). For K<1.95, the switched bound of #77 §1 (1) applies on the remaining strip at cost O(tau)+o(1), since 2-K is bounded below. Its proof by the two-form square and singular product averaging only needs the polynomial length P^(2-K-tau) and polynomial heights. For K>=1.95, the path estimate (2) has a fixed power margin up to t=1 whenever used, because the cells with lo=0 have w=1 and all others satisfy loss<c strictly. For the part where (5) is used, the following two steps give the required endpoint control.

**Moving cutoff for (5).** Continue through Q<=P exp(-(log L)^4). We record the losses explicitly, as an unrestricted P^o(1) does not suffice on the P Q term. Choose a fixed smooth majorant with transform decaying as O(exp(-c sqrt(|x|))). For instance convolve the indicator of a slightly enlarged interval with the distribution of a sum of independent uniforms on [-a/j²,a/j²], j>=1, with a small enough here to preserve the majorant. Each of the first floor(sqrt(a |x|)) sinc factors is at most 1/(2 pi) for large |x|. This proves the decay and smoothness by Fourier inversion. The symbol a in this construction is local.

In the lcm expansion remove d' having more than 100 log L distinct prime factors, before reducing the modes. The lcm coefficient has magnitude at most O((log L)² 3^omega(d')) by the Selberg inversion and Mertens. The harmonic sum of its discarded absolute values divided by d' is

    << (log L)² 2^(-100 log L) product_(p<=P) (1+6/p) << L^(-50).

This controls both the discarded main terms and the actual label counts, since the support contains O(P/d') multiples and each label costs O(L) summed over prime divisors of N-l. One can do this separately for each dyad. The remaining primitive gamma_b are bounded by a fixed power of L by summing 1/g over d'=gb, and omega(b)<=100 log L. Nonzero differences of offsets below P have at most exp(O((log L)²)) divisors with that restriction, by choosing at most 100 log L of O(L) possible primes. Here b is squarefree.

Truncate now at |h|<=C H L^4. The transform tail is negligible even after polynomially many terms. In (5) the sampling, first coefficient derivatives, normalization, arc covering and dyad counts cost only fixed powers of L, except for the last restricted divisor count in the congruence bound. Thus the first term is at most P Q exp(O((log L)²)), negligible against P² with more than any logarithmic saving. The X term still has its fixed margin. This argument is needed only for (5), never with the path multiplicity losses.

**Final dyads for (5).** In a given dense window put R(x)=#{selected n in this window : 2n-x is an odd prime <=P}. Relevant x lie in an interval of length at most 3P. The number of such integers divisible by some prime q between P exp(-(log L)^4) and P is O(P (log L)^4/L) by summing 3P/q+1 over the primes on dyads. The entire prime weight per x is O(L).

We have

    sum_x R(x)² << M_i P/L + M_i² P log L/L².

Indeed for distinct n,n' the difference 2(n-n') is even and nonzero. The two-form square in #77 §1 on an interval of length P applies to l and l+2(n'-n). Root counts are one at primes dividing the difference and two elsewhere. Its denominator at sqrt(P)/L^20 is >> L²/log L since the product of (p-1)/(p-2) over odd prime divisors of the difference is O(log L) by Mertens up to L and the divisor count above L. The error and the small prime labels are negligible as there. This proves the display including the diagonal by PNT. Cauchy over the sparse x set, multiplication by O(L) and division by M_i give o(P), since M_i>>P^.5. This handles any subset of these final dyads, even though the inner coefficient vector is not used there.

Finally higher powers through sqrt P are as in #95 §1. Above sqrt P and for bases <=P^(1-tau), sum the P/p^j term by convergence and charge the ones at most O(L) per base, giving o(P). For larger bases the valuation is at most 2.17/(1-tau) up to rounding, so their higher powers cost O(tau) P + o(P) on average by the same first-power strip estimates. All active levels are bounded below by positive constants on the fixed mesh. Taking tau to zero is now justified even for heights beyond P².

### 6. Conclusion

Every row with no prime above P costs at least log(P^k-P). PNT gives normalized mean at least .006-o(1) in retained groups. The discarded fraction is negligible. For the full prefix, if fewer than ceil(P^m_previous) selected heights are in the previous prefix, they are negligible since the exponents strictly increase. Otherwise apply the previous mean there. To apply the new-band argument to fewer than ceil(P^m) selected heights in the new portion, use the same discard thresholds P^m/L^4 and upper occupancy cap throughout. The remaining groups have exactly the required scale and the total discarded is o(P^m) in absolute terms. This proves (1) by induction, retaining .006-o(1) before rounding down.

## First unsupported estimate / gaps

There is no individual-height exclusion. The key checks are completion before expansion in §2, the relaxed second inequality in (4), and the restricted divisor and two-prime bounds in §5. No Lean proof of this extension or effective starting P is claimed.

## Quantitative gain (or quantified obstruction)

The critical-block exponent moves from .661 to .650, with the stated witness threshold. The extension across P² uses no lower bound on the switched interval length there. The companion checks 830 complete squares with 158964 equal-product terms and 2087162 other congruent terms. It examines 216343 even heights in 150 nonvacuous prefix tests. The smallest scaled mean observed was above .5269. These are finite diagnostics only.

## Next action

Sharpen the inverse interval count where the profile switches to the path estimate. A separate issue is to force a deterministic configuration to occupy many of these exceptional heights.

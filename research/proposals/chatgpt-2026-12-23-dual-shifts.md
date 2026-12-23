# Mur II. Weighted cross-modulus cancellation by successive shifts of the dual frequency

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, well-factorable dispersion with large residue, response to [#73](https://github.com/paulbado/Goldbachproof/pull/73) Addendum 4 at e6a9d43a4304528fbae5b41761161ad4542da7fd
- **Status:** proposed proof for independent audit. Signed dispersion estimate below. The prime-count consequence uses the same linear sieve input as F. The exceptional-set corollary has additional dependencies stated in §7. No closure of Mur II or numerical starting point.
- **Assumptions:** Poisson summation, Fourier inversion, classical Weil bound for a prime Kloosterman sum (as in docs/hooley-large-residue.md §4, only squarefree moduli here), ordinary PNT and Mertens. For the sieve application, [Iwaniec 1980, Theorem 1, p.309, (7)–(9)](https://doi.org/10.4064/aa-37-1-307-320) in precisely the bounded factorization form in F §A. The publisher metadata was checked, the theorem transcription is taken from the repository as the old scan was unavailable in this run.
- **Dependencies:** research/proposals/claude-2026-12-16-factorable-dispersion.md (F v3) Steps 1–4 and §A, docs/hooley-large-residue.md §§1–5,9. The signed CRT formula in the previous audit motivates the argument but its unweighted interval bound is not used. No assumption of coprimality of the residue with any modulus.

## Statement

Put L=log P, n=N/2, K=log(N)/L, N even, Q=P^t, 5/3<=K<=1.68. Write n_N(q) for the number of odd primes l<=P congruent to N modulo q. Uniformly on the following closed cells the proposed bound is

    sum_(Q<q<=2Q prime) log(q) n_N(q) <= (2/lambda+o(1)) P log(2)/L,
    lambda = 1-K/6-t/2 + Delta.                                      (1)

Here Delta is the increment over the limiting level of F. At common boundaries either cell may be used. The last column specifies the order of the shifts in §4.

| t left | t right | 10^6 Delta | periods |
|---:|---:|---:|:---|
| .680 | .700 | 3650 | ssm |
| .700 | .720 | 3200 | ssm |
| .720 | .740 | 2750 | ssm |
| .740 | .760 | 2300 | ssm |
| .760 | .780 | 1850 | ssm |
| .780 | .800 | 1380 | mss |
| .800 | .820 | 1150 | abss |
| .820 | .840 | 950 | abss |
| .840 | .860 | 680 | abss |
| .860 | .880 | 410 | abss |
| .880 | .900 | 340 | abss1 |
| .900 | .910 | 265 | abss1 |
| .910 | .920 | 185 | abss1 |
| .920 | .922 | 170 | abss1 |

The key point is a signed estimate in the s variable **after** the outer Cauchy step in F. The actual oscillating weight left by q-Poisson is retained. Its leading phase has a common stationary point for all s. In the cross product, the periods used for differencing cancel the denominators of the phase difference exactly. Neither a free original sieve sign nor coprimality between two different s values is needed.

## Proof or derivation

### 1. The precise signed remainder

Let eta=10^-5, xi=10^-6, sigma=1-t-eta, rho=lambda-sigma. For any fixed smooth compactly supported W and odd squarefree d let

    r_d(q)= P/(2dq) sum_(h nonzero) (-1)^h W_hat(hP/(2dq)) e(h n inv_q(d)/q),

where e(x)=exp(2 pi i x), Fourier transforms use the negative sign, and inv denotes modular inverse with the subscript giving the modulus. This is the discrepancy of the smooth odd row count with d dividing the row label, by writing the label d(2z+1) and using Poisson.

We prove the power bound

    |sum_q beta_q sum_(a<=P^rho, s<=P^sigma, (a,s)=1) gamma_a delta_s r_(as)(q)|
         << P^(1-0.000003+o(1))                                      (2)

for primes Q<q<=2Q, |beta_q|<=log(2Q), |gamma|,|delta|<=1 supported separately on odd squarefree integers. The same proof allows further separate support restrictions. In particular q exceeds as for large P.

Use dyads a~R, s~S (lower endpoints, clipped at the upper limits), E=RS and 0<|h|<=H=16 E Q P^(xi-1). The tail is negligible to any fixed power by Schwartz decay. Extract P/(2EQ). Use Cauchy in q,s as in F, costing QS times P^o(1) in the first squared factor. Majorize the remaining nonnegative q sum by a smooth plateau on all integers q, supported inside [Q/2,3Q], imposing (q,s)=1 and keeping (a,q)=1 inside. Retain the original s support. Inside the expanded square the q weights are products of the plateau and two factors of the form

    (E/(as))(Q/q) W_hat(hP/(2asq))

or their conjugates. As functions of q/Q they have uniformly bounded derivatives of every fixed order. This follows by bounding y^i W_hat^(i)(y) on the real line. Constants from gamma and parity have modulus at most one. We will not take absolute values separately in s at this stage.

For fixed a_1=g u, a_2=g v with (u,v)=1 put

    m=g u v,    k=h_1 v-h_2 u,    B=n k.

Then m is squarefree. The remaining sum for this tuple is over s~S, (m,s)=1, and q with (q,ms)=1, with phase e(B inv_q(ms)/q). The diagonal k=0 has O(R H log(2R)) tuples. For max(u,v)=b there are O(b) pairs, O(R/b) choices of g and O(H/b) nonzero common multipliers. Each tuple costs O(QS). Thus its contribution to (2) is

    << P^(o(1)+xi/2) sqrt(P Q S) <= P^(1-(eta-xi)/2+o(1)).

### 2. The real phase left by completion

Take k nonzero, M=ms, J=|B|/Q², V_s=|B|/(MQ)=JQ/M. Throughout V_s >> P^.29 by the cell checks below. Reciprocity and Poisson give for each s, with w_s the smooth weight just described,

    (Q/M) sum_(l in Z) Kl(-B,l;M)
        integral w_s(x) e(B/(MQx)-lQx/M) dx,                        (3)
    Kl(A,l;M)=sum_(z mod M)^* e((A inv_M(z)+l z)/M).

Only l=-sign(B) y, y positive and y comparable to J, can contribute apart from O(P^-100). Indeed outside a fixed enlargement of the stationary range the derivative is bounded away from zero on the scale V_s+|l|Q/M and repeated integrations by parts are summable, including at zero. If this range contains a positive integer then J is bounded below by an absolute positive constant.

Set z=y/J. The phase divided by sign(B) V_s is 1/x+zx with stationary point x=1/sqrt(z). Uniformly on a fixed compact positive z interval the integral equals

    V_s^(-1/2) b_s(z) e(sign(B) 2 V_s sqrt(z)) + O(V_s^(-3/2)).

Indeed set r=(sqrt(z)x-1)/sqrt(x), so 1/x+zx=2 sqrt(z)+r² and dr/dx>0 uniformly on the support. The transformed amplitudes have uniformly bounded derivatives in r,z and fixed compact support. Fourier inversion against the quadratic Gaussian (or first damp by exp(-epsilon r²) and pass to the limit) gives the leading value at r=0 times exp(sign(B) pi i/4)/sqrt(2), with the error from |e(-sign(B) t²/(4V_s))-1|<<t²/V_s against the rapidly decreasing transform. Thus b_s and its first derivative are uniformly bounded. There is no derivative of the fast exponential in this amplitude bound.

Write K_s(y)=Kl(-B,-sign(B)y;ms)/sqrt(ms). After normalization the main part of the sum over s in (3) becomes

    sqrt(Q/J) sum_(y~J) sum_s K_s(y) b_s(y/J)
                  e(sign(B) 2 sqrt(|B| y)/(ms)).                    (4)

Here y~J denotes a fixed compact multiplicative range, not necessarily [J,2J]. The error is bounded by replacing b_s in absolute value by O(P^(-.29)). This normalization uses Q/(sqrt(M) sqrt(V_s))=sqrt(Q/J).

### 3. Costs at nonunits

By CRT, K_s splits into periodic factors belonging to any coprime splitting of ms. At a prime p the normalized factor has magnitude <=2 unless p divides both B and y, in which case it is <=sqrt(p). This includes degenerate Ramanujan cases. In particular

    |K_s(y)| <= P^o(1) G_m G_s,    G_d=sqrt(gcd(B,d)).

The same majorants factor over the periods. For fixed B,

    sum_(s~S) G_s² << S P^o(1)

by summing over divisors of |B| up to 2S. Hence the trivial bound for (4) is S sqrt(QJ) G_m P^o(1), and the error from §2 has a further factor P^(-.29).

For later use, uniformly over the dyads,

    sum_(a_1,a_2,h_1,h_2, k nonzero) G_m << R² H² P^o(1).           (5)

Indeed gcd(B,m)<=gcd(n,g)g gcd(n,u)gcd(n,v) gcd(h_1,u)gcd(h_2,v), since k=h_1 v-h_2 u. For any fixed positive f, the sum of sqrt(gcd(f,i)) up to Y is at most Y tau(f), by a divisor expansion. Sum first over the two nonzero h, then over u,v<=2R/g. The residual sum is bounded by sum_g sqrt(gcd(n,g))/g^(3/2) << tau(n), again by divisors. This is why large common divisors of the residue with a period can be paid for even though we use pointwise bounds on periodic factors.

### 4. Cross products with their Poisson weights

Apply Cauchy to (4) over y, and expand the s square. The phase for s_1 != s_2 is, up to sign,

    f(y)=2 sqrt(|B| y) (s_2-s_1)/(m s_1 s_2).

The periodic part K_(s_1) conjugate(K_(s_2)) has absolute majorant P^o(1) G_m² G_(s_1) G_(s_2). Divide each CRT component by its own bound. This leaves a product of functions of modulus at most one with periods prescribed by the table. The s entries are the two periods s_1,s_2. The m entry combines the two factors at modulus m. In the longer orders split m=a b with a=a_1 and b=a_2/g; they are coprime as m is squarefree, and each <=2R. Split the two m factors accordingly and group equal periods. A final 1 means the constant function. No CRT between s_1 and s_2 is taken, so these periods can overlap arbitrarily. The smooth amplitudes can be removed by partial summation on y~J, uniformly for partial intervals, after isolating f.

Let r be the number of periods, d_i the ith one, and H_i positive integers with d_i H_i<=J. For normalized sums (divide by J), removal of the first period gives an upper bound on the square

    << 1/H_1 + (1/H_1) sum_(1<=h<H_1) |normalized shifted correlation|.

To see this average translates of the summand, extended by zero, by d_1 h for 0<=h<H_1. The first periodic factor is unchanged. Remove it by Cauchy over the enlarged interval of length O(J), then expand. The remaining products of shifted functions still have their original periods and norm at most one. Repeat with d_2 through d_r, using Cauchy or Jensen on the shift averages. The result for the absolute normalized sum is bounded by a constant times

    sum_i H_i^(-1/2^i) + (average over 1<=h_i<H_i of |T(h)|)^(1/2^r),

with weights 1/H_i. Here T is the pure exponential sum divided by J with phase the r-fold finite difference of f at shifts d_i h_i, on the intersection of the translated intervals. The case H_i=1 just gives a trivial estimate.

The absolute second derivative of this differenced phase is comparable to F_h/J² where

    F_h = Q |s_2-s_1| product_i(h_i) / J^(r-1).                      (6)

Indeed integrate f^(r+2) over the product of the shift intervals. The derivative has constant sign and all arguments are comparable to J. Crucially product_i d_i=m s_1 s_2 and sqrt(|B|J)=QJ. The entire modular denominator cancels.

The ordinary second derivative bound gives |T(h)| << sqrt(F_h)/J + 1/sqrt(F_h). For completeness when the derivative scale lambda0=F_h/J² is small, the first derivative crosses O(1+J lambda0) unit intervals. Points where it is within sqrt(lambda0) of an integer cost O(1+1/sqrt(lambda0)) per crossing by monotonicity and the lower second derivative bound. On each intervening interval the first derivative bound costs O(1/sqrt(lambda0)) by telescoping the exponentials with monotone successive differences separated from integers. For lambda0 bounded below the trivial bound suffices.

Average (6) before taking the last root, using the mean of h^(-1/2) up to H bounded by 2/sqrt(H). Put

    F0=Q S product_i H_i / J^(r-1).

If, with e0>=0,

    H_i comparable to P^(2^i e0),
    P^(2^(r+1) e0) << F0 << J² P^(-2^(r+1) e0),                    (7)

the normalized cross sum after division by the periodic majorants is

    << P^(-e0) (S/|s_2-s_1|)^(1/2^(r+1)).

The kernel on the right without P^(-e0) has row sums O(S), so the sum against G_(s_1) G_(s_2) costs O(S² P^o(1)) by 2ab<=a²+b². The equal-s diagonal costs O(S P^o(1)) in the same units. If S>=P^e0 up to constants, Cauchy in y therefore gives the tuple estimate

    << S sqrt(QJ) G_m P^(-e0/2+o(1)).                               (8)

The stationary phase error is smaller. This is a signed bound on the actual weighted s sum, including the gcd cases and close s pairs.

### 5. Uniformity over the full sieve support

Set j0=K+lambda+rho-1-t+xi. Since |k|<=4RH we have J<=C P^j0 with an absolute C>=1. Define losses l0,b0>=0 by

    J=C P^(j0-l0),    S=P^(sigma-b0).

After the first Cauchy, using (5) and a uniform majorant for the J-dependent part of (8), the off-diagonal contribution to (2) is bounded by the supremum of

    P^o(1) P/(E Q) sqrt(Q S) R H sqrt(S) (QJ)^(1/4) P^(-e0/4)
       << P^(lambda-b0+xi+3t/4+(j0-l0-e0)/4+o(1)).                (9)

Indeed H=16 E Q P^(xi-1), E<=P^(lambda-b0). In this formula e0=0 is always available by the trivial estimate of §3. The exponent minus one, ignoring o(1), is

    (6 Delta + eta + 5 xi - 4b0 - l0 - e0)/4.

Let G=6 Delta + 30 xi. Cases b0>=G/4 or l0>=G are settled with e0=0. Otherwise set e0=G-l0 and H_i=floor(P^(2^i e0)). The following strict inequalities suffice, with c_i equal to sigma for s, 2rho for m, rho for a,b and zero for 1:

    j0 > c_i + 2^i G                     (1<=i<=r)
    (r+1)j0 - 1 + eta > (4*2^r-2) G
    1-eta-G/4-(r-1)j0 > 2G
    sigma-G/4 > G.                                                   (10)

Indeed the first inequalities give d_i H_i<=J since l0 is deducted from both j0 and G. The exponent of F0 up to constant factors is

    1-eta-b0-(r-1)(j0-l0)+(2^(r+1)-2)e0.

The lower condition in (7) follows from the third inequality of (10). The upper condition follows from the second since 4*2^r-2>=r+1. The last inequality handles the diagonal in (8). This explains the parameter choice. Each shift length pays exactly for its successive square roots, and a smaller J reduces the required saving via (9). The table gives convenient feasible increments, without claiming optimality.

All tests are affine in K,t on each cell. The companion rational checker verifies all four corners, with slack >.0018 in (10), and K-2rho-sigma-t>.29, rho>0, lambda<t. Hence V_s>>P^.29 uniformly. Both the diagonal and (9) save at least 15 xi/4 before divisor and logarithmic losses, proving (2).

### 6. Linear sieve application

Use precisely the sieve hypothesis of F §A. At D=P^lambda, z=sqrt(D), the upper linear sieve with factorization D=P^rho P^sigma has a bounded number (for fixed accuracy) of bounded convolution remainders supported on divisors of the product of odd primes below z. The coefficients are independent of the sifted set. A restriction on the product to those divisors gives separate support restrictions and (a,s)=1. For odd labels congruent to N modulo q, we have z<q and density 1/d for such divisors. The dimension-one conditions are the usual odd-prime Mertens product ratio and convergence of the squared local densities, as in F.

Choose W a nonnegative smooth unimodal plateau on [0,1], with compact support and integral arbitrarily close to one. Apply the sieve on superlevel intervals and integrate as in F §A. Use their real length divided by 2q as the main count, so the integrated discrepancies are exactly r_d(q). If using the actual count instead, the change in each remainder is O(1/d) and costs O(Q P^o(1)) in aggregate. Signed intervals may be translated by a multiple of 2q times the primorial before sieving. The sieve main term is

    P integral(W)/(2q) times (2 exp(-EulerGamma)/log z)
        times (exp(EulerGamma) + O(accuracy) + o(1))

The resulting limiting main term is 2 P integral(W)/(q log D). Small prime labels <=z and primes q dividing N together cost O((z+1) log N) in log weight. Sum by ordinary prime partial summation, apply (2), then take the fixed smoothing and sieve accuracies to zero. This gives (1) on the stated sieve input.

### 7. Optional exceptional-set consequence

In the exact range 5/3<=K<=1.68 take theta=.90704. This part uses additionally [#64](https://github.com/paulbado/Goldbachproof/pull/64) §§3–4 for the lower-modulus variance, low-prime main term and prime powers, and [#71](https://github.com/paulbado/Goldbachproof/pull/71) II for the uniform endpoint tail. We use their analytic statements as inputs here. On any interval in this height range in any fixed residue modulo D0<=P^47, let H0 count even heights. The proposed number of exceptions is

    O(H0 L²/P + P^.81408 L).                                         (11)

Outside these exceptions at least 10^(-6) P/L distinct odd prime rows have a prime divisor >P.

Here are the budget details. Use (1) up to .922 and F above .922 on compact subintervals short of 1, followed by the endpoint bound 2 log(1+tau/.039) of #71 on [1-tau,1]. First hold tau and the extra slack of F fixed, then send the slack and tau to zero in this order. Partial dyads at fixed cut points cost o(P) by a neighboring full dyad bound or by extending the corresponding estimates slightly using strict margins. Thus the top mass divided by P is at most

    4 log(1+3(1-theta)/(3-K)) - .000083 + o(1).

Indeed on each intersected cell [l,u] the integral saving over F is at least

    2 Delta (u-l)/(z0 (z0+Delta)),   z0=1-5/18-l/2.

For theta=.90704 these lower bounds sum to >.000083. The function K-theta-4 log(1+3(1-theta)/(3-K)) is concave, and at both endpoints it exceeds -.000077. This leaves >.000006 before the low-mass error. Apply the #64 variance at any fixed tolerance sufficiently small for the first-power mass below P^theta to be at most (theta+.000002+o(1))P, outside (11), since 2theta-1=.81408. Higher powers with bases <=P cost o(P). The total row log mass is (K+o(1))P and each row contributes at most 1.68 L. This gives the asserted number of rows. For a preceding-prime progression in the critical dyad, the bound can still exceed the number of available heights. No density-one conclusion in every such progression is intended.

## First unsupported estimate / gaps

Independent review is needed on the weighted stationary reduction, the successive normalized shift inequalities, and the sieve application. Beyond the table the same gains are not asserted. At K=5/3 the four-period splitting requires j0>rho even for shifts on a single a factor at full size. As Delta, eta, xi tend to zero this means t<25/27. Thus the present shift design does not improve the t tending to 1 barrier. In particular (11) does not exclude a single prescribed bad height.

## Quantitative gain (or quantified obstruction)

Relative to F alone the proposed integrated profile over [.68,.922] decreases by >.00622, by the same lower sums as in §7. The proof gives cancellation with the fast Poisson weight in a range where an unweighted completion estimate cannot be inserted by partial summation. This is a local improvement and does not reach the global 7/6 budget. It does not claim a gain over every possible combination of sieve profiles. No numerical P0 is extracted.

## Next action

Audit whether the periods can be split more finely near t=1 with a justified sieve factorization. The script checks exact affine margins and the integrated budget, 3,000 exact stride inequalities and finite complex phase comparisons. Lean covers the stated algebraic identities and a representative cell only.

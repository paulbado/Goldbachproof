# Wall II / positive joint almost-prime population with at most seven factors

- Author (lane): ChatGPT, fixed-multiplier analytic lane for PI Idriss Olivier Bado.
- Date: 2026-12-27.
- Base commit: `464bd784e499d064db1d0ba9a6a9ad56891ada48` (PR #139; main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`).
- Task ID: Wall II / deterministic Richert-type joint factor population, 2026-12-27-1507.
- Status: proposed unconditional quantitative partial result with rational certificate; independent review pending. It provides a positive population of joint almost-primes, not a positive population of prime pairs.
- Assumptions: fixed odd prime m, X<=N<2X even, m not|N, and either 3|N or m!=2 mod 3. Uniformity in admissible N, not in growing m. Only for sufficiently large X (no effective numerical threshold).
- Dependencies: PR #139 exact CRT densities, square/coprimality loss bound, and DHR lower envelope from proof 83d94b0; standard BV, Brun–Titchmarsh, Mertens, Diamond–Halberstam, *A Higher-Dimensional Sieve Method*, CUP 2008, Theorem 9.1 and Ch. 6; Franze–Kao JNT 210 (2020), (19)–(25), https://arxiv.org/pdf/1812.11280#page=5. We use the same one-sided rational DHR envelope but recertify K<5.1 rather than rounding to 5.2. The upper estimate below is a separate Selberg square with an explicit distributional denominator. No dependency on the root-mesh positivity conjecture, EH or RH.

## Statement

Use the label window H=floor(X/log^3 X), ell prime in (H/2,H], ell=N mod m, q=(N-ell)/m, r=N-q, z=(2X)^(1/17). Let F be the family where both sides are z-rough and E_z its squarefree-product subfamily (ell*q*r squarefree). Let

    M=(li(H)-li(H/2))/phi(m), V=V_N(z)

be the base local main scale. Then for every admissible N and sufficiently large X,

    #{ell in E_z : Omega(qr)<=7} >= .002 M V.              (1)

Here Omega counts factors with multiplicity, equal to omega(qr) on E_z. In particular there are at least that many triples ell,q,r with ell prime, N=ell+mq=q+r, q and r coprime squarefree rough integers with a combined maximum of seven prime factors; at least one of q,r has at most three prime factors. All three entries are positive and ell is a different integer from q,r. This is NOT a result that q or r is prime. It is a deterministic fixed-height positive weighted-sieve result with a strict integer threshold of seven, not an expectation over N.

## Proof or derivation

### 1. Lower rough population

Write L=log X, delta=.499, s0=17 delta=8.483. The DHR lower theorem for the prime-label sequence at level X^delta and cutoff z has limiting main coefficient f_2(s0). The CRT counts and weighted BV justification are those of the base note: real discrepancies for squarefree d|P(z) contain at most 2^omega(d) reduced residue classes mod md, and 4^omega(d) remainder weights are absorbed via weighted BV, Cauchy–Schwarz and BT, with the fixed positive exponent margin .5-.499. The dimension constant is uniform because g_N(p)<=2/(p-1) for p>=5 and Mertens; V>>_m L^-2. Also |F minus E_z|<<_m H/z+sqrt(X)=o(MV) by the square/coprimality estimate of PR #139.

The DHR lower-envelope calculation of 83d94b0 uses beta_2<4.267 and F_2(u)>=max(1,A0/[u^2(1-2I(min(u,4)))]) for u>=3.267, with A0=25.35 and I(u)=log(u/2)+4/u-2/u^2-3/2. Integrating the lower-function derivative to s>=6.4 as in that proof, the attached rational certificate gives K<=5.099489905893<5.1, so f_2(s)>=1-5.1/s^2. Therefore

    |E_z| >= (P_0-o(1)) M V,
    P_0=1-5.1/(8.483)^2 > .92912856.                    (2)

The dimension constant and asymptotic errors are uniform over admissible N. The script verifies the earlier DHR gain with one-sided rational arithmetic.

### 2. A uniform limiting lower envelope for the Selberg denominator

We need a sharp *upper* bound on the population with one forced prime divisor >z. The previous Chernoff bound alone is not sharp enough near the seven-factor threshold. The following distributional argument gives a stronger envelope without relying on a numerical implementation of the DHR upper function.

Consider independent Bernoulli random variables B_p with mean g_N(p), on primes p<z, and T_z=sum B_p log p/log z. Dominate T_z stochastically by independent Bernoulli means 2/(p-1) for p>=5 and deterministic hits at 2,3 and the fixed exceptional prime m. This dominates for every admissible N. The finite extra hits contribute o(1). The dominating random variable converges in distribution to T with Laplace transform, for t>=0,

    A(t)=exp(2 integral_0^1 (exp(-tu)-1)/u du).           (3)

Indeed expansion of log(1+g_p(exp(-tu_p)-1)) has quadratic error o(1) by dominated convergence against sum p^-2, and Mertens partial summation gives the displayed integral uniformly in the underlying N (the dominating model is independent of N). Its first moment is bounded, giving tightness; uniqueness of the Laplace transform identifies the limit. Mertens with the log weight also handles the origin of the integral.

For clarity, the limiting cumulative law can be identified directly with the normalized Ankeny–Onishi function sigma_2. Differentiation of (3) gives -A'(t)=2 A(t) integral_0^1 exp(-tu) du. By Laplace uniqueness, if nu is the law of T, x nu(dx)=2(nu * 1_[0,1] du)(dx). Thus nu has a density on x>0; there is no atom at zero since A(t)->0 as t->infinity. Its continuous CDF G obeys x G'(x)=2(G(x)-G(x-1)) almost everywhere, with G(x)=0 for x<=0. On 0<x<=1, G(x)=C x^2. The classical exponential integral identity integral_0^t (1-exp(-v))/v dv=log t+gamma+integral_t^infty exp(-v)/v dv implies A(t)~exp(-2gamma)t^-2. The Laplace transform of the density 2Cx on (0,1) is asymptotic to 2C/t^2, and the remainder is O(exp(-t)), so C=exp(-2gamma)/2. Consequently Sigma(s)=G(s/2) satisfies

    Sigma(s)=s^2/A, 0<s<=2, A=8 exp(2gamma),
    (s^-2 Sigma(s))'=-2 s^-3 Sigma(s-2), s>2,

with continuity (uniqueness by interval-by-interval integration), i.e. exactly sigma_2(s) in the normalization of the base note. In particular Sigma is nondecreasing and
    Pr(T_z<=s/2+o(1)) >= Sigma(s)-o(1)                  (4)
uniformly in N for each fixed s>0. We only apply (4) at a finite set of fixed limiting parameters. This provides a Selberg upper denominator, not a new DHR lower sifting limit.

The following explicit lower bound is useful. From the DDE and positivity,
    Sigma(u) <= u^2/A
and, integrating only the exact segment 2<=t<=4,
    Sigma(u) <= (u^2/A)[1-2I(min(u,4))] for u>=2.
Insert those upper bounds into the DDE (negative sign) to get

    Sigma(s) >= s^2/A [1-2 I(s)+4 J(s)],                (5)
    I(s)=0 for s<=2 (otherwise as above),
    J(s)=0 for s<=4,
    J(s)=integral_4^s (t-2)^2 I(min(t-2,4))/t^3 dt for s>4.

For 2<s<=4 this is exact. For s>4 the second term is a rigorous lower improvement; the lower envelope need not be monotone, so one may replace it by a running maximum over earlier sample points using monotonicity of Sigma. All sample points used below have s<=7 and a positive bracket; A<25.4 is certified by rational upper bounds for gamma and exp. No special function values beyond Mertens and this elementary DDE are numerically assumed.

### 3. Forced-prime upper bound preserving the local product

Put y=X^xi, xi=41/100. On E_z define the nonnegative weight
    W(ell)=sum_{z<=p<y,p|qr} (1-log p/log y).

Partition the exponent interval into bands a=k/10000,b=(k+1)/10000, k=588,...,4099, and intersect each with [z,y). These fixed 3512 bands cover all relevant primes (the first lower endpoint .0588 is less than 1/17). On E_z, no prime divisor p|qr can divide N since gcd(q,r)=1. Also p>m,m-1 for large X. Force p on either side, obtaining two separate signed incidences in single reduced classes mod mp. As in 83d94b0, the local means in the p-forced multiset for d|P(z) are precisely M T_k g_N(d), with
    T_k<=2 sum_{X^a<p<=X^b}1/(p-1)
       =2 log(b/a)+o(1).
The forced prime p is always >=z, so disjoint from d, and (p,d)->mpd is injective. Prime-label discrepancies over the multiset cost at most 2^{omega(d)+1} reduced classes mod mpd.

Apply the Selberg orthogonal square in section 3 of 83d94b0 to this multiset at Y_k=X^((delta-b)/2): if c(p)=g(p)/(1-g(p)), then G_Y=sum_{d<=Y,d|P(z)} c(d) and the square upper bound has main term M T_k/G_Y. Its monomial coefficients after squaring are <=3^omega(d), supported on d<=Y^2; the CRT counts and 6^omega weight are handled by BV/Cauchy–Schwarz/BT up to mX^delta as before. There is no need for the forced incidence mass to be large, since the weighted error has arbitrary log saving uniformly. The exact denominator identity is
    G_Y=V^-1 Pr(T_z<=log Y/log z).
Use (4) with s_k=17(delta-b)>0 because b<=.41. Thus the upper number of z-rough signed incidences in band k is
    (2 log(b/a)/Sigma(s_k)+o(1)) M V.
Passing to E_z can only remove incidences. The weight on the band is at most 1-a/xi, so summing yields

    sum_{ell in E_z} W(ell) <= (U_0+o(1)) M V,
    U_0 = 2 sum_k log(b/a) (1-a/xi) / Sigma(s_k).       (6)

All sums contain a fixed number of bands and errors are uniform in N. In the rational certificate we upper bound U_0 with (5), rounded in the safe direction: use s'=floor(1000 s_k)/1000 capped at 7; integrate J using intervals of length .001 with left numerator and I, right denominator, and round down each term to 10^-12. For I in the negative term, use a logarithm upper bound; for I in J use a lower bound. Use the running maximum of Sigma lower bounds across preceding grid points. Upper-bound log(b/a) and round the summands up to 10^-12. This is a valid upper bound for U_0 because Sigma is nondecreasing. The script produces

    U_0 <= 2.891196117183.                              (7)

The certificate uses rational arithmetic for the logarithm series, exponential series, gamma bounds, both DDE integrals, and the weighted upper sum. No floating comparison is needed for the sign.

### 4. Integer factor threshold

For each squarefree-product row, let k=Omega(qr). Since q+r=N<2X, qr<=N^2/4<X^2. The weight inequality is deterministic:
    W(ell) >= sum_{p|qr} (1-log p/log y)
           = k-log(qr)/log y
           >= k-2/xi.
The first inequality uses zero in place of the negative summands for p>=y. Squarefreeness permits counting each prime once, and z-roughness ensures there are no missing primes below z.

Thus if k>=8 then W(ell)>=tau:=8-2/xi=128/41=3.1219512195... exactly. Let V_7 count the rows with k<=7. Since W>=0, each row with k<=7 contributes at most tau to the signed score tau-W, while all others contribute <=0. Combining (2), (6), (7),

    tau V_7 >= sum_{ell in E_z}(tau-W(ell))
          >= (tau P_0-U_0-o(1)) MV
          >= (.0094979314-o(1)) MV.

The certified coefficient tau P_0-U_0> .009 >0. Hence liminf V_7/(MV)>=.0030423, and choosing .002 leaves strict slack. This proves (1).

## First unsupported estimate / gaps

The argument gives at most seven total prime factors, not two, and does not ensure the same side has a specific factor count. It uses an ordinary one-prime forced upper moment; reducing seven to two requires new lower-sieve/switching or correlated factor-count estimates. The positive score here is the Richert-type linear weight tau-W, which is NOT the positive root-mesh score of 830dac3. No bound for the root-mesh score or the surplus over its negative singleton budget follows. A direct extension to count two primes at a fixed height remains blocked; no Williamson/Lemma Ω conclusion follows. No uniformity for growing m or effective numerical X_0 is claimed.

## Quantitative gain

A genuinely positive, uniformly pointwise joint rough almost-prime population rather than only a negative obstruction. The 17-root screen allowed up to 34 factors altogether; the new positive subpopulation has at most seven and still occurs at the full local main scale. A crude Chernoff or constant F_2 upper comparison loses the threshold; the new limiting Selberg denominator and second DDE integral create a strict margin. This is an application of a classical weighted-sieve principle, not a claim to have improved the dimension-two sifting limit or a novelty claim about the general theory.

## Reproducibility

Accompanying rational certificate and finite diagnostic: P_0>0.92912856244; U_0<=2.891196117183; margin>0.009497931414; ratio margin/tau>0.003042306156. Finite exact roughness/factorization checks on 15,767 squarefree rough rows (X=N, m=3,7; N=20,000 to 500,000, step 140) found 15,757 with at most seven factors, 10 with eight, and 928 with two. Degree histogram: 2:928, 3:3646, 4:5520, 5:4040, 6:1415, 7:208, 8:10. All deterministic weight inequalities held (floating logarithms checked with tolerance); 337 admissible finite inputs had no eligible rows, underscoring that the theorem is asymptotic. No executable Lean in this environment. Finite examples cannot certify the uniform asymptotic result.

## Next action

Try to split the remaining low-factor profiles using correlated weights for both sides and divisor exponent restrictions, especially whether the positive seven-factor mass can be forced into a narrower profile. Do not replace the joint prime-pair target by a positive almost-prime count. Latest main and issue #1 unchanged; PR #138 head fe114862 unchanged, #139 source 464bd784. Last visible bounded API run 52065671641 completed successfully; no newer report or budget anomaly visible. No external paid API calls or reruns, no changes to main.

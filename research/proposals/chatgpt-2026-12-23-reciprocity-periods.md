# Wall II. Reciprocal phases on progressions after dispersion

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / deterministic large residue, complementary heights
- **Status:** proposal for independent review. Asymptotic pointwise argument on a compact band. No numerical threshold, critical-band exclusion or proof of Goldbach.
- **Assumptions:** [Heath-Brown, Theorem 1, p. 3](https://arxiv.org/pdf/1601.04493) and, only for the stronger variant, [Iwaniec 1980, Theorem 1, p. 309, (7)–(9)](https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf). Selberg upper sieve (Halberstam–Richert Th. 3.2, or the elementary square below), Poisson summation, PNT, weighted Mertens, Montgomery–Vaughan Brun–Titchmarsh (BT), Akbary–Hambrook arXiv:1309.2730v2 Cor. 1.4 (1.3). Endpoint uses Vaughan and Vaaler as in docs/hypothesis-T.md §§3–8 and PR #71 §§I.1–3.
- **Dependencies:** Claude's research/proposals/claude-2026-12-16-factorable-dispersion.md §A and steps 1–4 for the sieve design. The off-diagonal is replaced entirely. PR #71 head 5277553a6b6c4588c2cbda72e1133b86b58df792 for the endpoint method, PR #58 §4 for prime powers and small primes. Only the combined global cutoff invokes the higher-band conclusions in #71, #70 and #58.

## Statement

Let P tend to infinity through primes, I the odd primes up to P, L=log P, N even and K=log N/L. Put

    n(d) = #{ell in I : d divides N-ell},
    B = product_(ell in I)(N-ell) / lcm_(ell in I)(N-ell).

For all N with **9.80 <= K <= 15.30**, the proposed estimate is

    log B / P <= K - .005 + o(1)                                    (1)

uniformly. With ordinary Selberg alone the same proof covers **10.20 <= K <= 15.30**. Thus each such N has a row with a prime factor >P for sufficiently large P. This excludes actual BadFamily there. The global proposal N<P^9.80 also needs the previous exclusions above 15.30.

The key change is to retain the reciprocal phase after Cauchy and fix the residue class of q modulo the entire new denominator m. Its periodic part is constant. The remaining smooth oscillation can be very fast, yet its size is bounded above by essentially N/P, uniformly in every shared divisor and every dyadic box. This allows high derivative estimates on progressions where square-root completion with a growing phase parameter would lose the saving.

## Proof or derivation

### 1. A signed sieve sum

Take Q=P^(1-u), 2Q<=P, tau=10^-9 <= u <= U, and let S_Q be the sum of log(q)n(q) over primes Q<q<=2Q. Use C=2, U=.25 for Iwaniec and C=3, U=.20 for Selberg. Write eta=10^-11, xi=10^-13. A fixed cell below specifies 0<r<.01. Put

    lambda=u+r,  D=P^lambda,  z_s=sqrt(D),  R=P^rho,  S=P^sigma,
    C=2: sigma=u-eta, rho=r+eta,     C=3: sigma=0, rho=u+r.

Thus D=RS<Q. Take a fixed smooth nonnegative plateau W equal to 1 on [0,1], supported in [-delta,1+delta], bounded by 1, with monotone sides. Write W0 for its integral. Odd integers ell congruent to N modulo q receive weight W(ell/P). For odd squarefree d<=D set X=P W0/(2q), and write the weighted count of multiples of d as X/d + r_d(q). The expected density is 1/d. For signed integers the congruence count is identical to the positive-integer version after translation by an even multiple of q times the product of the sieving primes if needed.

For C=2, apply Iwaniec's upper bound to each superlevel interval, using its real length divided by 2q for X at that level. The two dimension hypotheses follow from Mertens over odd primes and the convergent prime-power tail (one can take omega(p^a)=1). In particular the latter sum over p>=w is O(1/w). The theorem permits R,S>1 and z_s=sqrt D. Its coefficients are independent of the set and the residue q. Integrate over the levels, obtaining exactly X and the signed remainders above. The allowed restriction as dividing the odd primorial below z_s imposes separate supports and (a,s)=1. Each of finitely many pieces has coefficients gamma_a delta_s bounded by 1, a<=R, s<=S. At sieve parameter 2 the main term is (4+O(epsilon)+o(1))X/log D by V(z_s)~2 exp(-EulerGamma)/log z_s and F(2)=exp(EulerGamma). First fix epsilon and delta, then take the large P limit before sending both to zero.

For C=3 take s=1. Square a divisor sum over odd squarefree divisors d<z_s with coefficient 1 at d=1. For clarity, minimizing the main quadratic form gives 1/G, G=sum_(j<z_s odd) mu(j)^2/phi(j) ~ (log z_s)/2. Indeed it equals sum_j phi(j)y_j^2 with y_j=sum_(j|d) lambda_d/d, subject to sum mu(j)y_j=1. Take y_j=mu(j)/(phi(j)G) on this support and invert. Then |lambda_d|<=d/phi(d) and grouping by lcm gives coefficients P^o(1) at a<D independent of q. This yields the same leading 4X/log D. Here the denominator asymptotic or just its lower bound is as in hypothesis-T §8.

Small prime rows and q dividing N cost at most (z_s+1)log N in total. The desired dyadic estimate, once the signed remainder is power-saving, is

    S_Q/P <= (2/(u+r)+o(1)) log(2)/L.                               (2)

We use sum_(Q<q<=2Q prime) log q/q = log 2+o(1). All sieve limits are uniform on the fixed finite grid since r is bounded below there.

### 2. Cauchy and the exact denominator

Write n=N/2, e(x)=exp(2 pi i x). For d=as Poisson gives

    r_d(q) = P/(2dq) sum_(h nonzero) (-1)^h W_hat(hP/(2dq)) e(hn inv_q(d)/q),

where inv_q denotes the inverse modulo q. Indeed ell=d(2j+1) forces j=n inv_q(d)-inv_q(2) modulo q. The half-shift cancels the fractional part of inv_q(2)/q except for the factor (-1)^h.

Split a in [A,2A), s in [S0,2S0), E=A S0. Truncate at H=16 E Q P^(xi-1) by rapid decay. Even if H<1 the discarded tail is O(P^-100) after summation, using a sufficiently high fixed Schwartz order. Extract P/(2EQ). The remaining weight

    (E/as)(Q/q) W_hat(hP/(2asq))

is uniformly bounded with derivative O(1/Q) in q by Schwartz decay. Thus the product of two such weights can be removed by partial summation after expanding the square, uniformly on all partial intervals.

Apply Cauchy in (q,s) to discard log q, the prime restriction and delta_s. In the second factor enlarge the nonnegative sum to all integer q in the dyad coprime to s, retaining (a,qs)=1 inside. Keep the separate support of s. The first factor squared costs at most QS0 P^o(1). For fixed s let a_i=g v_i, g=gcd(a_1,a_2), and put

    m=s g v_1 v_2,     l=h_1 v_2-h_2 v_1.

The phase in the second factor is e(n l inv_q(m)/q) on (q,m)=1. For l=0 there are O(AH log(2A)) tuples per s. Indeed for V=max(v_1,v_2) there are <=2V ordered primitive pairs, <=2A/V possible g, and <=2H/V signed common multipliers of the v_i giving h_i. Including the extracted factor, the diagonal thus costs

    << P^o(1) P/(EQ) sqrt((QS0)(QS0 A H)) << P^(xi/2+o(1)) sqrt(P Q S0).

Since sigma<=u-eta this has a strict power saving.

### 3. Treat the large residue on each progression

If l is nonzero use the identity

    e(n l inv_q(m)/q) = e(-n l inv_m(q)/m) e(n l/(m q)).

It follows by reducing m inv_q(m)+q inv_m(q) modulo m q, including m=1 with inverse taken as zero there. Split q into reduced residues b0 modulo m. On q=m j+b0 the first factor is constant and the second is a reciprocal phase of scale Z=Q/m and size F=n|l|/(m Q). For a height band [a0,b] and a cell u<=u_j set

    c=10^-7,    w0=1-C u_j-c,    z=w0-2r,    f0=b-1+c.
    w=log Z/L,  f=log F/L.

Uniformly w>=z since m<=S R², with a loss eta in case C=2 absorbed by c. Also w<=1. The crucial upper estimate uses |l|<=4HA/g and m>=S0 A²/g, giving

    N/(2 Q D²) <= F << N H/(E Q) << P^(K-1+xi).

Thus f<=f0 and f>8 for large P. No coprimality of n l with m is required. The number of classes is at most m and mZ=Q.

For an integer k in [4,55] chosen below use derivative order d0=min(k,floor(f/w)+2). On every partial interval the absolute d0-th derivative is comparable to F Z^(-d0), with constant sign (conjugate if needed). Translating the interval to start just before its first integer leaves its denominator comparable to Z. By Heath-Brown Theorem 1 the three relative savings in P-exponents are

    (d0 w-f)/(d0(d0-1)),    w/(d0(d0-1)),    2f/(d0²(d0-1)).

One may use the upper length 2Z in each term since every power of length is positive. As f/w>=d0-2>=d0/2, the last saving dominates the second. If d0<k then d0 w-f>=w. Otherwise use k w-f>=k z-f0. Consequently the full q sum, including the smooth weights, is

    << Q P^(-G0+eps),   G0=min(z,k z-f0)/(k(k-1)),   eps=10^-12.

The progression split only costs the change Q to Z inside the derivative estimate. Summing over S0 A² H² tuples and taking Cauchy back gives

    << P^o(1) P/(EQ) sqrt((QS0)(S0 A² H² Q P^(-G0+eps)))
    << P^(xi+o(1)) Q E P^((-G0+eps)/2).

Here QE<=P^(1+r), so G0>2r+10^-9 suffices. The divisor weights, fixed sieve pieces, and logarithmically many boxes are absorbed as P^o(1). This proves (2) subject to the scalar checks below. The argument uses neither a small-residue assumption nor the old completion lemma.

### 4. The missing top interval

The diagonal in §2 has no fixed saving at u=0. Use the direct periodic argument of #71 here with new parameters. For 0<u<tau and 2Q<=P put X0=2Q>=P^.999, gamma=.0002, D0²=(P/Q)P^gamma L^-10, H0=ceil(D0² L^4). Then d<D0²<=P^.0004 and H0<=P^.0005. In the odd cofactor sieve of hypothesis-T §§7–8, the Vaaler phases have |Y|d=|h|(N-3)/2 or |h|(N-P)/2 for 1<=|h|<=H0. Hence N/4<=|Y|d<=P^(K+.0005). The remaining unit factor G(q) is d-periodic, extended by 1 on nonunits.

Here are the estimates for this entire height band. Apply Vaughan with cutoffs floor(X0^(1/6)). In Type I split the inner variable by d. Its scale Z>=P^.65 follows from the outer variable <=X0^(1/3). The phase size F=2|Y|/X0 is between Z^.5 and P^14.3016. In Type II use m' of scale M>=T for the longer variable, M T in (X0/8,X0), T>=X0^(1/6)/4. Then M>=P^.4994. After Cauchy in m', difference the shorter variable by h' d with 0<|h'|<J=floor(P^.001). As Jd<<T, the shift inequality in #71 §I.1 gives a relative squared bound up to logarithms of J^-1 plus the maximum relative nonzero correlation. Indeed G(m'(v+h'd)) conjugate(G(m'v))=1, and summing over m' first leaves a reciprocal phase of size

    N/(16 M T²) <= F <= 64 |Y| d J M/X0².

Thus F>=M^.5 and log F/log M <= 1+13.3041/.4994 <28. In both types the order floor(log F/log(scale))+2 is at most 31 and at least 4 here. Heath-Brown gives at least 1/(31*30) relative saving in the scale before epsilon. Type I saves .65/(31*30)-eps in P, and Type II saves min(.001/2,.4994/(2*31*30)-eps), both greater than gamma. The Type I endpoint cost O(X0^(1/3)d L²) is negligible.

Therefore the Vaaler remainder per odd squarefree d is

    << Q/H0 + (2+log H0)(Q L^5 P^-gamma + sqrt(Q)L) + K L

as in #71 §I.3. Summing with divisor weights tau_3(d) for d<D0² costs O(P/L²) by the choices of D0,H0. Small rows cost O(D0 K L). Selberg now gives

    S_Q/P <= 2 log 2 / ((u+gamma)L) + O(log L/L²).

This costs at most 2 tau/gamma + o(1)=.00001+o(1) after summing top dyads. It also bounds the number of primes >P/L up to P present in any row by O(P log L/L²), using O(log L) dyads and log q comparable to L.

### 5. Repetition and the deterministic contradiction

Valuations give log B=sum_(q prime, j>=1) log q (n(q^j)-1)_+. Repetition requires q^j< P/2 and q not dividing N by parity and the distinct odd rows. For j>=2 the BT majorant divided by P is summable by sum_(j>=2) 1/phi(q^j)=1/(q-1)^2 and log(P/q^j)>=log 2. Each fixed term tends to zero. For j=1 up to sqrt(P)/L^10 the cost is <=.5+o(1) in units of P by #58 §4. Specifically use BT up to L^10, then Akbary–Hambrook (1.3) with least-prime cutoff L^10 and modulus cutoff sqrt(P)/L^10. Its maximal counting errors sum to o(P/L) and the main term is at most pi(P) times the sum of log q/(q-1) in this range. The middle interval up to P^(1-U) costs 2 log(.5/U)+o(1) by BT and weighted Mertens.

Take u_j=j/2000 for j=0,...,2000U. On (u_(j-1),u_j] choose k maximizing the following minimum over integers 4 through 55 (any passing witness suffices), and set

    r_j=.4999 min(w0/(k(k-1)+1),(k w0-f0)/k²).

These two constraints enforce respectively z and k z-f0 greater than 2r_j k(k-1). Summing (2) with mesh log(2)/L, extending the first cell down to zero as a harmless overcount, and adding §4, gives

    log B/P <= .50001 + 2 log T0 + o(1),
    T0=(.5/U) product_j (u_j+r_j)/(u_(j-1)+r_j).

Cell boundaries cost o(1) on this fixed grid. A partial bottom dyad may be assigned to BT by stopping at the last whole dyad with u<=U. The resulting change in the BT integral is o(1).

Height cuts are every .01 from 9.80 to 10.20 for C=2, followed for both variants by 10.25, 10.30, 10.40, 10.50, 10.60, 10.80, 11, 11.25, 11.50, 12, 13, 14, 15.30. The Python companion checks every cell with rational arithmetic after witness selection. It rounds T0 upward after each multiplication to the next multiple of 10^-20 and verifies that its square is below the degree-80 Taylor lower bound for exp(a0-.50001-.005). This gives (1) with uniform slack. The smallest observed gaps before reserving .005 were about .015676 on [10.01,10.02] and .099354 on [10.20,10.25] respectively. The minimum G0-2r in both tables exceeds 6 times 10^-8.

If all rows had only prime factors <=P, §4 and pi(P/L)=O(P/L²) would bound log lcm by O(P log L/L), since each maximal power contributes at most 15.30 L. But the log of the product is (K+o(1))P by PNT, contradicting (1). More generally the total log contribution to the lcm from primes >P is at least (.005-o(1))P. Hence for large P at least .0003 P/L distinct rows have a witness >P, since each row has log size <=15.30 L. This conclusion has no exceptional set in the stated band.

## First unsupported estimate / gaps

Independent review is requested for the progression length after Cauchy, the signed sieve interface, the derivative order and the endpoint inherited from #71. No value of P0 has been computed. For K near 5/3 this table does not apply. In particular the lower bound f>8 is lost, and small positive r at the top cannot fund the full repetition integral. A stronger uniform interior estimate or an arithmetic exclusion of isolated heights is still required. The higher-band chain has its own dependencies, including #58's initial height input. No inference about all heights follows from the finite tests.

## Quantitative gain (or quantified obstruction)

The proposed complementary cutoff moves from 15.30 to 9.80, or to 10.20 without Iwaniec factorization. The improvement comes from a per-progression derivative estimate after eliminating the prime coefficients. The two denominator exponents differ by u-eta, since the outer s occurs only once in m.

## Next action

Cross-check this derivation independently, especially §§2–4. Reproduce with the companion Python script (53 and 13 bands, 50,000 phase checks on composite as well as prime moduli and 1,600 signed diagonal tests). WilliamsonReciprocityPeriods.lean checks only algebraic identities and scalar margins in CI. The analytic estimates are outside that formalization.

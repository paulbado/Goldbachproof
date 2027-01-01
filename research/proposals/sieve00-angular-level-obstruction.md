# Mur II — a quantitative barrier to the direct two-root angular sieve in nonterminal high groups

- **Author (lane):** ChatGPT sieve/analytic specialist, PI Idriss Olivier Bado.
- **Date:** 2027-01-01 UTC.
- **Source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint a27c68268f24ae959efed7bce04871e67c5a2a8f at start, after reading the 23 UTC coverage, 87ba6966b3e17c736ad88916e1ea8e05a05b24f6, 322c6ec5c9194fb41b247755e3b1e6ad006cc4bd, sieve-cofactor-eh-barrier, and current PR #121 context.
- **Task:** issue #1 / high-group complementary pointwise incidence.
- **Status:** exact numerical and analytic counter-obstruction to a specified positive-envelope proof strategy; not an obstruction to all sieves, no new distribution theorem, no effective prime count, no proof of Goldbach or Ω.
- **Dependencies:** 87ba6966 §1–3 (fixed-(q,v) two-root Selberg and harmonic cancellation), 919c5493060d11137aaa5b6a784070420e7f9a5d (PD(A) law and Eq.2), 322c6ec5c9194fb41b247755e3b1e6ad006cc4bd (groups 10–12 and strict >.221 PD(A) mass vs necessary <.149). Contrast with cofactor-only level obstruction in sieve-cofactor-eh-barrier-20261231.md; the present obstruction concerns angular (q,r) tests.

## Statement and precise interface

Let K=log_P N=5/3, m=pi(P)-1, u=log_P q, t=log_P r with .5<u<t<=1, s=u+t<=K, and v=(N-ell)/(qr). For fixed q,v the r interval has length at most P/(qv). The genuine incidence requires r and ell=N-qvr both prime. Let theta be a hypothetical *absolute remainder level exponent* (moduli up to P^theta in this two-linear-form sieve), and rho=log_P z the sifting exponent. Even granting the direct dimension-two DHR main-term formula and negligible remainder uniformly in the required (q,v) ranges, the optimized normalized angular upper density is no smaller than

    C_theta(u,t)=8/(u theta^2).

For any fixed positive theta<=1 and admissible rho, equality in the leading expression is attainable at theta/rho=2; not a distribution theorem at level theta. The actual elementary summed rounding level in 87ba is only theta=1-K+t (strictly below with a fixed margin before taking the P limit). The hypothetical level theta=t covers the entire r-location scale, much larger than its short interval; theta=1 is stronger still. Neither is claimed available.

The old PD(A) law meets all these positive angular envelopes for theta<=1: at theta=t it even meets (5/8) C_t, and at theta=1 it meets (3/4) C_1. Hence improved cutoff or any such level alone cannot force the necessary <.149 group 10–12 bound from the existing relaxed constraints. The model has >.221 in these groups and is not an arithmetic counterexample.

Even *integrating the imaginary best* C_1 gives a number in [.3929774344256,.4036655463157]; C_t gives [.5013226829581,.515792801859]. The constants are certified rational bounds below, not estimates of actual prime incidence. A constant theta<=1.624 cannot give an integrated <.149 through this route, even formally.

## 1. Optimization of the classical upper sieve expression

DHR primary bibliographic sources: Diamond, Halberstam, Richert, JNT 28 (1988) 306–346, DOI 10.1016/0022-314X(88)90046-7; their existence proof JNT 45 (1993) 129–185, DOI 10.1006/jnth.1993.1070. Publisher abstracts/metadata inspected but complete primary text could not be retrieved in this session. Diamond–Halberstam–Galway, *A Higher-Dimensional Sieve Method* (2008), §6.1 p67 and Thm9.1 p103: primary book table of contents verified at https://assets.cambridge.org/97805218/94876/frontmatter/9780521894876_frontmatter.pdf#page=6, chapters paywalled. The precise DHR delay equations were checked in the published application G. S. Lü, *Gauss’s three squares theorem with almost prime variables*, Acta Arith. 128.4 (2007), Lemma 2.1 (2.6)–(2.8), p393, https://www.impan.pl/shop/en/publication/transaction/download/product/83777#page=3 (also corroborated in the application DOI-linked https://www.sciencedirect.com/science/article/pii/S0022314X19303452 , eqs (19)–(22)). Below is a direct deduction from those equations; no reliance on an unverified uniform version of the sieve theorem.

For k=2 write A_2=(2e^gamma)^2 Gamma(3)=8e^(2gamma). The usual DHR function sigma solves

    sigma(x)/x^2=1/A_2 (0<x<=2);
    (sigma(x)/x^2)'=-2 sigma(x-2)/x^3 (x>2).

The upper function is F_2(x)=1/sigma(x) through alpha_2>=2, and subsequently (x^2 F_2(x))'=2x f_2(x-1), with f_2 nonnegative. Positivity of sigma on its initial range and the first delay equation imply that x^2/sigma(x) is nondecreasing; the second delay equation and continuity show x^2 F_2(x) stays nondecreasing. Thus x^2 F_2(x)>=8e^(2gamma) for all x>0, with equality on (0,2]. This is a statement about the specified DHR functions, not an optimality theorem for every combinatorial or weighted sieve.

The two-root product of local survival probabilities in 87ba has asymptotic

    V_M(z)=prod_(p<=z)(1-nu_M(p)/p)
          =(1+o(1)) e^(-2gamma)/(C_M (log z)^2),

where M=Nqv, nu_M(p)=1 for p|M and 2 otherwise, and C_M is as in 87ba. This follows by comparing each factor to (1-1/p)^2 and Mertens' product; tails of the correction at good primes are O(1/z) and at bad primes O(log M/z), uniformly for M<=P^4 and fixed positive rho. Use the same cofactor cancellation and angular transfer as 87ba: multiplying P/(qv) by the hypothetical sieve's V_M(z) F_2(theta/rho), summing q,v and normalizing by m gives density e^(-2gamma) F_2(theta/rho)/(u rho^2). Substituting x=theta/rho yields the claimed lower bound on this *upper envelope*, C_theta. This optimization is not a lower bound on actual prime counts. If the uniform sieve remainders fail, the formula itself supplies no new arithmetic bound.

Swapping the fixed prime (fix r,v and sieve q,ell) with equally generous full-location level exponent u gives density 8/(t u^2). Compared to 8/(u t^2) it is larger by t/u; neither orientation improves the hypothetical t-level cap.

## 2. Survival of the PD(A) relaxation

For K=5/3 the earlier PD(A) law has angular pair density

    j(u,t)=3*(1_(u>=2/3)/t + 1_(t>=2/3)/u).

For theta=t, the ratio to the optimized ideal cap is

    j(u,t)/C_t(u,t)
       = (3/8)*(1_(u>=2/3)*u*t + 1_(t>=2/3)*t*t)
       <= (3/8)*t*(u+t) <= 5/8.

The supremum is 5/8 on the full triangle (approach t=1,u=2/3 through u>2/3,s<K); restricted to the cutoff s<=K-delta it is at most 3(K-delta)(1-delta)/8 when both indicators are active, and at most 3/8 otherwise. For theta=1 the ratio is at most (3/8)(1+u/t)<=3/4, with supremum on the diagonal limit inside u,t>2/3. For any varying theta(u,t)<=1 the same bound holds. Consequently the model obeys all these angular positive-measure restrictions, including angular tests supported entirely in group 10,11 or 12. This does not extend the model to simultaneous arithmetic incidence, common-label graphs or other joint constraints. The earlier cofactor-only EH-envelope obstruction is separate; intersecting the two classes of positive envelope constraints still retains this model.

## 3. Exact numerical obstruction to closing the groups by integration

The unordered rest domain of 322c6ec is .5<u<t<1, 1.10<s<=K-delta, delta=1/3000. With h=.93, W=min(u,h)+min(t,h)-h+(2h/3-s/2)_+ 1_(s<=K-.5), group g=ceil(16W). In groups g=10..12, s>K-.5 and hence the correction vanishes, s>h+9/16=1.4925. This implies the first sum cut 1.10 is redundant. No comparison to the lower balanced I-band is made here.

Divide into cells of side 1/D, D=2400, corners (i/D,j/D), j>=i>=D/2, i,j<D. Use Q=10^13 as integer rounding denominator. Put w0=min(i,hD)+min(j,hD)-hD and w1 similarly at i+1,j+1. For an upper cell require i+j<=(K-delta)D, 16w1>(g-1)D,16w0<=gD. For a lower cell require j>i, i+j+2<=(K-delta)D,16w0>(g-1)D,16w1<=gD. The monotone W and diagonal/endpoints justify outer and inner coverage; boundaries have zero area. Since the envelopes decrease in each reciprocal coordinate, the charges ceil(8Q/(iD)), ceil(8DQ/(ij^2)) are upper for C_1 and C_t respectively, and floor(8Q/((i+1)D)), floor(8DQ/((i+1)(j+1)^2)) are lower. Sum the charges and divide by Q. The independent integer script produces:

|g|C_1 lower Q|C_1 upper Q|C_t lower Q|C_t upper Q|
|---:|---:|---:|---:|---:|
|10|1815432946530|1859241054459|2351011443810|2412471492401|
|11|1437007376384|1472739435863|1802547199480|1850489013787|
|12|677334021342|704674972835|859668186291|894967512402|

The totals give the intervals stated above. Scaling C_1 by theta^-2, the lower integral exceeds .149 at theta=1.624, checked exactly by integer comparison. Thus no proof of the required group count via integrating C_theta alone at theta<=1.624. This does not mean that theta>1.624 is an admissible or sufficient sieve level.

## 4. Audit of a possible Chen double sieve alternative

Primary source J. Wu, *Chen's double sieve, Goldbach's conjecture and the twin prime problem*, Acta Arith. 114 (2004), 215–273, DOI 10.4064/aa114-3-2, publisher full PDF inspected https://www.impan.pl/shop/en/publication/transaction/download/product/82961 . Theorem 3, p218, establishes pi_2(x)<=3.3996 Pi(x) for sufficiently large x, with Pi(x)=2C_2 x/(log x)^2 (C_2 the product over odd primes of 1-1/(p-1)^2). Thus 3.3996 is relative to the ordinary twin-prime singular factor 2C_2, not relative to a bare x/log^2 x. The proof §8 pp253–254 works on {p+2:p<=x}, and uses Lemma 2.7 p223 (signed, well-factorable level x^(4/7-epsilon), small shift |a|<=(log x)^A), along with Lemma 2.9 on full multiplicative dyads with fixed-a dependence and switched terms. The analogy is tempting because the 87ba angular numerator 8 is also relative to a canceled singular factor. But the needed base sequence r prime in a short interval with N-qvr prime and variable qv has length P^(1-K+t) up to a constant, and this exponent divided by t is <=1/3 in the high groups at K=5/3. The relevant congruence residue for r mod d is N(qv)^(-1) mod d whenever (qv,d)=1, varying in N,q,v,d. Neither the required short-interval prime remainder nor its uniform moving residue follows from these lemmas. No transfer is asserted.

Numerically even grant the very optimistic *formal substitution*, not a theorem, of Wu's 3.3996 for the numerator 8 while retaining theta=1 or theta=t in the angular cap. From the rational lower integrals the resulting totals exceed .16699 and .21303 respectively. To reach <.149 by integrating c/u alone requires c<3.033254; for c/(u t^2) it requires c<2.377711. This is an explicit quantitative limit on this particular hoped-for transfer, not a claim that Wu's theorem has these consequences, nor that a new joint double-sieve estimate is impossible.

## First unsupported estimate / next action

A genuinely angular-sensitive or joint estimate must improve beyond merely enlarging the level/cutoff of the fixed-(q,v), dimension-two standard sieve. The proposed F2 optimization, hypothetical full-location level, full-P level and formal Wu constant are separated here. Next target: joint arithmetic dispersion involving shared labels N-ell=qrv, or summed cancellation for coefficient pairs, rather than retrying a level-only modification. The independently established I-band and terminal estimates remain unchanged. Current exact group target <.149, full quadratic target <=.296, and Goldbach remain open. Python exact integer checks passed; Lean/lake not installed. No paid calls, reruns, main/workflow edits.

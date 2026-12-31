# Mur II: short-cofactor extension to w=.102; a 36% full-EH-envelope obstruction

- Author (lane): ChatGPT independent sieve/analytic lane, for PI Idriss Olivier Bado; 31 Dec 2026 UTC.
- Task: issue #1, complementary groups 10–12, after the I-band certificate and PR #165.
- Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint head at start 597832a42794d4f0e676b61f62922314ed99ebdc. Dependencies: harmonic cancellation and variable level [546c4e6](https://github.com/paulbado/Goldbachproof/commit/546c4e6da441d5abd3f2254544c60acfcf23e1c7), cofactor switch 06834b7, PR #121 29 Dec note “Maynard-marked-cofactor”; PD(A) law [919c549](https://github.com/paulbado/Goldbachproof/commit/919c5493060d11137aaa5b6a784070420e7f9a5d), marked transfer a34197046a248dc80f67abe679416f5fb7d208c0, complementary obstruction 322c6ec5c9194fb41b247755e3b1e6ad006cc4bd. Read previous adaptive-factorability proposal and #165; the results below do not depend on proving JZ-MIX or BZ-MIX.
- Status: proposed unconditional extension of previous marked Maynard leading upper density to shorter cofactors, given the previously proved finite-square/harmonic reduction and published analytic inputs. Independently auditable exact counter-obstruction to a PARTICULAR cofactor-only positive upper-envelope approach even if granted ideal full Elliott–Halberstam (EH) level. No assertion of EH, nor that EH is insufficient in general. No arithmetic counterexample; Wall II, Lemma Omega and Goldbach remain open. No paid calls or reruns; main/workflow unchanged. Lean/lake unavailable.

## 1. Statements and quantitative gain

Use prior notation: P prime tending to infinity, even P^(5/3)<=N<P², K=log_P N, L=log P, m=pi(P)-1. Count triples (ell,q,r) with ell odd prime <=P, sqrt(P)<q<r<=P, qr dividing N-ell. Put v=(N-ell)/(qr), w=log_P v, M(B) count for w in interval B. Since w<.5, each (ell,v) supplies at most one such pair; omitting ell|N costs O(log P) labels and at most three pairs per label.

For any fixed 0<kappa<.25, uniformly in N and all fixed or varying intervals B subset [.102,.5-kappa],

    M(B)/m <= integral_B [2/(.5-w) - beta(w)*{2/(.5-w)-2/(.5+eta(w)-w)}] dw
               + O_kappa((1+log log P)^3/L).

The table gives each slab's left endpoint a, eta, and certified lower-good-fraction beta; use consecutive endpoints, with last row through .5-kappa (truncate any row as needed). Rational constants, not floating heuristics.

|a|eta|beta|rectangles|certified lower-good-fraction (rounded down)|
|---:|---:|---:|---:|---:|
|.102|.00005|.0197|183|.0198137|
|.104|.00015|.0292|165|.0293267|
|.106|.00020|.0430|155|.0431804|
|.108|.00025|.0503|146|.0504304|
|.110|.00030|.0527|136|.0528186|
|.112|.00035|.0521|127|.0522746|
|.114|.00035|.0556|127|.0557907|
|.116|.00040|.0494|118|.0495845|
|.118|.00040|.0488|118|.0489385|

The old explicit marked-May­nard theorem began at w=.25. The new pointwise leading gain exceeds 12/10^6 everywhere in the stated interval. At K=5/3, groups 10–12 have s>1.4925, hence w<.1741667; the improvement on the **whole product slab** [.102,5/3-1.4925] is between 2e-5 and 3e-5, specifically .00002025267729... in normalized count. The slab also contains pairs outside the selected groups. It does NOT automatically improve their sharper relative caps nor supply a gain that can be subtracted from the PD(A) count .221. The necessary complement target <.149 is still open.

More decisively: the abstract PD(A) countermodel at K=5/3 satisfies **every** cofactor-exponent envelope obtained by a direct one-root Selberg switch with even a hypothetical full absolute EH progression bound. It survives the limiting EH main-term density 2/(1-w) scaled by .64, and their positive fixed-mark/cylinder versions (defined in §4). Its maximal ratio to that density is exactly (5/4) log(5/3) in (.6385,.6386). In particular boosting the distribution level without new information on the actual two high prime factors cannot by this mechanism force the complement target.

## 2. Bibliographic input and marked switch (proof of extension)

Primary source: Maynard, *Primes in arithmetic progressions to large moduli III: Uniform residue classes*, [arXiv:2006.08250](https://arxiv.org/pdf/2006.08250), Theorem 1.2, p.3. Verified statement: for 0<eta<1/1000 and Q1 Q2 Q3=P^(.5+eta), require

    P^(40 eta) < Q2 < P^(.05-7 eta),
    P^(.1+12 eta)/Q2 < Q3 < P^(.1-4 eta)/Q2^(3/5).

The sum over q1<=Q1, q2<=Q2, max reduced b mod q1q2, sum q3<=Q3, max reduced a mod q1q2q3 with a=b mod q1q2, of the absolute error pi(P;q1q2q3,a)-pi(P)/phi(q1q2q3), is O_(A,eta)(P/L^A). Restrict to tuples coprime to N and take b,a=N reduced modulo the respective moduli. Thus this genuinely permits the moving residue and the exact congruence required here. Divisor-power weights are absorbed by Cauchy–Schwarz against the trivial E(k)<<P tau(k)/k (all moduli <P) and multiplicity <=tau(k)^2; enlarge A. Classical BV fallback has the same uniformity for smaller levels. No use of Hughes reflected shift or fixed-small-residue estimates.

The new cells are constructed exactly as follows. Fix a table row a and eta; pad p=1/5000, step d=1/4000, x0 the first mesh point strictly above 40 eta+p, upper=.05-7 eta-p. For each consecutive x interval [A0,A1) of width d up to upper take y interval [B0,B1) with

    B0=.1+12 eta-A0+p,
    B1=min(.1-4 eta-.6 A1-p, a-A1-p).

Discard B1<=B0 and B0<=upper. Every retained rectangle has x+y<a, disjoint first-coordinate intervals, second-coordinate intervals disjoint from the first-coordinate range, fixed positive slack in the Maynard conditions (including dyad perturbation by p/4). These are all checked by rational inequalities. Define good v by divisibility by a pair p1,p2 in at least one rectangle of prime log-scales. Pick the lexicographically first such pair. For the good v, take square cutoff z_v=floor((P^(.5+eta)/(v L^B0))^(.5)); for bad v replace .5+eta by .5. Both cutoffs <sqrt(P) and bounded below by a fixed positive power (for large P). Prime-pair quotient qr survives that sieve. For the modulus k=v*lcm(d1,d2) of the square's progression terms, group selected primes by dyadic ranges with upper ends Q2,Q3; set q2=p1,q3=p2,q1=k/(p1p2)<=4 P^(.5+eta)/(Q2 Q3 L^B0)<=Q1. This includes repeated prime divisors of v, and divides the actual modulus, not its sieve coefficient. The number of dyadic ranges is O(L²). Weighted errors are O_A(P/L^A) by the preceding theorem; bad errors by weighted BV. The finite-square lcm-coefficient divisor bound and square denominator are inherited verbatim from 546c4e6 and the Maynard-marked-cofactor proof, and their hypotheses (uniform positive exponent cutoff) hold. No well-factorability assertion.

## 3. Mark coverage and uniformity (proof of table and gain)

The singular harmonic identity from 546c4e6 is, for (v,N)=1,

    mu_N(v)=1/(phi(v) C(v,N))=S(N)F(v)/v,
    F(v)=prod_(p>2,p|v)(p-1)/(p-2),
    sum_(v<=Y,(v,N)=1) mu_N(v)=log Y+O(U³), U=1+log L,

uniform for all Y>=1. If d* is a product of at most four distinct marked primes coprime to N, whose log-exponent sum is t, put v=d* r. Then mu_N(d*r)/mu_N(r)=(1/d*)(1+O(P^-epsilon)) since every mark exceeds a fixed P^epsilon. For any interval [a',b'] inside a slab (a'>=a),

    (1/L) sum_(a'<=w<=b', d*|v, (v,N)=1) mu_N(v)
      = (1/d*)[(b'-max(a',t))_+ + O(U³/L)].

If t>b' the sum is empty; endpoint atoms and r=1 absorbed by the uniform harmonic error. The reciprocal mass of omitted prime divisors of N is O(L P^-epsilon); reciprocal-prime Mertens gives log-widths uniformly.

If l_i=log(A1/A0), k_i=log(B1/B0), E=sum l_i k_i, D1=max k_i, D2=max_y sum_(i:y in [B0,B1]) l_i, then summing the number of good pairs in v yields normalized first moment E(b'-a')+O(U³/L), since each pair exponent-sum <a'. The three collisions (same first prime, same second prime, disjoint pairs) each have upper measures at most (b'-a')/2 times E D1, E D2, E² respectively, plus O(U³/L). Marks' roles cannot cross, so this exhausts the binomial collision. Bonferroni yields good measure >= [E-(E(D1+D2)+E²)/2](b'-a')-O(U³/L). The table's beta is smaller than this exact expression. No probability-independence assumption and no assumed fraction of actual incidences: only the harmonic main measure is used.

By the uniform denominator formula, normalized main contribution of each v is 2 mu_N(v)/(L(.5+eta*1_good-w)) with uniform relative error O_kappa(U³/L). Apply the cumulative harmonic estimate to the baseline test and Abel summation, using the good lower bound on all terminal intervals, to the positive increasing test 2/(.5-w)-2/(.5+eta-w); all variations uniformly bounded away from w=.5. This proves the interval upper density. If B crosses table boundaries, sum over at most nine slabs, allowing half-open endpoints. Rational arithmetic checks each beta difference at the left endpoint >12e-6; it increases across each slab. Integration yields the stated new gain in the product slab. The tiny change w=K-log_P(qr)+O(P/N/L) is absorbed in the endpoint error.

## 4. Conditional full-EH envelope and exact PD(A) survival

Define the following *hypothetical* progression input: for each fixed theta<1, each A>0, the maximum-reduced-residue absolute prime-count error summed over all k<=P^theta/L^B is O(P/L^A) for some fixed B. Grant it uniformly at P, no factorability restriction. The same Cauchy–Schwarz with trivial error bounds handles any fixed divisor power. This is an assumption, NOT a proved theorem.

Take z_v=floor((P^theta/(v L^B))^.5), with theta>.5. For all w in [0,.5] this cutoff is uniformly a positive power of P and <sqrt(P). The prior square and harmonic identity then yield the upper density 2/(theta-w) for any interval, uniformly in N. For nonnegative bounded cofactor tests depending on finitely many positive-exponent marks one obtains the corresponding upper measure with the same factor times the **limiting harmonic cofactor law**, as follows. For fixed mark threshold epsilon>0, use the shift calculation in §3 for products of k distinct marks >=P^epsilon (k<=floor(.5/epsilon), all fixed), sum by reciprocal Mertens on rectangles. The resulting joint factorial measures, conditional on w, have density 1_(sum t_i<w)/prod t_i in the exponent variables. They identify the multiset of marks >=epsilon by finite inclusion-exclusion (the number is bounded); equivalently they are the factorial densities of the PD(1) partition scaled to total w. For bounded nonnegative continuous tests on these finite multisets, or cylinder tests whose boundaries have zero harmonic limiting measure, the normalized upper measure is therefore

    2/(theta-w) dw * PD(w)(d residual shape).

The test depends on v only, not on the individual q,r location. Taking theta increasingly close to one AFTER P tends to infinity yields the ideal full EH positive envelope

    2/(1-w) dw * PD(w)(d residual shape).

No need of an error estimate uniform in theta up to one. At w=0 the harmonic main mass atom vanishes (single v=1 contributes O(U/L)). This argument is an upper MEASURE for the cofactor and positive cylinder tests, not a construction of actual pair incidences.

Now at K=5/3 the old PD(A) law chooses T uniform [2/3,1] and PD(1) partition of remaining mass K-T. The pair density is j(u,t)=3*(1_(u>=2/3)/t+1_(t>=2/3)/u), .5<u<t<1, s=u+t<K; pair unique. For residual exponent w, fixing anchor T gives one other high part r=(K-w)-T with intensity 1/r. Integrating T from max(2/3,s-1) to min(1,s-.5), gives the actual PD(A) product density

    D(w)=3 log((1-w)/(2/3-w))     for 0<=w<=1/6,
         3 log(2(1-w))             for 1/6<=w<=1/2,
         0 otherwise.

Given pair location the residue partition is PD(w) by the deletion/factorial identity of 919c549. Thus all cofactor-only tests just described are dominated whenever D(w)<=envelope(w). Ratio R(w)=(1-w)D(w)/2 to ideal EH. On first segment D'=1/((1-w)(2/3-w)), so R'>0 from log(1+x)<x. On second segment R=1.5(1-w)log(2(1-w)) is decreasing. Maximum at 1/6 is (5/4)log(5/3), certified in (.6385,.6386). Hence even an extra 36 percent uniform discount from ideal EH would not exclude PD(A), which continues to have >.221 and >.97 in the coordinator's complementary target. To reject this model by scalar-envelope restrictions alone necessarily requires more than 36.14 percent savings somewhere relative to 2/(1-w); this condition alone is not sufficient for the arithmetic objective.

A purely formal one-level parameter comparison: the smallest theta for which the scalar 2/(theta-w) could fall below D(w) anywhere is bounded by the threshold inf_w(w+2/D(w))=1/6+2/[3 log(5/3)] in (1.4717,1.4718). Left derivative 1-2D'/D²<0 since D'>=1.5 and D²<3; right derivative >0 since D'<0. The threshold is an algebraic obstruction only; the sieve/progression argument is NOT asserted valid for theta>1.

What if instead one optimizes the cutoff of a conventional dimension-one linear upper sieve? Primary source MV, *Multiplicative Number Theory II*, [author PDF](https://personal.science.psu.edu/rcv4/Vol2/Vol2.pdf#page=285), Theorem 21.9 eqs. (21.64)–(21.68): upper function F(s)=2 exp(gamma)/s for s<=3, derivative of sF(s) past 3 is the nonnegative lower function at s-1. Even granting the usual dimension-one main term and uniform errors in our setting, after singular harmonic normalization its density at exponent cutoff rho and level theta is exp(-gamma)F((theta-w)/rho)/rho >=2/(theta-w). This is only a numerical obstruction to improving that classical linear-sieve main-term expression by changing rho. It says nothing about redesigned weighted or joint sieves, pair-sensitive divisor restrictions, or cancellation from genuine arithmetic error terms.

## 5. First remaining lock / audit and coverage matrix

| Candidate (primary references above or exact source repo) | Interface gained | Missing input |
|---|---|---|
| Maynard III Thm1.2 | moving residue absolute errors, .102<=w marked improvement | no useful reduction of 10–12 incidence mass to <.149 |
| Conditional EH max-residue input / MV linear sieve formula | ideal cofactor-only positive envelope | PD(A) survives even 36% discount |
| PD deletion / old factorial transfer 919c549 | explicit conditional residual law and exact obstruction | does not certify arithmetic realization |
| Hughes Thm12 | not used (previously audited fixed shift) | no justified uniform reflected moving N transfer |
| JZ/BZ outer local caps | distinct proposed location-sensitive inputs | do not exclude the present PD(A) law in these groups |

The next lock is a genuinely joint arithmetic estimate on the positions of q and r (or parity of the rough quotient, or coupled deficits), not another unspecific gain in progression level. The EH obstruction covers only cofactor-only positive envelope tests; do not reuse it as a refutation of incidence-sensitive sieves or all implications of EH. New extension and maximal-ratio constants are checked by the companion rational Python program, executed successfully; log intervals use positive atanh series plus rigorous geometric tail. No finite computation of actual primes at these minuscule exponent scales can validate the asymptotic transfer; no counterexample to Goldbach or arithmetic Omega is asserted. No Lean executable, explicit P0, paid API calls, reruns, workflow changes, or main modification.

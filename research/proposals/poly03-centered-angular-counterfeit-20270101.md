# Mur II — signed centered shell tilt gives a genuine-CRT pseudolabel obstruction to the angular upper bound

- PI Idriss Olivier Bado; harmonic/polymath lane, 1 January 2027 03 UTC.
- Source main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`; #121 head `d19045afcae8ac01bc94e6609e0fd81aca15230a`; sprint head `8716e464d66e7854e12b07a14168ae9ad6322708`; issue #1 through 8268868213 / PRs #174-175. Mathematical parents: angular cut `285d4ce038e39834f51e09e18aac88fecb33503f`, angular26 `d19045afcae8ac01bc94e6609e0fd81aca15230a`, global sparse-set `4c717f1cfbeb180390353e7437b4c91e1af2745c`. Distinct from earlier uncentered single-high-mark Ω pseudorows (46ca26368): a forced low pair would alter the known first marginals, so the new construction explicitly centers BOTH endpoints before tilting.
- Exact status: **proved arithmetic pseudolabel obstruction to the strict-BV/CRT/roughness/cardinality interface for the new angular target**. It exceeds the actual conditional saturation lower bound .00145, at positive-density many N with K near 5/3, without violating any fixed weighted BV factorial simplex through the boundary (after discarding an o(1) fraction of heights). It is NOT a counterexample for the actual primes; F, narrow b, saturation and prime-specific high/near-endpoint caps are not imposed/tested. No pointwise prime upper estimate, no proof of Mur II or Goldbach. No paid calls/reruns/main edits.
- Primary source consulted: R. C. Vaughan, [Math 571 Ch. 1, Thm 19 (Mertens), pp.108–115 of PDF](https://personal.science.psu.edu/rcv4/571s25/Class571-01.pdf), precise statement sum_(p<=x) log p/p=log x+O(1), sum 1/p=log log x+B+O(1/log x), used below in thin shells with log-width tending to infinity; also classical PNT. The benchmark BV is Vaughan's [The Bombieri-Vinogradov theorem, Theorem 1 and (1)–(4)](https://personal.science.psu.edu/rcv4/Bombieri.pdf), **not** imported to the fake labels; the CRT proof is self-contained. Small-prime inclusion-exclusion and probabilistic rounding below are elementary.

## 1. Statement

Let P tend to infinity through primes, m=pi(P)-1, L=log P, T=log L, Delta=T^5, z=exp(T^(3/2)), D=floor(sqrt(P) exp(-3 Delta)), c=.053, X=P^(5/3). For all sufficiently large P there are at least 1/60000 of the even heights N in [X,2X] for each of which a set A=A_(P,N) of m distinct integers ell in [3,P] exists, every ell having no prime factor <z, with

    sum_(q<=D) max_(a mod q,(a,q)=1) |#{ell in A:ell≡a mod q} - m/phi(q)|
        <<_B P/(log P)^B                                    (1)

for every fixed B>0 (uniform over the selected heights, same A works for all B), and
     
    V_c(A,N) := (1/m) sum_(ell in A) sum_(p<r odd prime<=sqrt(P), p<=P^c, pr>sqrt(P))
                               (log_P p)(log_P r) 1_(pr | N-ell)
        > .00152.                                           (2)

In particular this beats .00145 and even .00146816, while ordinary reciprocal weighted mean = c²/2=.0014045. The cutoff D eventually dominates P^sigma for each fixed sigma<.5, but is smaller than sqrt(P)/log^B P for every fixed B. This is a near-BV obstruction, not a claim at the full logarithmic BV endpoint. Nevertheless, on the selected heights all fixed-degree **weighted** factorial tests on the FULL simplex sum<=.5, including the endpoint, converge to their ordinary moments (§5); this uses average removal of an o(1) fraction of heights, not endpoint BV or BT. All reflected divisibilities are those of actual integers N-ell; no relabelling of fictitious marks.

## 2. Signed primitive shell and positivity

Write t_p=log_P p, J_p(n)=1_(p|n). Use a=.02,b=.05, Q1=sqrt(P) exp(Delta), Q2=sqrt(P) exp(2 Delta). The shell family S is the distinct products d=pr, p,r prime, P^a<p<=P^b, Q1<pr<=Q2. All such pairs automatically satisfy p<r<=sqrt(P) and p<=P^c once P is sufficiently large because Delta/L ->0 and a>0. Set omega=Delta/L, w_d=t_p t_r, W=sum_(d in S)w_d/d.

For each fixed p in the interval the r range [Q1/p,Q2/p] has weighted reciprocal sum omega+O(1/L), uniformly by Mertens (and for each fixed r, the p range is its intersection with [P^a,P^b], hence weighted reciprocal sum <=omega+O(1/L)). Therefore

    W = (b-a+O(1/L))(omega+O(1/L)) ~ .03 omega.

Define the signed kernel, depending only on P and n,

    G(n)= W^(-1) sum_(d=pr in S) w_d (J_p(n)-1/p)(J_r(n)-1/r).     (3)

For positive n=N-ell with X<=N<=2X, 3<=ell<=P, we have sum_(prime s|n) t_s<=log_P n<=1.7 for large P. Expanding each of the four terms in (3) and dropping the two positive terms shows

    G(n) >= -(omega+O(1/L))/W [sum_(small p|n) t_p + sum_(large r|n) t_r]
         >= - 1.7/(b-a) (1+o(1)).

The two prime sets are disjoint. Also G(n)<= 1 + (1/W) sum_(d in S,d|n) w_d <= 1+1.7²/(2W). Fix epsilon=.01. Then

    f_N(ell)=1+epsilon G(N-ell) >= .4,   f_N(ell)=O(1+L/Delta),     (4)

uniformly in ell and N. Both signs matter: a pure size-biased pair mark would disturb ordinary low first marginals.

## 3. Near-BV for all reduced residues by exact centering

Let Z={3<=ell<=P : ell has no prime factor <z}, U0=prod_(u<z prime)(1-1/u). Mertens product gives U0 asymptotic to exp(-gamma)/log z. We derive a uniform CRT sieve formula. For q<=D, (h,q)=1, and e=1,p,r,pr with pr in S, consider ell≡h mod q, ell≡N mod e. If incompatible, the count is zero. If compatible, put H=lcm(q,e). Because p,r>z, all primes <z dividing H already divide q, and their exclusion is automatic. For R=exp(O(T^(7/2))) independent of the residues,

    #{ell in Z:ell≡h mod q, ell≡N mod e}
       = P/H * U0 * prod_(u<z,u|q)(1-1/u)^(-1)
             + O_B( (P/H)L^(-B)+R ).                          (5)

For completeness, prove (5) by adjacent even and odd Bonferroni truncations at 2 floor(T²) and 2 floor(T²)+1. CRT for each product of small primes not dividing q counts P/(H product)+O(1). Number of products is <=(1+z)^(2 floor(T²)+1)=exp(O(T^(7/2))). The omitted terms of the main elementary symmetric sums are at most sum_(j>=2 floor(T²)) (sum_(u<z)1/u)^j/j!, which is smaller than every fixed power of L^-1 by Mertens and factorial growth, uniformly in omitted primes dividing q. This proves (5), including total error uniform in q,h,e,N. For e=1 the congruence is vacuous; q=1 is valid.

In the four terms of (3), the main terms (5) cancel **exactly** for each fixed d because q<d. Indeed if q includes neither p nor r, both free residues have means 1/p and 1/r; if q includes one, its indicator is fixed by compatibility, and the other free centered indicator has mean zero. Conditioning on residue h mod q and the local roughness factor does not change that remaining CRT mean. Moduli q containing prime powers are allowed; no squarefree restriction on q.

Here is an essential remainder bound to avoid an exponential-in-P loss from summing individual sieve errors. For each d=pr the sum of the four normalized reciprocal errors from (5), with coefficients 1,-1/r,-1/p,1/(pr) as in (3), is at most

    4 gcd(q,d)/(qd).

Since q<d, gcd(q,d) is 1,p or r; hence

    sum_(d in S) w_d gcd(q,d)/d
       <= W + sum_(p|q) t_p sum_(r:pr in S)t_r/r
            + sum_(r|q) t_r sum_(p:pr in S)t_p/p
       <= W + (omega+O(1/L)) log_P q <= O(W).                 (6)

The uniform positive lower bound on W/omega was used in the final step. The sum in q of the first kind of error in (5), after this division by W, is O_B(P L^(-B+1)); choose B arbitrarily larger. The sum of rounding terms, since the family has at most Q2 products and w_d<=1, is O(D Q2 R/W) = O_B(P L^(-B)) for every fixed B, by DQ2<=P exp(-Delta) and R=exp(o(Delta)). Combining also the e=1 base count (for which D R is negligible) proves

    sum_(q<=D) max_(h,q)=1 |sum_(ell in Z,ell≡h mod q) f_N(ell)
        - (P/q) U0 prod_(u<z,u|q)(1-1/u)^(-1)| <<_B P L^(-B).

In particular U_N=sum_(ell in Z)f_N(ell)=P U0+O_B(P L^(-B)) uniformly. Define the sampling probabilities xi_N(ell)=m f_N(ell)/U_N for ell in Z, and zero otherwise. They sum to m; (4), m~P/L and U0~const/log z give maximum O(log z/Delta)=o(1). Upon normalization the main term equals

    (m/phi(q)) prod_(u>=z,u|q)(1-1/u).

The difference of that product from 1 is at most sum_(u>=z,u|q)1/u<=L/z. Using sum_(q<=D)1/phi(q)<<L² (e.g. Mertens and q/phi(q)<<log(2q)), this debit has every fixed logarithmic saving. Uniformly in N, the normalized expectations thus satisfy (1) before rounding. No arithmetic information about true primes beyond their cardinal m is used here.

## 4. Positive covariance with the EXACT full angular test

Write H_c(n)=sum_(d in D_c) w_d J_p(n)J_r(n), where D_c is exactly the family defining V_c, including all angles p<=P^c and all sqrt(P)<pr<=P^(.5+c). It is bounded by 1.7²/2<1.5 on all our rows. For fixed ell in Z average over the M even integers N in [X,2X]. Every odd divisor progression has expected indicator 1/modulus with error <=1/M because 2 is invertible modulo every such modulus. The ordinary prime reciprocal weighted area is

    E_N H_c(N-ell) = sum_(d in D_c) w_d/d + O(P^(.5+c)/M)
                  = c²/2+o(1),

where the limiting area is integral_(0<t<c) integral_(.5-t<u<=.5) du dt. This follows directly from Thm19 weighted reciprocal Mertens and boundary strips; c<.25 ensures automatic ordering. Uniform in ell.

Now expand E_N G(N-ell) H_c(N-ell). The complete-CRT expectation between a centered shell pair d and an uncentered test d' vanishes unless d'=d: if at least one endpoint of d is absent from d', its centered indicator averages to zero independently. For d'=d the complete expectation is (1-1/p)(1-1/r)/(pr), because J_p²=J_p. The actual interval averaging error, four terms per pair of moduli, signed coefficients <=1, is bounded by

    O( Q2 P^(.5+c)/(M W) ) = O(P^(-.613...+o(1)))=o(1).

Only distinct products were counted in these crude #modulus bounds. Thus

    E_N [ G(N-ell) H_c(N-ell) ]
       = W^(-1) sum_(d=pr in S) (w_d²/d) (1-1/p)(1-1/r)+o(1)
       -> [int_a^b t(.5-t) dt]/(b-a) = .0162.                (7)

Proof of last limit: p,r grow uniformly, t_r=.5-t_p+O(omega) by shell definition, each p has r weighted reciprocal mass omega+O(1/L), and the remaining weighted p measures converge to Lebesgue measure on [a,b]. The exact integral quotient is .5(a+b)/2 - (a²+ab+b²)/3 = .0162 at chosen a,b. All errors uniform in fixed ell, so they remain valid averaged over the entire rough Z (which is fixed for given P, not dependent on N).

Consequently the expected normalized statistic of the independent sample at height N is
     
    v_N=(1/m) sum_ell xi_N(ell) H_c(N-ell)
       = (1/U_N) sum_(ell in Z) f_N(ell) H_c(N-ell),

with v_N in [0,1.5]. Uniform U_N=PU0(1+o(1)) and #Z=PU0(1+o(1)) (same q=1 calculation) allow denominator replacement with uniform o(1) error because H_c nonnegative bounded and f_N nonnegative. Equations (7) and the base mean give

    E_N v_N = c²/2 + .01*.0162+o(1) = .0015665+o(1).         (8)

For large P this is >.00156. If alpha is the fraction of heights with v_N>=.00153 then .00156< .00153+1.5 alpha, so alpha>.00002>1/60000. Not all N are claimed, and the fake A is allowed to depend on N. The conditional true-prime exceptional-height bound on #121 remains logically consistent.

### Two narrower tests from the coordinator's new cut

For fixed C>h>0 with C<.25, let W_(C,h)(A,N) be the same sum with p<=P^C and .5<log_P(pr)<=.5+h (not the shell normalization W in §2). The ordinary weighted reciprocal mean is

    int_0^C min(t,h) dt = C h - h²/2.

For C=.068, h=.026 or .031, every shell product belongs to the test family for all sufficiently large P. The same proof (7) works for either narrower family (in particular its modulus cutoff is smaller, so its CRT averaging error is o(1)); the tilted expected mean is exactly the displayed ordinary mean + .000162+o(1). Numerical thresholds:

| test | ordinary mean | tilted mean limit | expected value selected | fraction before o(1) removal | rounded value |
|---|---:|---:|---:|---:|---:|
| V_.053 | .0014045 | .0015665 | >=.00153 | >.00002 | >.00152 |
| W_(.068,.026) | .00143 | .001592 | >=.00155 | >.0000233 | >.00154 |
| W_(.068,.031) | .0016275 | .0017895 | >=.00174 | >.0000266 | >.00173 |

For W rows use mean lower bounds .001585 and .00178 respectively for sufficiently large P, and v_N<=1.5 exactly as above. Thus each test separately exceeds the proposed pointwise cap (.00145, .00145, .00164 respectively) at at least 1/60000 of even heights with fake labels satisfying the SAME interface. The sets of heights for the three rows need not coincide; no simultaneous violation at one N asserted. The construction of f_N is the same for all tests.

## 5. Full weighted low-BV simplex moments on the selected heights

This step strengthens mere strict-BV pseudorow comparison. For a fixed k>=1 let a factorial test sum over ordered distinct low primes p_1,...,p_k with q=product p_i<=sqrt(P). Give a tuple weight prod t_(p_i) times any fixed bounded continuous function psi(t_(p_1),...,t_(p_k)) on [0,.5]^k. Define the row observable by additionally multiplying by 1_(q|n). Its absolute value is at most ||psi||_infty * 1.7^k per row. We claim that after removing o(1) of all heights the normalized expected and rounded values agree asymptotically with the ordinary reciprocal weighted measure

    int_{t_i>=0, sum t_i<=.5} psi(t_1,...,t_k) dt_1...dt_k.         (9)

The region q<=D follows uniformly from (1) for rounded labels (and its expectation version), with total error <=k! ||psi||_infty /m times the BV sum. For nonreduced classes, if s|N and s|N-ell then s|ell. Since ell in Z, no s<z can occur; for larger s, the normalized mass of the sum of s-weights is at most

    sum_(s|N,s>=z) t_s (P/s+1)/m << L/z + L/P = o(1),

using sum t_s<=1.7 and m~P/L. The contribution of all k-tuples with at least one such prime is at most k ||psi||_infty 1.7^(k-1) times this mass. The same nonreduced argument works for the expectation: on Z the probabilities satisfy xi_N <=O(log z/Delta), but more simply xi_N<=1, so the sum bound is identical. The omitted reciprocal baseline for q not coprime to N is also o(1): bound by k ||psi||_infty (sum_s t_s/s)^(k-1) sum_(s|N)t_s/s; split at s=L², using Mertens for the small part and sum t_s<=1.7 for the rest. The reciprocal 1/phi(q) from BV can be replaced by 1/q with o(1) total (ordered sums of prod t_p/(p-1) versus prod t_p/p differ by O_k(1/L)). Weighted Mertens gives the simplex measure; equal-prime reciprocal diagonal mass tends to zero. Thus q<=D already has the desired limit by weak measure convergence and the zero Lebesgue boundary measure, even though log_P D=.5-o(1).

It remains to show that the ACTUAL tail D<q<=sqrt(P) contributes o(1) in the fake-label weighted average. Take psi=1 for a nonnegative majorant H_tail(n). Each q has at most k! ordered tuples and weight <=1, so the number of terms is at most k! sqrt(P). Complete-CRT covariance of a shell pair with ANY such tuple indicator is zero: q<pr and hence cannot contain both distinct shell primes. Averaging over even N as in §4, the signed perturbation term is O_k(Q2 sqrt(P)/(M W))=o(1). The unperturbed main tail is o(1) by Mertens since .5-3 Delta/L+o(1)<sum t_i<=.5 is a shrinking strip of the simplex boundary. Normalizing with the same uniform U_N and Z gives E_N [(1/m)sum_ell xi_N(ell) H_tail(N-ell)]=o(1). Markov implies a set of relative measure 1-o(1) on which that nonnegative tail is o(1), uniformly (choose threshold the square root of the mean, or any vanishing positive majorant thereof). This holds for each fixed finite group k=1,...,k0. By diagonalizing the uniform asymptotic thresholds one can choose k0(P)->infty sufficiently slowly so the intersection still has relative measure 1-o(1); then every fixed k is included eventually. For each chosen height the rounding below includes these finitely many H_tail sums, keeping their o(1) bounds for each fixed k. Therefore all tests with bounded psi on the tail are negligible; the q<=D argument supplies (9) for every fixed k and bounded continuous psi without further exceptional sets. In particular weighted first low-factor moment and second BV-simplex moment including the boundary are retained. No pointwise BT-type cap on individual moduli adjacent to the boundary claimed.

Removing these o(1) heights leaves more than 1/60000 for EACH of the three separate tests in §4 (strict margins in the fraction table). This step is new beyond the usual strict-BV implication, using the same height-averaged centered-kernel covariance but with the full low tuple tail as the uncentered test.

## 6. Rounding to distinct actual labels and preserving the surplus

For each height above, independently select each ell with probability xi_N(ell). The expectation of each reduced residue count is as in §3. For q,a there are at most P/q+1 candidates; Hoeffding's elementary exponential bound gives failure <=2exp(-8L) for deviation 2 sqrt((P/q+1)L). This bound follows by integrating the second derivative of centered Bernoulli log MGF, at most 1/4, then Markov optimization. The total number of queries is <=P for large P. Include the three weighted test totals and the H_tail sums for the selected k<=k0(P) in the union bound: terms are in [0,1.5] or [0,1.7^k], so using the same scaled MGF bound over <=P independent variables ensures deviation <=4 max(1,1.7^k) sqrt(P L) for each, with failure tending to zero. Choose the diagonal k0(P) slowly enough also that the union failure tends to zero, and all normalized rounding/repair errors tend to zero for each fixed k. Thus one outcome simultaneously has these bounds. Rounding count errors summed over q are O(sqrt(P D L)+D sqrt(L)) and q=1 gives excess/shortage O(sqrt(P L)). Repair the cardinality by removing or adding as many labels inside Z; #Z≫m ensures capacity. The BV sum changes by at most O(D sqrt(P L))=O_B(P/L^B) for every fixed B. The normalized V changes by O(sqrt(P L)/m)=o(1) from weighted rounding and repair. Therefore the selected expectation levels in §4 yield the stated rounded levels for large P. For each fixed k the normalized H_tail changes by O_k(sqrt(P L)/m)=o(1), proving §5 for the rounded sets. Integer roughness, oddness and distinctness survive.

The estimates give uniform logarithmic savings for each fixed B on the same samples, since the randomness thresholds and cutoff D do not depend on B. The weighted factorial simplex statement (9) is separate from full max-residue BV at all logarithmic cutoffs; it does not imply the latter or pointwise BT bounds at individual moduli. No nonreduced prime-label hypothesis was silently used.

## 7. Scope, numerical checks, next lock

The new tilt is a genuine pair-primitive signed perturbation: both endpoint marginals vanish identically in the complete CRT model at q<pr, while the exact same-pair covariance with V survives and is positive. This isolates why ordinary BV through every fixed strict exponent and arithmetic CRT compatibility do not entail the pointwise angular upper (including the two thinner coordinator tests). Even the entire weighted BV simplex of every fixed degree does not prevent the fake surplus. It does not establish prime AP control at the full endpoint and gives no narrow saturation model. In particular we did **not** track F high-prime density, b<=.31, the six deficits, true primality, or pointwise BT caps in bands adjacent to the boundary; these may exclude this construction. Ordinary strict BV alone cannot be recycled as the missing V bound through general positivity or joint moment comparisons on all such pseudolabels.

Companion exact rational/integer diagnostic script checks four-term CRT cancellation for compatible/incompatible q residues including prime powers and between pair and test; explicit covariance algebra; shell integral constant; exact positivity and rounding support on a toy shell. Executed diagnostics: 225 exact complete-CRT cross-pair covariances, 14,011 exact residue cancellations (76,485 queries iterated), 675 exact low-multilinear tail covariance tests, exact shell mean and fraction constants; on a toy shell with P=100003, N=215454242, 28 shell pairs, 33,334 rough labels, exact sample size 9,592 after rounding, 100 direct signed-kernel tests passed. Toy tilted expectation .0228949489, rough baseline .0223190413, observed .0230307991, all using rational log proxies. Finite checks use a wider toy shell (asymptotic Delta can exceed L at accessible P) and do not prove limiting AP estimates. Lean/lake unavailable in environment. First remaining lock: genuine prime-specific pointwise upper V_.053<=.00145 or a joint F/narrow structural incompatibility not obeyed by these pseudolabels. No inference of Mur II, Omega or Goldbach closure.

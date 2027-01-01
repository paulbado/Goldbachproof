# Mur II — signed finite-difference corner estimate and exact moving-K marginal envelope

- Lane: arithmetic/combinatorics, for PI Idriss Olivier Bado, 1 January 2027 06 UTC.
- Source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 44c574a76bddc2d7825f8e198d8eb5536a59c4a3, sprint 2f44726d9c2d17707fbaec1595c52e6094a9047a, issue #1 through 8273108429, PR #176/#177. Mathematical parents: arith05 b115662d411bb4f7454e9f07df232f6850357ad0, sieve05 e585c0cfaaac4911c446f76e68ba20bae69a20f2, angular05 44c574a76bddc2d7825f8e198d8eb5536a59c4a3.
- Task: lower the narrow saturation angular cutoff without enlarging the analytic cap's domain; retain the separate uniform genuine-statistic target.
- Status: two new deterministic improvements of the limiting transport argument. Conditional narrow-saturation inclusion (F remains a proposal), with the Iwaniec cap from the published source. The optional semiprime combination is separately conditional on sieve05's candidate theorem; optional Pouly remains provisional. Genuine-statistic sparsity is unconditional as in harmonic05. No pointwise exclusion, proof of F, broad b branch, Ω, Mur II or Goldbach. No paid calls/reruns/main edits. Lean/lake unavailable.
- Checker: arith06-signed-corner-exact-reference-20270101.py, imports the already committed arith05 checker by relative filename. Uses only exact rationals and exact Sturm root counts for certificates.

## 1. Signed corner functional instead of momentwise absolute errors

Keep arith05's genuine marks y_p=log_P p/c, S=S_c, Y=S/c, and a fixed real polynomial Q(X)=sum_{k=0}^n q_k X^k, nc<1. Full reciprocal moments M_k satisfy arith05's recurrence M_0=1, M_k=sum_{j=1}^k binom(k-1,j-1) M_{k-j}/j. Rather than separately estimating E Y^k and then paying the signs of q_k, use finite differences on the distinct-prime tuples:

    Q(Y/3)=Q(0)+sum_{d=1}^n sum_{p1<...<pd|N-ell, p_i<=P^c} Δ_dQ(y),
    Δ_dQ(y)=sum_{J subset [d]} (-1)^(d-|J|) Q((sum_{j in J} y_j)/3).

This is exact for every finite row: expand Q, or use Möbius inversion on subsets and note that degree n makes every d>n term zero. The coefficient of prod y_i^{r_i} in Δ_d is q_k k!/(3^k prod r_i!), r_i>=1 and k=sum r_i. Hence Δ_d/ prod y_i is a polynomial extending continuously to the coordinate hyperplanes. Put x_i=1-y_i and write

    Δ_dQ(y)/(prod y_i) = sum_{b>=0} B_{d,b} prod x_i^{b_i},
    B_{d,b} = sum_{k=d+sum b}^n q_k k!/3^k [Z^k] prod_i (sum_{r>=b_i+1} (-1)^b_i binom(r-1,b_i) Z^r/r!).

This retains cancellations across degrees *before* invoking Brun–Titchmarsh. Every summand x_i^{b_i} is nonnegative on the actual unit cube. The B coefficient is symmetric in b; one can enumerate nondecreasing b and account for multiplicities d!/prod multiplicity!. The reciprocal main mass is still sum q_k M_k/3^k, since all finite-difference expansions are algebraically equivalent.

For d with dc>1/2, let a(t)=d-t/c. On the BV corner beyond t=1/2 define exact monomial mass

    J_b(A)=integral_{x in [0,1]^d, sum x_i < A} prod_i x_i^{b_i} dx.

For A<=0 this is zero; for A>=d it is prod 1/(b_i+1). Otherwise inclusion-exclusion on the constraints x_i<=1, followed by the translation x_i=1+v_i in each shifted coordinate, yields a finite exact formula: for H subset [d] with |H|<A, expand prod_{i in H}(1+v_i)^{b_i} prod_{i notin H}v_i^{b_i}. A monomial prod v_i^{r_i} integrates over sum v_i<A-|H| to (prod r_i!) (A-|H|)^{d+sum r}/(d+sum r)!. Sum with sign (-1)^|H|. The elementary formula follows by iterative beta integrals for nonnegative integer exponents (integration by parts), and is evaluated by integer polynomial convolution grouped by |H| and sum r. For the older momentwise bound, the same inclusion-exclusion uses prod (1-x_i)^{r_i-1}; for shifted coordinates the factor is (-v_i)^{r_i-1}. Thus an exact partition-weighted corner mass is also supplied, instead of the previous crude volume bound with density <=1.

Below t=1/2, ordinary BV handles all reduced product residues uniformly in moving N. More precisely, remove the O(1) fixed epsilon strip by Mertens plus uniform compact BT, take P→infinity, then epsilon→0. Each ordered list of distinct primes with given product has at most n! presentations. Every mark coefficient is bounded for fixed n; no independence of prime factors beyond BV is used. Since dc<=nc<1, nonreduced moduli contribute o(1) by at most n actual prime labels per modulus and O(P^{dc}) tuples; the corresponding reciprocal mass is o(1) by splitting prime divisors of N at P^ε and using sum_{p|N} log_P p<=B for bounded log_P N. Diagonal tuples are already separated in the finite differences. Weighted Mertens yields the limiting Lebesgue measure with the y_i factors in Δ exactly compensating dy_i/y_i.

For each d,b, on each shell t in [l,r] above 1/2, use ordinary compact-uniform cap C(r)=2/(1-r) (Montgomery–Vaughan). Let

    E_b^- = J_b(a(.5)),
    E_b^+ = sum_shell [C(r)-1] [J_b(a(l))-J_b(a(r))],

partition [.5,dc] into mesh cells of width at most .025. Both are nonnegative exact rationals and the latter is an upper because C increases. If B>=0 debit B E_b^- (real counts nonnegative); if B<0 debit -B E_b^+ (uniform upper). Thus for each fixed Q we obtain, uniformly for polynomially bounded nonzero heights,

    E Q(Y/3) >= sum_k q_k M_k/3^k
          - sum_{d>=1,dc>.5} (1/d!) sum_{b}
               [max(B_{d,b},0) E_b^- + max(-B_{d,b},0) E_b^+] - o(1).       (C)

This is valid even though the *total* degree crosses BV. It uses only ordinary BT in the corner, not Iwaniec, Pouly or sieve05. The implementation also checks the exact bounds from the separate weighted partition moments. On the already-certified c=.071 degree-10 polynomial, separate exact partition moments improve E Q by 3.62894556e-8 and signed (C) by 7.49289671e-8, small but strictly positive. The main numerical improvement is in §2.

## 2. Exact K0 reference: no independent worst endpoints

Use the same limiting narrow law from arith05: K in [K0,K1]=[5/3,1.6687], b=Pr(M) in (.308,.31], E w=.5, 0<=S<=w, multi cap ν(dw)=2dw/(.5-w) on [0,u], u=.072; high singleton cap Γ_K(t)=12/[t(6-K-3t)] for t in [z,1], z=.92. Outside multi and these high singleton rows, w>=K-z. Let a0=K0-z. Retain the old exact dual

    (w-.5)(S+λ) >= Q(S/(3c))+G(w),        0<=S<=w<=K1,

with increasing continuous piecewise-linear G. Every previously certified arith05 G in the four tested rows is additionally **constant on [a0,K1]**, which the new checker explicitly verifies. This property was not used in arith05.

The multi reference remains b G(u)+integral_0^u [G(w)-G(u)]ν(dw). For the nonmulti reference we can use a0 rather than mixing K0 and K1:

    E[G(w)1_nonmulti] >= (1-b)G(a0)-H(K),
    H(K)=integral_z^1 [G(a0)-G(K-t)]Γ_K(t)dt.

Indeed G(K-z)=G(a0) and G at larger w is the same constant. The high-singleton deficit integrand is nonnegative, so its upper cap is valid. Since G flat on [a0,K1], put f(w)=G(a0)-G(w), nonnegative and nonincreasing for w<=a0. Then

    H(K)=integral_{K-1}^{a0} f(w) κ(K,w)dw,
    κ(K,w)=12/[(K-w)(6-4K+3w)].

The upper limit a0 is fixed, and K-1<a0 throughout the rectangle. Leibniz differentiation holds because f is continuous and the kernel is smooth with denominator bounded away from zero:

    H'(K) = -f(K-1) κ(K,K-1) + integral_{K-1}^{a0} f(w) ∂_K κ(K,w)dw.

In the interval, t=K-w lies in [z,1]; t(6-K-3t) is decreasing there since 6-K-6t<0. Therefore κ<=12/(3-K1) and ∂_Kκ=κ(4/(6-4K+3w)-1/(K-w))<=48/(3-K1)^2. Also κ(K,K-1)=12/(3-K)>=9, and f(w)<=f(K-1). Since a0-(K-1)<=1-z=.08,

    H'(K)<=f(K-1)[-9+.08*48/(3-K1)^2] <=0,

the bracket is strictly negative by exact rational comparison. Thus *the entire worst high-singleton deficit occurs at K0*, not separately at K0 inside G and K1 inside the measure. Combine multi/nonmulti with G(u)<=G(a0) to minimize in b at .31. Consequently

    E G >= integral_0^u G dν + (.31-ν([0,u]))G(u)
          + integral_z^1 G(K0-t)Γ_K0(t)dt
          + (.69-integral_z^1 Γ_K0(t)dt)G(a0).                      (R0)

This is an honest lower bound using Γ at K0 throughout and not assuming that the actual K=K0. No six-defect correction is charged. The original (R) used Γ_K1; for c=.071 the new exact reference gain exceeds .00002954224, considerably larger than (C)'s gain. Integral evaluation uses the existing rational atanh enclosures and handles either sign of the endpoint weights by signed interval multiplication, not floating-point logarithms.

## 3. Quantitative consequences

All four old transport certificates are re-verified by exact rational Sturm tests (363 each), now with the signed corner functional and exact R0. Thus V_c=E[(w-.5)S_c] >= E Q+E G has a strict stronger lower bound on every limiting narrow saturation subsequence. No new LP certificate is assumed. Exploratory reoptimization with degree 12–13 and w² multiplier found candidates but subsequent exact repairs reduced their values; none are used here.

Table of separate branches (rounded down W/V values; exact comparisons in script). The tail integration is unchanged arith05 upper right-endpoint cells of width 1e-5, weighted area (c-x)dx, no extrapolation of analytical profiles.

| c | cap used for discarded angular tail | new V lower | h | W lower (rounded down) | baseline ch-h²/2 | uniform target U | grid target |
|---|---|---:|---:|---:|---:|---:|---:|
| .068 | ordinary MV | .00479965380604 | .02963 | .00158086121118 | .00157587155 | .001580 | .001579 |
| .069 | ordinary MV | .00499590541870 | .02970 | .00161631483137 | .001608255 | .001615 | .001614 |
| .071 | published IW | .00539207298921 | .02407 | .00142233675127 | .00141928755 | .0014215 | .0014205 |
| .074 | provisional PO | .00598537035154 | .01765 | .00115360677656 | .00115033875 | .001153 | .001152 |

Thus ordinary published Iwaniec branch moves .52435 to .52407, fixed/moving genuine-excess exponents .04814/.028884; ordinary MV branch at c=.068 moves .52988 to .52963, exponents .05926/.035556. The Pouly branch remains independently provisional.

Optional separate assembly with sieve05: for c=.071,h=.02350, integrate Iwaniec on [h,.02408) and min(Iwaniec, candidate SB) on [.02408,c] as in angular05. Do not extend SB below its stated domain. The exact checker gives W>.00139565759835 against baseline .001392375; U=.001395 and grid .001394 satisfy U/1.0005>grid>baseline. This moves the previous candidate-conditional .5238 to .52350, with fixed/moving genuine-excess exponents .047/.0282. The actual sparsity theorem remains unconditional for this statistic, with candidate SB needed only to infer saturation inclusion.

All thresholds are asymptotic with strict positive margins, not explicit finite P onset. A corresponding pointwise uniform upper W<=U (or prime-specific elimination of its sparse exceptions) would contradict narrow saturation under its inherited hypotheses. No conclusion for b>.31, no uniform Goldbach lower bound.

## 4. Primary sources, certificates, next lock

- Vaughan, The Bombieri–Vinogradov theorem, pp.1 and 3, (2)–(4) and maximal-residue/max-prefix bound: https://personal.science.psu.edu/rcv4/Bombieri.pdf. Reopened p.3, bound with x(log x)^(-A)+√x Q(log xQ)^6. Ordinary Q=P^(1/2−ε) suffices, moving arbitrary reduced residues.
- Montgomery–Vaughan 1973, The large sieve, Mathematika 20, pp.119–134, Thm2: https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf. Standard compact-uniform B–T cap 2/(1−t). Same hypotheses as arith05.
- Iwaniec 1982, On the Brun–Titchmarsh theorem, Thms5–6 and p.118 (3.3): https://projecteuclid.org/journals/journal-of-the-mathematical-society-of-japan/volume-34/issue-1/On-the-Brun-Titchmarsh-theorem/10.2969/jmsj/03410095.pdf#page=24. Indexed primary publisher p.118 explicitly reproduces denominator log(x^6 q^(-7)); compact [.52407,.571] is within audited range. Sieve05's primary-source audit remains the detailed deduction. No use of unpublished Pouly for the ordinary IW branch.
- Exact integration of clipped-simplex monomials and K-monotonicity proved here; no external transport theorem needed. Checker additionally compares exact reflection symmetry of integrals, known low-dimensional examples, finite-difference kernel identities on rational data, and exact coefficient/threshold comparisons. Lean unavailable.

First remaining unsupported estimate: uniform W_(.071,.02407)<=.0014215 on the published IW pathway, or W_(.071,.02350)<=.001395 conditional on detailed sieve05 verification; otherwise exclusion of remaining sparse heights requires genuine prime-specific geometry. F and other sectors, joint deficits, Ω and effective onset of saturation inclusion remain open. No new external API calls, no paid reruns, no main/workflow changes.

# Wall II — quadratic signed test excludes arbitrary large-mark reweighting

- Lane: ChatGPT coordinator, PI Idriss Olivier Bado, 2026-12-31 UTC.
- Main source: 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 source b381de83e33b84e480ff6ea8cae619c1a51b56d6.
- Dependencies: strict BV hierarchy and PD factorial law 919c5493060d11137aaa5b6a784070420e7f9a5d; prior linear-square separator eb770a53. Parallel specialist 9624e95 / d4a76a1 excludes arbitrary shape changes on Y>.29 if the no-mark conditional law is untouched; different scope.
- Status: exact obstruction to an abstract selected family and quantitative distance from it for possible common row laws; not an arithmetic density estimate, Wall II or Goldbach closure.
- Assumptions: same critical W marginal as PR #121; full harmonic shape domination; strict BV factorial identities through order 4 on sum <h. No weighted cap, Selberg cap, or moving-N PD limit assumed.

## Statement

Let h=1/2, K=5/3, a=379/1500, b=223/600, g=1000000/138159. Selected low partitions have total W in [a,b], marginal g dw. PD(w) is PD(1) scaled to total w. The shape cap is H(w)=2/(h-w) relative to dw PD(w). Let Y denote the unique mark >1/4 if present, or 0 otherwise (b<1/2).

No common full row law satisfying strict BV factorial identities of orders 1 through 4 can contain a selected law g dw T(w,Y) PD(w), with any measurable T>=0, E_PD(w)T=1 almost everywhere and gT<=H(w). This covers arbitrary w-varying thresholds theta(w)>=1/4, signed normalized tilts, and mixtures under the cap. A fixed polynomial F of degree two in bin counts gives E[1_C F^2]<-.007 for every such completion.

For general selected density gU(w,partition), let T=E_PD(w)[U|Y]. Any common row law must have TV(gU dw PD, gT dw PD)>4/100000 (subprobability TV, supremum over events or half L1 because masses agree). This is a necessary distortion, not a proof it is impossible arithmetically.

## Construction of F and proof

Divide [.02,.2499] into ten equal bins I_i, indexed 0,...,9, with right endpoints e_i. Enumerate basis B in the order: empty tuple, all singleton indices in increasing order, all sorted pairs (i,j) in lexicographic order with e_i+e_j<.25. A basis tuple u represents product_i (n_i)_{multiplicity of i}, where n_i counts factor occurrences and (n)_k is falling factorial. The coefficients of F in this basis in thousandths are
  309,98,-70,-199,-297,-344,-331,-230,-50,223,342,
  -48,-113,-128,-123,-73,14,122,227,-56,-68,-16,
  65,143,198,0,78,157,201,106,199.
All products of two basis terms expand into factorial terms by
  (n)_a(n)_b=sum_{j=0}^{min(a,b)} binom(a,j)binom(b,j)j! (n)_{a+b-j}.
Each distinct tuple has at most four members and sum of bin right endpoints <.5; overlap only decreases it. Endpoints have no atoms by the first moment identity. Thus the strict BV contribution E F^2 equals q(.5), where q(r)=E_PD(r) F^2 (q(0) means empty partition). To evaluate q on any r, insert the factorial law 1_{sum x<r} prod dx_i/x_i for every term. Primary source: Bharadwaj–Rodgers arXiv:2402.11884v4, Lemma 8 Eq.(6) and Eq.(7), reopened this cycle. Eq.(7) is the abstract PD correlation law, not a moving-N convergence theorem.

Under PD(w), Y>1/4 has density dz/z on [1/4,w]. Conditional expectation of F^2 on Y=z equals q(w-z). Indeed F ignores Y; insert the marked occurrence z into each expanded factorial tuple and use the PD correlation formula at order up to FIVE. This fifth-order identity is probabilistic, not BV. Conditional expectation on Y=0 is
    q_no(w)=(q(w)-int_(1/4)^w q(w-z) dz/z)/(1-log(w/(1/4))).
It is well-defined, as log(4b)<1. The cap on T is alpha(w)=H(w)/g, and E T=1. For any t<=q_no(w), pointwise T>=0 and T<=alpha yield
    E_PD(w)[T F^2] >= t-alpha(w) int_(1/4)^w (t-q(w-z))_+ dz/z.   (*)
This is conditional first on Y, use T(Q-t)>=-alpha(t-Q)_+ and zero contribution from Y=0. It is a rigorous dual lower bound independent of any discretization of T. We choose t piecewise constant on cells, genuinely below q_no(w) on the entire cell, not merely its center. Integrate (*) over w with weight g. The result below bounds E[1_S F^2] from below by .1394703767 while E F^2 is at most .1324207999. Their difference rules out a nonnegative complementary expectation.

## Exact continuum certificate
The verifier expands 332 nonzero factorial coefficients of F^2, all integers divided by 10^6. Split each bin into 1200 cells, step dx=(.2499-.02)/12000, and use midpoint sums and logarithmic reciprocal masses. At scale B=2e9 each cell mass is rounded down using five positive atanh terms (z=(R-1)/(R+1)<.01 for its endpoint ratio R); tail <1/B, hence error <2/B.

Convolve each ordered-bin multiset's nonnegative integer masses, flooring back to scale B after each convolution. Bin masses are <1, so the cumulative l1 error in integer units is at most previous error + 2*1200 + output length. The true tuple-sum distribution has density bounded by min_j (1/l_j) prod_(i!=j) lambda_i, with l_j the lower endpoint and lambda_i log endpoint ratio; use rational upper bounds on lambda_i. A midpoint truncation discrepancy is supported in a band of width k*dx for k entries. The same density bound is a Lipschitz constant for that monomial's cumulative integral. Summing absolute coefficients gives uniform q error <.001507 and Lipschitz constant <35.011. Aggregating signed convolutions by order on their actual midpoint lattices, using exact rational integer threshold comparison and scale T=1e9, adds at most 4/T from flooring. The proof uses no numerical eigenvalue or LP output as a certificate; these only suggested the polynomial.

Use w cells [i,i+1]/30000 between a and b. For each, lower-bound q(w) by its midpoint value minus both q error and Lipschitz times half-cell width. Write r=w-z; integral measure is dr/(w-r). On each r cell [j,j+1]/30000, enclose q similarly. For all w in the w cell an upper integral weight is 1/(i-j-1), extending the sum to r=(i+1)/30000-.25 to cover the variable endpoint. For lower bound on p=log(4w), use lower weights 1/(i+1-j) up to r=i/30000-.25. All denominators positive. Floor lower weights and ceil upper weights at scale T. Thus use upper J=integral q(r)dr/(w-r), lower numerator max(0,q(w)_lo-J_hi), upper denominator 1-p_lo, and floor their ratio to obtain t<=q_no(w). The maximum cap on the cell is alpha at the right endpoint. Upper weights and lower q(r) then majorize the positive-part integral in (*). Floor the resulting lower bound, sum over w cells, and compare with the upper q(.5).

The integer verifier tests signed 64-bit convolution and dot-product safety, log truncation bounds, and exact rational final inequalities. Verified gap upper -0.007049576865990022 (decimal display only); assertion < -7/1000 uses exact rational arithmetic. Independent referee reexecuted the check and audited all support, Palm, overflow and error estimates. Earlier numerical optimization of the previous LINEAR square over this broader family gave a maximum +.02244; it could not certify the new quantifiers. This new quadratic witness changes the needed arithmetic identities from orders 1–2 to orders 1–4.

For the TV statement, the conditional mean T of an arbitrary capped U has the same w marginal and obeys the same cap; the actual selected norm cannot exceed q(.5). Therefore its norm must be less than the projected norm by >.007. On selected partitions, enumerate all integer bin counts satisfying sum_i lower_i n_i<=b. There are 1010 such patterns, with integer 1000F between -12615 and 983. This conservatively upper-bounds 0<=F^2<=159.138225. Since the two measures have equal mass, their norm difference is bounded above by that maximum times their TV. The exact ratio exceeds 4/100000.

## Remaining lock / next step

Unlike the old constant-threshold case, even arbitrary dependence on the value of a unique mark >.25 and on W itself is insufficient under the fixed marginal. This does not rule out all shape bias; in particular a bias among smaller factors at a fixed Y was not tested by this theorem. The actual selected partition could be separated from its conditional PD projection by the required amount, or could have a different W marginal. To use this deduction for Wall II one needs an arithmetic upper bound on the residual distortion or a new dual certificate treating it directly, with marginal variation and effective uniform N. The separate Lemma Omega remains open. Lean/lake unavailable; no paid API call/rerun, main or workflow edits. No new external sprint artifact this cycle.

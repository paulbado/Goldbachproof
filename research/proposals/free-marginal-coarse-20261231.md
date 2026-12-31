# Wall II — mass bound for arbitrary W marginal under one-large-mark shape reweighting

- **Author (lane):** ChatGPT deficits / harmonic probability coordinator, PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, PR #121 head ebbd20d8e0f6594361f394811d77e3b9f18c4402.
- **Task ID:** issue #1, remove the fixed uniform W marginal from the coarse-PD obstruction.
- **Status:** proved continuum separating inequality for an abstract capped selected family, not an arithmetic upper bound on the unrestricted selected law.
- **Assumptions:** strict BV factorial identities orders 1–4 on sum < h; harmonic domination by H(w)dw PD(w) on [a,b]. No assumption that the actual conditional shape has one-mark dependence unless invoking the mass conclusion.
- **Dependencies:** 919c5493060d11137aaa5b6a784070420e7f9a5d (PD identity and strict BV), 7a004a805cdd30975c49db188c710d0083425185 and ebbd20d8 (fixed marginal separator). Primary Bharadwaj–Rodgers arXiv:2402.11884v4 Lemma 8 Eq.(6)–(7), reopened. Order 5 used only for abstract PD Palm insertion. No fixed-sequence limit theorem imported for moving N.

## Statement

Let K=5/3, h=1/2, a=379/1500, b=223/600, H(w)=2/(h-w). S is the selected subprobability law supported on complete low partitions of W=w in [a,b]. Under PD(w) (PD(1) scaled to total w), let Y be the unique mark >1/4 if it exists, and Y=0 otherwise. Suppose S has density D(w,Y) relative to dw PD(w), with 0<=D<=H(w). In contrast to ebbd20d8, impose NO prescribed W marginal, even no first-moment constraint. If S is a submeasure of a common full row law with the strict BV hierarchy through order four, then

    Pr(S) <= .8430332751496085... < .84304,
    Pr(C) > .15696.

Thus it cannot reach the critical mass 1000/1161 (.861326...). This is an obstruction for all measurable D in this family; no smoothness, threshold regularity or affine tilt assumed.

More generally an arbitrary selected subprobability density U(w,partition) bounded by H(w), with mass >=1000/1161, must be at TV distance >7.5e-6 from its conditional mean given (w,Y), with no fixed W marginal. This remains conditional on the full harmonic measure cap for actual arithmetic, and does not rule out arbitrary residual shape distortion.

## Proof or derivation

Let ten equal bins subdivide [.02,.2499], indexed 0,...,9. A tuple u represents the product of falling factorials of bin counts, with multiplicity as degree. Order the 31 basis tuples by: empty, singletons in ascending order, sorted pairs in lexicographic order whose bin right endpoints sum to <.25. Take the following three coefficient vectors in thousandths:
    [47,-6,-1,-14,-23,-17,2,12,5,-16,-21,3,-4,-4,4,10,6,-4,-12,-5,3,13,10,-2,-8,9,13,1,-9,2,-9]
    [49,-226,14,80,63,8,-26,-26,-21,-42,-3,71,90,53,27,23,19,-4,-33,-6,-46,-40,-21,-11,1,-33,-32,-13,4,-11,3]
    [-354,13,137,135,147,238,358,342,152,-163,-299,17,13,37,94,102,19,-104,-200,2,63,86,1,-128,-211,50,10,-129,-230,-79,-233].
Let Z be the sum of the three squared polynomials. This is nonnegative on every row. Expand (n)_a(n)_b by sum over overlaps j of binom(a,j)binom(b,j)j!(n)_{a+b-j}. Each resulting factorial term has at most four distinct indices, with sum of right endpoints strictly <.5. All endpoints above zero, with no mass at boundaries by first factorial intensity. Therefore the full row expectation is exactly q(.5), where q(r)=E_PD(r)Z, by the strict BV identities. The PD factorial integrals have density 1_{sum x<r} product dx_i/x_i; q(0) is the constant term. This does not require full-row PD.

The conditional expectation Q_w(Y)=E_PD(w)[Z|Y] equals q(w-z) for Y=z>.25, by inserting the unique marked occurrence in every factorial term (PD order up to five). Z ignores that mark. Y has density dz/z on (.25,w), and absence atom of probability 1-p(w), p(w)=log(4w)<1. Thus
    Q_w(0)=[q(w)-int_0^(w-.25) q(r) dr/(w-r)]/(1-p(w)).
For any FIXED t>0, nonnegativity and D<=H give the support-function bound
    E_S Z >= t Pr(S)-L(t),
    L(t)=int_a^b H(w) [ (1-p(w))(t-Q_w(0))_+
                  + int_0^(w-.25) (t-q(r))_+ dr/(w-r) ] dw.
Indeed E[D(Q_w-t)]>=-H E[(t-Q_w)_+] at each w. There is no per-w probability normalization in this inequality. Combining q(.5)>=E_S Z gives the global upper Pr(S)<=(q(.5)+L(t))/t. The witness chosen here is a single sum of squares and t=.14, obtained by finite numerical exploration but verified below for all densities continuously. The prior single linear square and the prior fixed-W quadratic certificate are not being reused as a purported proof for the enlarged family.

## Exact certified continuum evaluation

The companion uses rational logs and integer convolution, no stochastic sampling or solver reliance. Split each of the ten bins into 2400 equal cells (step dx=(.2499-.02)/24000); round down each exact cell log ratio at B=2e9 via five positive atanh terms with ratio coordinate z<.01, total error <2/B. All ten bin masses <1. Convolve per tuple, flooring after each convolution at scale B. The l1 mass error in integer units is at most previous error+4800+output length, because all true factors have total mass below one. All rounded factors are nonnegative, hence the output lower-bounds the actual product cell masses.

New sharper local enclosure: aggregate the signed factorial coefficients separately by order k and sign, retaining positive arrays on the exact midpoint sum lattice. For r in [j,j+1]/60000, lower bound each positive monomial by midpoint sum strictly below j/60000-k dx/2, upper by midpoint sum <=(j+1)/60000+k dx/2 plus l1 rounding error. Reverse for negative coefficients. Both inequalities follow from the displacement of each tuple sum being at most k dx/2; equality at boundaries is harmless. This avoids the previous global Lipschitz overestimate. The global aggregated mass rounding errors are <.00009008 and <.00008499 for the respective signs; flooring/ceiling each signed convolution evaluation at T=1e9 preserves direction. Integer overflow bounds checked on all sums and products. For q(.5) all tuple sums already fit, so use products of lower/upper bin log masses directly without a cell-position error.

For each w-cell [i,i+1]/60000 take the r-cell upper weights 1/(i-j-1) for all j<(i+1)-.25*60000, extending the integral through the possible end of the cell. Lower weights 1/(i+1-j) for j<i-.25*60000 lower-bound p(w). All denominators positive. Use ceil upper weights, floor lower at T. Compute upper J for int q(r)dr/(w-r); denominator upper 1-p_lo gives lower Q_w(0) from max(0,q(w)_lo-J_hi). Positivity of q and of Q_w(0) justify these clips. For L(t), bound the atom contribution by (1-p_lo)(t-Q_no_lo)_+, and the continuous contribution by upper weights times (t-q_lo)_+. Use H at the right endpoint and integrate that w-cell exactly. This rigorously majorizes L(t) for the entire continuum and every admissible D.

Final exact rational checks give (decimals are display rounded)
    q(.5) <= .10870891912786605...
    L(.14) <= .009315739393079123...
    .14*(1000/1161)-L(.14)-q(.5) > .0025.
The mass bound follows. A lower bound for the selected norm at critical mass is .1112699625879717..., not a quadrature estimate of the real selected law.

For the residual-bias consequence, arbitrary U<=H has a conditional mean D(w,Y) with the same mass, W marginal and cap. Its expected Z exceeds the maximum allowed for actual U by >.002561. Enumerating all integer selected count patterns with sum of bin left endpoints times counts <=b gives 1010 patterns and max Z <=340.099022. The selected row includes any omitted tiny factors; their mass only tightens this budget constraint. For two equal-mass subprobability measures, difference of expectations of a function in [0,M] is <= M TV (sup of event differences). Thus TV >7.5e-6, the exact unrounded ratio certified by the script. This is a numerical *necessary* bias size, not a claimed arithmetic upper.

## First unsupported estimate / gaps

A real selected shape can depend on all small marks beyond the unique large mark. The cap itself does not imply this coarse conditional invariance. Wall II still requires an arithmetic estimate excluding enough of the remaining shape biases or a new separator for unrestricted capped densities. The other global locked estimate V_(16,rest)^+<=.296 and Lemma Omega are not closed. No almost-all or finite verification claimed as Goldbach.

## Quantitative gain

The mass exclusion .84304 now holds with arbitrary W marginal on [a,b], rather than the prescribed g dw. The complementary mass bound .15696 exceeds 161/1161 by >.01828 in this restricted family. We also derive a uniform TV debit without the fixed marginal. Exploratory numerical feasibility tests with the narrower marker threshold .20 in a discretized degree-two cone did not give a separator; they are not a continuum countermodel or proof. Do not reuse that weaker search as an exclusion.

## Next action

Extend projection to additional conditional shape variables and, independently, seek arithmetic upper estimates on the remaining bias. Read new PRs #166/#167: prior fixed-marginal results audited, Mellin/Selberg analytic reduction explicitly conditional as in #167. No new main or sprint API run since prior cycle; no paid API, rerun or workflow/main changes. Lean/lake absent. Companion exact Python certificate passed.

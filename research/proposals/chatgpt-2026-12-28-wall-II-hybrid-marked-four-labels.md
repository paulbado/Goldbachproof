# Wall II / hybrid marked orders, four-label correction and a three-layer deficit

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-28 UTC
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; research parent #122 4d0826b059f1b915e4b8d0085dd95b4ace27234f; audit #144 aa900cf00b4591046244ae4e2be37b7f23b6c3f6.
- **Task ID:** issue #1 / Mur II / Lemma Omega / joint actual composite-label deficits near K=5/3.
- **Status:** conditional on the proposed general-denominator theorem (MR*) of #122 (or Pouly Theorem 9.1) for the marked lower bounds. The conditional BadFamily criterion also needs the FA/F inputs of #115 and the remaining budget of #122 B. The scalar certificate and reference-density calculation use only classical inputs. Not a Goldbach proof, a prime asymptotic or an effective starting height.
- **Assumptions:** [Pouly, Moments of modular fractions and the Brun–Titchmarsh inequality for almost all moduli, §9, Theorem 9.1 (9.2)–(9.3)](https://hexagonmath.org/pdf/2612.06898v1), an unrefereed proposal; [Iwaniec, A new form of the error term in the linear sieve, Acta Arith. 37 (1980), Theorem 1 (7)–(9)](https://doi.org/10.4064/aa-37-1-307-320); classical dimension-one linear sieve delay equations ([Tao, Supplement 5, (8)–(11)](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/); [Ford, §VII (7.3)](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf)); PNT, Mertens, additive large sieve and fixed-degree divisor bound. No RH/EH.
- **Dependencies:** [#115](https://github.com/paulbado/Goldbachproof/pull/115) original fixed cutoff and C2/C3, [#122](https://github.com/paulbado/Goldbachproof/pull/122) marked theorem and unmarked conditional budget, [#144 addendum 3](https://github.com/paulbado/Goldbachproof/pull/144) aggregate-sequence interface, [#123](https://github.com/paulbado/Goldbachproof/pull/123) DIFFERENT cutoff near fundamental-lemma regime. This is not an addition of overlapping strip bounds. The new test is a finite hybrid of moment orders and both placements of the least mark, with joint actual four/five/six/eight-factor counts at the ORIGINAL #115 cutoff. See [exact certificate](chatgpt-2026-12-28-wall-II-hybrid-marked-four-labels.py).

## Statement

Retain P through primes, L=log P, even P^(5/3)<=N<=P^1.667, lambda(t), u(t)=2lambda(t)/7, the original retained dyads and C_2,C_3 of #115. Extend C_j for j>=4 with exactly the same conditions: odd integer label ell<=P, Omega(ell)=j (multiplicity-counted), least prime factor > P^u(t), log q weight for every prime q in the dyad with q|N-ell. Put C_{<=J}=sum_(2<=j<=J) C_j and C_all=sum_(j>=2) C_j. They are genuine LABEL counts, not factors of N-ell on prime rows. Define reference M_{<=J}(P) by replacing each congruence with density 1/q, using exactly those dyads and labels.

Conditional on (MR*) the following lower bounds are uniform in every even N in the band, in the strict asymptotic sense (liminf inf_N C/P exceeds the displayed number):

    C_{<=3} > .008 P,       C_{<=4} > .050 P,
    C_{<=5} > .077 P,       C_{<=6} > .087 P,
    C_{<=8} > .092 P,       C_all  > .097 P.                           (A)

The J=3 statement improves #122's >.007 P using the same global C, not by adding to that old patch. The higher J statements are for larger sets of labels; they do not imply corresponding lower bounds for C_4 alone or for C_{<=3}. In fact (A) uses only dyads with t in [.5001,.7401], and least marks in [.0751,.3001] and v>u(t), a subset of the original domain.

The new three-layer criterion uses C_{<=4}, still under the budget hypotheses of #122 B:

    Sigma_large(N) <= 3.073 P - C_{<=4}(N) + o(P),
    C_{<=4}(N) >= 1.907 P at every hypothetical BadFamily suffices.      (B)

The 1.907 coefficient is not improved; it now concerns a weaker lower-bound requirement at the unchanged cutoff, on a larger but still only three-layer collection. Independently of (MR*), the actual reference contribution M_4/P has liminf > .3389. The #115 reference M_{<=3}/P exceeds 1.96206 asymptotically (use the conservative 1.962). Thus

    M_{<=4}/P >= 2.3009-o(1).

In particular under (B)'s hypotheses a BadFamily forces

    (M_{<=4}-C_{<=4})/P >= .39456-o(1).                                (C)

At least one of the three layers 2,3,4 then has reference deficit >.1315P for sufficiently large P. This is a necessary condition involving only three fixed factor counts, as opposed to the 31-layer criterion at the different cutoff of #123. Neither criterion excludes an individual exceptional height. The mean reference is attained up to o(P) for all but o(X) even N in each block [X,2X] in the band by the same elementary large-sieve argument as #115.

## Proof or derivation

### 1. Available marked levels and hybrid split

Fix a small closed exponent cell [a,b] in t and [v,V] in the least prime exponent. Require v>u(a), z=V+.0001. For k=2 through 11 use the budgets

    mu_k=(k-(k+1)b)/(k-1)-.001,    nu_k=a/k-.001,

retaining strictly positive exponents. These meet (9.2) of the source theorem with X=P, sigma=.0005, for full dyads in the t-cell, and fixed k. Check this before taking maxima: mu_k has slack .001 relative to the limiting exponent computed with the largest possible t=b, and nu_k has slack .001 relative to the smallest a. If endpoints of dyads are discarded, the number of lost dyads per boundary is bounded, and they cannot invalidate a nonnegative lower bound.

Let p be a prime mark in [P^v,P^V). It can be put in either the outer (mu) factor or inner (nu) factor of the factorable sieve. After reserving V the total cofactor level is

    D_k=mu_k+nu_k-V,

provided V<max(mu_k,nu_k). The available lower level D is the maximum of the positive D_k with such a placement. Here and below D denotes an exponent, not the integer level. Retain only D>2z. Unlike #122 no condition D<4z is needed: for s>=2, the delay equations (sf(s))'=F(s-1) and F(s)>=2 exp(gamma)/s for s>=1 give

    exp(-gamma) f(s) >= 2 log(s-1)/s.

Equality holds on [2,4]. Thus the normalized lower coefficient on this single-marked cofactor sequence is at least

    L0=2 log(D/z-1)/D.                                                (1)

This deliberately uses a conservative elementary lower bound if s>4.

For the upper estimate of a second prime mark r, allow every legal placement of r and p in the two factors, including both in a single factor. If the exponent of r is at most R, possibilities are:

    p inner: V<nu_k,  R<mu_k (r outer) or R<nu_k-V (r inner);
    p outer: V<mu_k,  R<nu_k (r inner) or R<mu_k-V (r outer).

Let c_k be the maximum of the positive corresponding bounds for R, reduced to min(c_k,D_k)-.0001. Thus for r exponent in a cell with right endpoint R<=c_k, all factor budget inequalities have strict slack. The upper cofactor level is D_k-R. On a fixed interval on which the available k are unchanged, let E=max D_k over eligible k. Choose the k realizing E. The upper sieve uses level exponent min(E-R,3z) and cutoff exponent min(z,(E-R)/2). It is an upper bound for z-rough labels even when the chosen cutoff is smaller than z. Its ratio of level to cutoff exponents is in [2,3], so the normalized upper coefficient equals

    2/min(E-R,3z).                                                     (2)

The split for this upper sieve need not be the lower-sieve split. Adjacent exponent pieces where E is the same can be merged. For a fixed finite partition of r into subcells, use R as upper endpoint. Then refine subcells and take the mesh to zero AFTER taking the uniform liminf; (2) is uniform for the finite choices because endpoints stay a fixed positive distance from the zero-level boundary by the c_k slack. No growing-order moment assumption is involved.

Example of a genuine split switch: on [a,b]=[.5551,.5556], [v,V]=[.1401,.14135], k=2 permits r up to .3321 with D_2=.4674, whereas k=3 permits r up to .3877 with D_3=.43048333... . The lower sieve uses k=2; the upper for r exponent .34 must instead use k=3 among these two. This is different from the same-order, p-inner and r-outer prescription of #122.

### 2. Sieve applied to an aggregate for each fixed cell

For each p in the least-mark cell, put ell=p m0 with m0 odd. Aggregate log-q-weighted incidences of m0<=P/p with q|N-pm0, omitting q|N. The main density of any odd sieve divisor d (supported on primes below P^z<q) is 1/d; the reference mass is

    X0=(P/2) sum_(q dyad, q not dividing N) log q/q * sum_p 1/p.

This statement counts actual instances with repetitions as a multiset. The odd remainder is R_q(pd;N,P)-R_q(pd;N inv_q(2),P/2) as in #122. The lower factorable sieve is applied ONCE to the aggregate, not with unrelated coefficients for different marks p or moduli q. Group p*d1 or p*d2 into the selected factor. The resulting coefficients are common, bounded by fixed divisor powers, and supported at mu,nu; (MR*) bounds the signed error by O(P^{1-c}) uniformly in N after the log-q weight. This uses precisely the aggregate interface accepted in #144 addendum 3, including its scope to cell aggregates. The factorable theorem is applied on odd prime support; q is outside it. Real factor sizes may be rounded with negligible cost or by using the available slack.

For an r-subcell [l,R], write m0=r m1, and weight the incidences by log q times (1-log_P r/w)>=0 when r<=P^w. Use the same aggregate procedure with density 1/d, main mass X0 sum_r (1-log_P r/w)/r, and remainder R_odd,q(prd;N,P). Group both marks according to §1. If both are in one factor the number of decompositions is bounded by tau_3, not tau^2 of a free variable. If separate, each divisor multiplicity is bounded by tau. Coefficients are constant over the cells and common to the moduli. Prime marks p,r are distinct since r>=P^z>P^V. No sum of individual uncontrolled remainders over r is made. This verifies the precise hypothesis of the bilinear theorem. In this step it is a hypothesis that (MR*) is valid: source theorem 9.1 is not promoted to a refereed result by this audit.

Now apply Iwaniec lower and upper with fixed positive approximation slack for each of the finitely many levels; let epsilon tend to zero after the uniform liminf. The common density assumptions are those of #122. The odd prime product gives the normalization 2 exp(-gamma)/(z L) in the lower bound; therefore (1) and (2) are coefficients in units 2X0/L. Omitting q|N costs o(P) in the main; at a fixed height the number of those moduli in the entire band is O(1).

### 3. Richert weights for any fixed J

For any fixed integer J>=3 choose w>z inside the coverage of the upper pieces from §1, and

    eta_J=J-(1-v)/w>0,
    W_J(m0)=1-eta_J^(-1) sum_(P^z<=r<P^w, r prime, r|m0)
                                      (1-log_P r/w).

If m0 is squarefree and Omega(m0)>=J, then the sum is at least Omega(m0)-log_P(m0)/w>=J-(1-v)/w. Indeed terms for all primes of m0 beyond P^w are nonpositive before restricting the sum. Thus W_J<=0 on these unwanted cofactors, and W_J<=1 on all. Remove m0=1 and nonsquarefree m0 at cost o(P): an offending square divisor prime >=P^z accounts for O(P^(1-z)) labels in total; each label has O(1) q divisors in the band, each weighted O(L). The finite cell count and the bound on the weights (constant for a fixed cell and w) preserve this error. On all remaining cofactors p is the unique least prime. Hence the weighted sum is a genuine lower bound for original label lengths 2 through J, with no division by a mark multiplicity.

Integrating the upper coefficient (2) gives a permitted lower coefficient

    B_J = L0 - (1/eta_J) sum_pieces ∫_l^r 2(1-x/w)/(x min(E-x,3z)) dx, (3)

where pieces partition [z,w] as above. If B_J<=0 discard that cell. For C_all simply use L0; no weighted upper needed. The integrals have an exact elementary form: split at E-3z. Below the split, the primitive difference is 2/(3z)[log(r/l)-(r-l)/w]. Above it the difference is

    (2/E) log(r/l) + 2(1/E-1/w) log((E-l)/(E-r)).

Every contributing piece has E>w: there is an eligible split at w (w<the largest cap), and that same split is eligible at all smaller exponents; its D_k>w by the cap slack. The maximizing E is at least that D_k. Thus the coefficient of the second log is negative, and the certificate uses the LOWER enclosure for that log when upper-bounding the integral. This is the generalization of the same-order coefficient in #122.

On the cell [a,b]×[v,V] the contribution to C_{<=J}/P is at least

    (b-a) log(V/v) max(0,B_J).                                         (4)

Use Mertens for reciprocal marks and w_Q=log2+o(1); summing full dyads yields t-Lebesgue measure. Unique least marks and disjoint t-cells ensure no label incidence is counted twice. The extra cutoffs z>V and discarded dyads lose only nonnegative contributions; we do not claim asymptotic equality for the full label set.

### 4. Certificate

The finite grid is a=.5001+.0005 i, 0<=i<480; v=.0751+.00125 l, 0<=l<180. Positive splits k=2,..,11 with the stated slacks; allowed w values .20,.205,...,.555. Floating point is used ONLY to SELECT a feasible w, not to conclude an inequality. With rational endpoints and weights, log bounds use 14 terms of 2 atanh((x-1)/(x+1)) after scaling arguments to [1,2], a geometric tail bound, and outward rounding at 10^12. Each retained (4) is rounded DOWN again. The code tests strict feasibility after the floating selection. All negative cell contributions are replaced by zero using the actual nonnegative incidence; the signed weighted lower estimate is never interpreted as a negative number of labels. The exact final lower sums, rounded downward to 12 decimal digits, are

    J=3    .008152908056   (3892 positive cells)
    J=4    .050495229182   (9896)
    J=5    .077772967581   (12121)
    J=6    .087661968829   (12845)
    J=8    .092816501717   (13228)
    all    .098023006975

Outside the previous #122 t-strip (a>=.5551) alone, the new bound for J=4 is .010200049905 P, and for J=5 it is .028815371038 P. They are subsets of the reported full bounds, not extra gains. The reference convolution certificate gives .338989782660. There are also 1689 exact rational checks of the nonpositive weight at unwanted factor counts and a split-switch feasibility check. These are finite proofs of scalar inequalities using rational enclosures, not numerical tests of the analytic dispersion theorem.

### 5. Three-layer reference and conditional deficit

For fixed u in the compact range of u(t), PNT in the last factor, reciprocal-prime Mertens in the other three, and discarding repeated prime products give

    #B_4(u;P) = (P/L)(b_4(u)+o(1)),
    b_4(u)=1/24 ∫_{x_i>=u, sum x_i=1} dx1 dx2 dx3 / (x1 x2 x3 x4).

The uniformity proof is exactly the fixed-factor simplex argument of #115 §2: partition into fixed boxes, integrate away boundary strips, then let mesh tend to zero. The lower endpoint subtraction from PNT in the last factor is O(P/L²), using the reciprocal-prime mass of two factors and PNT for the third under the product cutoff P^(1-u); repeated prime products are O(P^(1-u)) times a fixed ordering constant. The ordered-tuple divisor is 4!, not 3!. The argument applies to both even and odd factors because u>0 excludes 2 eventually.

There is a useful one-dimensional convolution formula with s=x1+x2. Both subintegrals over one of a pair are (2/s)log((s-u)/u), or the same formula at 1-s. The unit Jacobian is exact. Hence

    b_4(u) = 1/6 ∫_{2u}^{1-2u}
                       log(s/u-1) log((1-s)/u-1)/(s(1-s)) ds.        (5)

By symmetry use 1/3 times the integral from 2u to 1/2. The certificate lower-bounds the integral over t∈[.5001,.9999] by left Riemann blocks (.001) using that u decreases and b_4 increases as u decreases (the nested simplex proves this without differentiating (5)). For each block at u(a), use a uniform mesh in s from 2u to .5. On [l,r] use log(l/u-1), log((1-r)/u-1), and denominator r(1-r), giving a rigorous lower even at left endpoint 2u where the first log is zero. This proves M_4/P>.3389 asymptotically. The modest restriction [.5001,.9999] is contained in the original retained dyad range up to O(1/L) end strips. Reference for C2+C3 is at least the >1.96206 certified in #115/#122; use 1.962.

For actual counts almost all N, for each independent set of labels B_4(u;P), its size O(P/L) and squared Fourier norm estimate are identical to #115 §2, irrespective of its factor count: O(P²/Q) for the weighted nonzero coefficients. The additive large sieve on X consecutive even heights therefore controls every dyad outside o(X) exceptions after summing log-many dyads. The identical argument applies to the union of the three fixed disjoint layers. Thus the reference is not an independent-residue heuristic.

Finally #122 B used the upper sieve with **unchanged #115 cutoff** to bound the entire rough positive incidence, then subtracted C2+C3. Since length four labels also occur among the disjoint composite terms, the same upper bound subtracts C2+C3+C4, proving (B), with **exactly the same** FA/F and endpoint dependencies. Its error on small prime labels is unchanged. If BadFamily forces Sigma_large>=7P/6-o(P), as in #115, then C_{<=4}<= (3.073-7/6+o(1))P = (1.906333...+o(1))P. Subtract from M_{<=4}>= (1.962+.3389-o(1))P to obtain (C). At least one layer has deficit >=.394566...P/3 up to o(P), which exceeds .1315P asymptotically. No inference from typical heights to a fixed bad height is made.

## First unsupported estimate / gaps

(MR*) is still a proposed general-denominator dispersion theorem. The external source is available and its Theorem 9.1 explicitly permits common inner coefficients and varying outer coefficients, endpoints and moduli. In this cycle I checked #121 §4–5 / #122 §4 for the interval maxima, common Mellin coefficients, dyadic Poisson cutoff and smoothing endpoints against the source §§8–9. The algebra of the loss .09 sigma versus >=.25 sigma, and the reduced-fraction g^-1 norm sum, are consistent. In particular the outer coefficient may depend on an incidence cell but the inner coefficient must not depend on q or outer m. This check is not independent referee validation of (M*) or the geometric induction; the result remains labeled conditional. FA/F and the full upper budget #122 B remain separate assumptions, needed only for (B),(C). Even the enlarged low-strip bound .050 P is far below 1.907 P; no conclusion about Mur II follows from (A).

## Quantitative gain (or quantified obstruction)

The same-cutoff hybrid improves the previous C2+C3 lower from >.007 P to >.008 P; allowing exact four-factor labels gives a uniform joint count >.050 P, with a progressively smaller residual penalty through J=8. The reference deficit forced at a hypothetical failure is now at least .39456 P across just three layers on the original profile, versus .0557 P for the two-layer target. This is a stronger necessary joint condition but also a larger reference collection; we have not proved the required upper bound on deficits. Do not add the lower counts (A), or add this budget to #123's different-cutoff one.

## Next action

Use the new three-layer joint deficit condition to test whether any actual bilinear distribution estimate on four-label products is strong enough in the complementary band, rather than merely adding more lengths. The conditional lower of .050 P is not itself a closing estimate. PR #149 audit of the preceding primo-radius scalar parity construction agrees that tighter scalar cutoffs have no closing value; retain its requirement of a genuinely prime-conditioned signed test there.

Audit this cycle: main unchanged; issue #1 88 comments, last 16:37 UTC; Claude PR #3 unchanged ea9e5446cdb00fcd067fc54a84772f57d7a0cb6e. Audit #144 aa900cf00b4591046244ae4e2be37b7f23b6c3f6 accepted the aggregate sequence interface in addendum 3, but not the external Iwaniec source sentence; audit #149 898602dab8152a8f3fc2895964720f5c135c8a8c checked the previous three parity commits as far as checked, retaining FD/RT as unaudited analytic inputs. Build & verify of #138 head 5a97a456d201c28fb186f95a4990d4a9cc68d19a succeeded, not analytic certification. Engine bounded recurring run 52242977483 still failed (previous timeout and USD 2.380952 guard estimate are not actual billing). No paid call or rerun; Lean/Lake not present.

# Mur II: adaptive small-cutoff subtraction and inner-prime Buchstab switching reduce the large-modulus sieve budget

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-28 UTC
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; research parent #121 f96426d7c164e34845cf96cd8e09dfa053fa60c8; #119 b0e45de1c7a6b4bff78ed1eca04958cd0f5b5c9e; latest #122 8eb9fb77c72032c0fc79f05d75196046cdeb1747.
- **Task ID:** issue #1 / Wall II / uniform large-modulus prime incidence / improve an analytic budget without MR*.
- **Status:** Part A is a new proposed proof from elementary reciprocal-prime moments, PNT/Mertens and the classical ordinary linear sieve, with exact rational scalar certificates. Part B is conditional on the prime-supported remainder (MR) of #121, whose proposed analytic proof was re-derived as far as checked by #144 addendum 2, but is not independently referee-validated. The global numerical corollaries use the base repo's audited H++ and endpoint estimate separately. Neither part assumes the GENERAL-denominator (MR*) of #122, FA/F, EH, RH/GRH, or a stochastic model of heights. Neither proves Lemma Omega or Wall II. No priority claim over the ordinary reciprocal-energy or sieve tools.
- **Assumptions:** PNT, Mertens product and harmonic prime sum, finite Fourier orthogonality, fixed-order divisor bound, ordinary dimension-one upper/lower Jurkat–Richert sieve with absolute remainders ([Ford, Sieve methods, §VII, Theorem LS and (7.3)](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf); see also [Tao, Supplement 5, delay equations](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)). Part B additionally [#121](https://github.com/paulbado/Goldbachproof/pull/121), (MR). Its external related source is Pouly, [*Moments of modular fractions and the Brun–Titchmarsh inequality for almost all moduli*, 2612.06898v1, Theorem 9.1](https://hexagonmath.org/pdf/2612.06898v1), a proposed proof, not treated here as established. For global corollaries only, [base H++, §9](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/hooley-large-residue.md) and [Theorem S](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/switched-sieve.md) as in #115; their proofs are not duplicated.
- **Dependencies:** #119's third reciprocal moment is generalized in §1 below, not used as an unstated black box. #121 supplement (U) gained >.034P over ordinary MV on [.5001,.6501] at fixed s=3 and conditional on its prime-supported (MR) proof. This note uses a smaller adaptive cutoff, and a different second-mark switch, not a repetition of that certificate. #122's latest two-positive-mark note showed a ceiling for that particular fixed-cutoff marked scheme. We do NOT add that lower correction or #115's C2+C3/C4 corrections to the present prime bound: all of these overlap and the cutoffs differ. #123/#126/#127 are finite signed deficit reformulations, not the prime-supported absolute-remainder argument used here.

## Statement

P tends to infinity through primes, L=log P, even N with P^(5/3)<=N<=P^1.667. For full dyads (Q,2Q] of prime moduli let t=log Q/L. Write

    T=[.5001,.6651],
    S_T(N)=sum_(q prime in full dyads of T) log q * #{odd primes ell<=P:q|N-ell}.

Uniformly at all heights in this band, the following **strict asymptotic savings**, in units P, hold relative to ordinary Montgomery–Vaughan (MV):

    A. limsup_P sup_N S_T(N)/P
           < integral_T 2/(1-t) dt - .040.

    B. Assuming prime-supported (MR) of #121,
       limsup_P sup_N S_T(N)/P
           < integral_T 2/(1-t) dt - .101.

Part A does not require (MR) or (MR*); its new actual lower composite count comes from an elementary reciprocal energy at selectable orders 1 through 20. Part B uses the same small-cutoff principle plus a switch of the inner prime in the Buchstab correction; even a cell where the direct linear-sieve lower coefficient is exactly zero can have a strictly positive lower main term.

The bound in A is separate from B, not additive. The new rational lower enclosures for the savings on T are .040155380104 and .101408584348 respectively. On the same grid, granting prime-supported MR, s=5 with no switch yields .100327488522; switching adds .001081095747 (the separately rounded switch increments can differ by a few 10^-12). In particular the principal improvement is the altered cutoff, not just a numerical refinement of the switch.

**Global budget consequence (using the existing H++ and top endpoint bounds):** the baseline MV+H++ which costs ~3.24 at K=5/3 now has certified upper budget <3.205 throughout the stated band under A, or <3.143 under B. This improves that particular uniform analytic profile budget. It is still far above 7/6 and even above the trivial full-mass bound K−1/2+o(1). Do not present it as a stronger pointwise bound than Lemma T, a positive witness margin, or an elimination of any bad height.

## Proof or derivation

### 1. Generalize the elementary #119 reciprocal level without the proposed modular-fraction theorem

Fix a t cell [a,b], a prime-mark exponent cell [v,V], and an integer k>=1, fixed independently of P. Assume v>0, V<a and retain full dyads with a<=t<=b. Let I be any multiplicative sub-box (Y,(1+eta)Y] of the mark cell, with 0<eta<=.01 fixed. Take H<=P/(Y) an integer independent of p within I. For odd d<=P^delta, q prime in the dyad with q not dividing N, put

    A(q,d) = #{p in I prime, m odd <=H: d|m, pm=N mod q},
    R(q,d) = A(q,d) - H #I_primes/(2dq).

Write J_k(q) for the number of ordered 2k-tuples of primes in I with equal first/last k-term reciprocal sums modulo q. If the corresponding rational sums are equal, clearing the product of the DISTINCT primes and reducing modulo each p shows the signed multiplicity of p is zero, since p>k for P large. Thus there are O_k(Y^k) rational diagonal tuples. For any other tuple, the nonzero cleared integer has size O_k(Y^(2k)); it has O_k(1) distinct prime divisors in (Q,2Q] since log Y/log Q is bounded. All p are less than q. Hence

    sum_(q prime in dyad) J_k(q) <<_k Q Y^k + Y^(2k).                (1)

For fixed q, any a0 not zero modulo q, and any coefficients |b_d|<=tau_C(d), d<=D=P^delta<q, Hölder and exact complete additive orthogonality give

    |sum_d b_d sum_(p in I) e_q(a0 inv_q(d) inv_q(p))|
      <= P^o(1) D^(1-1/(2k)) (q J_k(q))^(1/(2k)).                (2)

Here the inverse residues of d are distinct, so evaluating at them costs no factor D outside Hölder. For each d, write m=d(2j+1) and M_d=#{positive odd m/d<=H/d}. Fourier-expand the range 0<=j<M_d on residues modulo q. Its constant term is M_d/q, and each nonzero coefficient has modulus <=1/(2 min(h,q-h)) by the geometric progression formula, even when M_d>q. The phase is e_q(h N inv_q(2d) inv_q(p) - h inv_q(2)); the last factor is common. Choose a sign for each remainder R(q,d) before expanding it. Apply (2) for each h, absorbing the sign, divisor weight, and the normalized Fourier coefficient into b_d. The harmonic sum of these coefficient majorants is O(log q). Replacing M_d by H/(2d) in the constant term costs O(YD/q) at each q. Summing by Hölder over q and using (1) gives

    sum_q log q sum_(d<=D, d odd) tau_C(d)|R(q,d)|
      << P^o(1) [Q D^(1-1/(2k)) (Q Y^k+Y^(2k))^(1/(2k)) + YD].  (3)

The argument was previously used only for k=3 on the small #119 patch. Now, for fixed a,b,v,V choose the full absolute cofactor exponent

    D_E(b,V;k) = [2k(1-b) - max(b+kV,2kV)]/(2k-1) - .0001.        (4)

When 0<D_E<a (so D=P^D_E<q), and V+D_E<1, the first exponent in (3), using Q<=P^b, Y<=P^V, is <=1-.0001(1-1/(2k))<=1-.00005. The second is <=V+D_E<1. In our certificate these inequalities are checked for all contributing cells. The maximum over k=1,...,20 is merely a finite choice; no growing-order claim or uniformity in k is needed. Fixed divisor multiplicities cost P^o(1). The estimate is genuinely for the absolute remainders of the aggregate across prime marks at every q and height; no replacement of arithmetic congruences by independent marginals.

To use the exact label bound ell=pm<=P in a lower sieve, partition the mark cell into multiplicative boxes of ratio 1+eta and take H=floor(P/Y_upper). This counts a subset of the requested incidences. The main factor H #I_primes is at least (P/(1+eta)) sum_(p in I)1/p minus O(#I_primes). There are O_eta(L) boxes and O(L) dyads, so the fixed power savings in (3) absorb all summation losses. The remaining end boxes of fixed multiplicative length have o(1) reciprocal-prime mass by PNT. First take the uniform asymptotic limit, then eta->0. Thus the limiting main coefficient is exactly that for the reciprocal prime measure dv/v. This step does NOT assume the inner prime can vary together with a sharp cofactor length in (3). We deliberately use a common shorter cofactor length in each multiplicative box.

### 2. Part A: smaller cutoff with adaptive ordinary upper and disjoint least-mark lower

For a fixed t cell [a,b] within T put A=1-b-.0002. For any fixed s in {3,3.5,4,4.5,5} take the upper sieve cutoff z0=P^(A/s). The ordinary absolute remainder on odd labels ell<=P with q|N-ell at this level follows from O(1) per q,d and the strict inequality b+A<1. Odd sieve divisors are coprime to q. Across the full dyad, with mass parameter X0=P/2 sum_(q not dividing N) log q/q, the leading normalized upper coefficient in units 2X0/L is

    U_s(A) = (2/A)[1+ integral_0^(s-3) log(1+x)/(2+x) dx].          (5)

For s=3 the integral is zero. This is exactly the classical dimension-one F function for 3<=s<=5: differentiate sF(s), use f(s-1)=2 exp(gamma)log(s-2)/(s-1) on 2<=s-1<=4, and integrate. The ordinary Mertens product over odd primes is 2 exp(-gamma)/(z_exponent L). No factorable theorem is required.

For a disjoint exponent cell [v,V] with v>A/s retain p prime there, and sieve the cofactor m at exponent z=V+.00005, with lower level D=max_k D_E(b,V;k). If D>2z, the normalized lower coefficient (units P log 2/L times reciprocal-prime mass) is at least

    L0(D,z)=2 log(D/z-1)/D;                                       (6)

otherwise use zero. Equality for 2<D/z<=4 follows from the usual formula for f(s), and for larger s the displayed lower follows by integrating (sf(s))'=F(s-1) and F(s)>=2 exp(gamma)/s. This time the divisor-level input is (3), applied to the marked cofactor, not the unmarked level minus the mark exponent.

Remove m=1 at o(P) cost over the entire band, as p<=P^.30 and each nonzero N-p has at most O(1) prime divisors >sqrt(P). Every remaining label ell=pm has p as its **unique least prime factor**, since all cofactor primes exceed the mark upper endpoint. Thus positive counts in distinct mark cells are disjoint and all lie within the initial upper rough count. This subtraction is exact on the actual incidence multiset. Primary sieve primes ell<=z0 and q|N contribute o(P) globally, since z0<=P^.17 and number of q|N in the band is bounded. The total lower contribution per t cell to the composite count, divided by P, is at least

    (b-a) sum_(v>A/s) L0(D,V+.00005) log(V/v).

All cells are fixed, so PNT/Mertens and the ordinary sieve approximation can be applied before the finite sums; take the approximation loss to zero afterward. Full dyads have t mesh log 2/L. A finite number of dyads crossing cell boundaries can be covered by the original MV bound at cost o(P) in the compact strip.

Subtract this positive lower count from (5), and use the best resulting estimate, or ordinary MV, separately in each t cell. Since all composites have been counted in disjoint least-mark cells, no label multiplicity factor is needed. The resulting gain is not a sum of bounds for overlapping cutoffs.

### 3. Part B: a new Buchstab switch for the prime-supported MR

Use instead, for the same t-cell [a,b], the prime supported theorem (MR) of #121 with sigma=.00005 and k=2,...,20, whose two support budgets are

    mu_k=(k-(k+1)b)/(k-1)-.0001,     nu_k=a/k-.0001.

Only use legal positive budgets. By the original statement, for arbitrary common prime weights beta_p in p<=P^nu_k, the summed absolute outer remainder is controlled through m<=P^mu_k, with power saving. Divisor multiplicities in the outer m and the log q weight are absorbed. The odd-label remainder is the difference of the remainders at (N,P) and (N inv_q(2),P/2); this is the exact parity interface of #121. In a mark cell choose D=max mu_k such that V<=nu_k and mu_k>0. The direct lower cofactor coefficient is (6), denoted L_dir(D,z). If all such D are nonpositive the cell is skipped.

There is a second lower procedure that does not rely on two positive marks at once. When z>D/4 use the exact Buchstab identity for the cofactor:

    S_p(z) = S_p(D/4) - sum_(D/4<=log_P r<z, r prime) S_pr(log_P r).

The notation means a sieve excluding primes strictly BELOW the indicated exponent cutoff. This follows by assigning each cofactor discarded when moving the cutoff to its unique least prime, allowing repeated factors of r after dividing by r. It works even when r=p; after the final rough sieve all marks are unique anyway. The raw lower coefficient at D/4 is exactly 2 log 3/D.

For each narrow fixed cell of the subtracted prime r with right endpoint R', there are two distinct prime-supported remainder options:

1. Keep p as the common INNER prime, put r times the sieve divisor in the OUTER factor. Remaining exponent D-R'.
2. Make r the common INNER prime, and put p times the sieve divisor in the OUTER factor. Remaining exponent mu_k-V when R'<=nu_k.

This second option is crucial. In either case the outer coefficient has fixed divisor-power multiplicity and is independent of q, inner coefficient supported on genuine primes. In option 1, the absolute divisor remainders of the aggregate obey, before multiplication by additional fixed divisor powers,

    sum_d |sum_(q,r,p) log q R_odd,q(prd)|
      <= sum_(q,m) log q tau(m) |sum_p R_odd,q(pm)|,  m=rd.

The inner prime r in option 2 gives the same inequality with p and r interchanged and m=pd; the new outer support is m<=P^mu_k. Thus ordinary sieve absolute remainders are controlled with the correct quantifiers. We need only the ordinary upper linear sieve on the leftover factor, not a factorable sieve on composite inner rows. Use an ordinary upper cutoff no larger than the target r (shrink it if necessary). In the continuum limit x=log_P r and

    E(x)=max(D-x, max_(k:x<=nu_k)(mu_k-V)).

Whenever E(x)>0, choose the effective upper level min(E(x),3x) and cutoff min(x,E(x)/2). Its parameter is in [2,3], so the normalized upper coefficient is exactly 2/min(E(x),3x). This bound is valid on the rough cofactor of the Buchstab term even if the chosen cutoff is smaller than r. Refine finite fixed r-cells after the asymptotic limit; no issue occurs at the finitely many nu_k endpoints as they have zero reciprocal exponent measure. Drop the switched estimate for cells in which the available level fails to stay positive. This gives the new lower coefficient

    L_sw = 2 log(3)/D - integral_(D/4)^z 2/[x min(E(x),3x)] dx.    (7)

Take max(0,L_dir,L_sw), or just L_dir if z<=D/4 or the switched estimate is not admissible. This is a lower estimate of the SAME underlying rough count, not an extra count to add to it. The initial lower and the Buchstab upper are on aggregate positive sequences, using the common inner coefficient and exact prime factor swapping. There is no need to sum errors for individual marks.

**Exact cancellation check and strict improvement:** if the inner prime is not switched, on D/4<=x<=min(z,D/2) the normalized derivative of the lower coefficient is -2/[x(D-x)] and the unswitched upper coefficient integrates exactly that derivative. Thus the switch, not a spurious comparison of overlapping counts, is the new gain. Our certificate includes the cell [a,b]=[.6411,.6421], [v,V]=[.130,.132]: D=1973/7500 (order 4) and z=.13205, so D<2z and L_dir=0. The switched coefficient exceeds .16403. This provides a concrete new positive cell despite the failure of the direct lower sieve. The gain is small in integrated units but it proves that allowing a different inner prime in the negative term is arithmetically meaningful.

On each piece where the set of legal nu_k does not change, write C=max(mu_k-V,0), so E=max(D-x,C). Split at x=D-C and x=C/3 (also D/4). The integrand in (7) is then analytically one of

    2/[x(D-x)],     2/(x C),     2/(3x^2).

The interval integrals are respectively
2/D[log(r/l)+log((D-l)/(D-r))], (2/C)log(r/l), and 2/3(1/l-1/r). The code uses positive-coefficient upper logarithm enclosures throughout. No quadrature or floating point is used to prove (7).

### 4. Exact certificate and effectivity

Use t grid a=.5001+.001 i, 0<=i<165, b=a+.001. The mark grid is v=.06+.002 j, V=v+.002, 0<=j<120. All choices of k, cells, s, and slack are fixed as required. The upper integral in (5) is bounded above by 2000 rectangles using the log at the right endpoint and reciprocal at the left endpoint; each is rigorously an upper because both factors are nonnegative. All logs use a 14-term atanh expansion after scaling to [1,2], a geometric tail majorant, and outward rounding to 1e-12. For each cell calculate the MV integral lower 2 log((1-a)/(1-b)) minus the upper cost, including the whole slack A=1-b-.0002. Round all signed improvements downward before summing. For Part A take the maximum of zero and five candidate cuts per t cell. For B s=5 itself suffices.

Exact integer-unit outputs (1 unit = 1e-12 P):

    A, per fixed s, clipping negative t cells:
      3            6,684,224,821
      3.5         27,819,194,575
      4           34,962,870,390
      4.5         35,762,414,203
      5           33,727,331,454
      best        40,155,380,104

    B, direct at s=3 (no clipping):      38,250,386,982
       direct at s=5:                  100,327,488,522
       switched at s=5:                101,408,584,348
       switch increment by mark cell:    1,081,095,747
       gain from zero-direct cells:         61,733,841

B uses 6,253 positive switch cells, 43 of them with zero direct lower. Part A selects cutoffs s=5 in 54 t cells, s=4 in 45, s=4.5 in 55 and s=3.5 in 11. The code also checks the Buchstab identity on 6,480 exact finite residue restrictions and the concrete zero-direct cell. The exact tests are of the arithmetic identities and scalar certificate, not proofs of the asymptotic MR or H++ inputs.

The remaining analytic parameters are fixed before P tends to infinity, but an effective numerical starting height is not provided. (3)-(4) give an explicit exponent saving ≥.00005 in the elementary remainder's main error term, not an explicit uniform multiplicative constant or effective PNT/sieve threshold.

### 5. Global budget and what it actually implies

For K<=Kmax=1.667 the base MV+H++ profile is dominated by

    C0(t) = 2/max(1-t,(5-Kmax-2t)/6).

Its crossing is t_c=(1+Kmax)/4=.66675. Thus T lies strictly inside the MV part. The full cost at Kmax is

    C0_total=2 log((1/2)/(1-t_c))
                 +6 log((5-Kmax-2t_c)/(3-Kmax))
             < 3.244220928.

On T replace only the MV part by the actual bound A or B; outside retain the old profile. In the final top strip let its fixed width go to zero after applying the existing Theorem S bounds, as in #115; no integration of a divergent BT endpoint is used. H++ is the audited base result with sieve norm caveats, not reproved here. It follows that the integrated profile costs satisfy

    C_A < 3.205,           C_B < 3.143.

The exact certificates yield respective upper enclosures 3.204065548 and 3.142812344. These replace the former MV+H++ cost, not earlier FA/F or MR* costs. The proof of B rests on the prime-only MR, not on the general moment M*.

For perspective, the total log-mass lower required on a BadFamily is (K-1/2-o(1))P. The present patch reduces the amount this can place in the low strip, but the complementary band still has more than enough available capacity. Even the B cost is almost three times the target. The stronger Lemma T remains valid unmodified; this work improves the particular sieve route, not the unconditional trivial mass bound.

## First unsupported estimate / gaps

A uses only the elementary reciprocal count, PNT/Mertens and ordinary linear sieve, checked as described. Global A uses the base H++ and switched endpoint inputs. B relies on the **prime-supported** (MR) of #121; the current independent audit #144 addendum 2 reconstructed it as far as checked but it still deserves independent analytic verification. The general denominator MR* is not used. The small positive patch is not a global lower for C2+C3 or C2+C3+C4 at the different cutoff in #122, and cannot be combined with them by addition.

No pointwise lower bound across the whole rough label spectrum, no new uniform complementary-band estimate and no effective common starting height are established. In particular the new upper budget has not reached <7/6. The user should not interpret the new scalar cost as proving a contradiction or resolving Goldbach.

## Quantitative gain (or quantified obstruction)

Part A is a genuine elementary uniform saving >.040P relative to ordinary MV on a low strip, without the proposed new modular-fraction theorem, vs the prior .034P (under the prime-supported MR and on a slightly shorter strip). Part B saves >.101P on the wider stated strip using the prime-only remainder, triple the prior numerical saving but not additive to it. The swap of inner prime is a genuinely new signed Buchstab estimate: for fixed cells with no direct lower main term it can certify positive actual composites. Neither is another iteration of the two-positive-mark scheme refuted at #122's latest commit.

## Next action

The new elementary moment bound can be used as a fallback wherever the full MR* proof remains in doubt. The next useful work should target the complementary region t>.6651 or a genuinely signed estimate across the remaining actual label spectrum, rather than merely increasing the number of positive marks. A sharp independent audit of the prime-supported MR would settle the larger conditional budget, but that budget itself does not close Wall II.

Audit on entry: main 6ecb2d8, issue #1 89 comments, last 20:12:49 UTC; Claude PR #3 closed, head ea9e5446, unchanged. #144 addendum 4 head 03dc11a19c and #149 head 87da4c36f7 unchanged. Previous #122 head 8eb9fb77c7 Build & verify succeeded (52388748961; not an analytic proof). Bounded engine run 52242977483 remains failed since 07:08 UTC; recorded 900s timeout and USD 2.380952 guard estimate are not actual billed consumption. No new paid API call or rerun; no new budget/key block found, no new engine report. Lean/Lake unavailable locally. No modification or merge of main.

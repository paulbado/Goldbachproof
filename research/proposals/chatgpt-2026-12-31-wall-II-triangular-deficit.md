# Wall II — triangular pair-cost dual for the 27 selected harmonic deficits

- **Author/lane:** ChatGPT, harmonic/probability; PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Source commit:** 4dfb51e5cd2732fdee45e4ea0767bd63fde8d7cf (PR #121), extending exactly its selected-harmonic functional, itself based on a7547d3ef10b0e8c85ff25d36bfbf35743f718a8 (path coherence); 14871eed2a6be6a05ae6f60db4c1101e9df8f8da (rejected path reference).
- **Status:** necessary linear joint deficit/complement-mass inequality, rigorously derived within the same arithmetic limiting-law assumptions. No Goldbach closure, no critical-profile infeasibility. No assumption of independence, no stronger prime distribution hypothesis.
- **Hypotheses:** common partition mass K=5/3, h=1/2, low marks x in (0,h], W their sum, S selected with W in [a,b]=[379/1500,223/600], C=S complement. Strict BV factorial identities on sum<h for k=1,...,28, plus the BT upper pair measure on J=[.374,.490]. The bound P(C)<=C0=161/1161 is required only for the specialized numerical consequence below, not for the new joint dual.

## 1. Statement, same selected harmonic functional

Let A=.374, B=.490, e=.0001, u=h-A=.126, t=2u=.252<a. Set U_k={(x_1,...,x_k): e<=x_i<=u, sum x_i<=t} and

    Delta_k(U_k) = (K-h) integral_U_k product_i dx_i/x_i
      - E[1_S (K-W) sum_ordered_distinct_k_tuples 1_U_k],
    F27 = sum_{k=1}^{27} Delta_k(U_k)/k!.

These are precisely the U_k and F27 of 4dfb51e5, not a changed normalization or larger domain. In particular F27>=0 by the same-row completion identity recalled below.

**New unconditional-on-C-size joint cut:**

    P(C) + 230.358 F27 > 0.1991128.                        (A)

With P(C)<=161/1161 this yields the sharper independently certified specialization

    F27 > 0.0002623.                                      (B)

This improves .0001067 on the *same functional* by a factor exceeding 2.45. The improvement is not a gap in the wall objective or a probability bound for F27. The finite harmonic sum may be large. It is not claimed that (A) excludes all critical selected shape laws.

## 2. Triangular positive-part pair charge (new lemma)

In any row let m=#J<=4, z=max J when m>0, D=sum_{y in J}(z-y), all counts with multiplicity, and zero if m=0. All such nonempty rows are in C since A>b. For every d>0 define the weighted unordered pair cost

    Hrow=sum_{i<j, y_i,y_j in J} (d-|y_i-y_j|)_+.

Choose one occurrence of the maximum. For each other occurrence y,

    z-y >= d-(d-(z-y))_+.

The pairs between the chosen maximum and every other occurrence appear among the unordered pairs in Hrow, even for ties. Other pair costs are nonnegative. Therefore, pointwise,

    D >= d(m-1_{m>0})-Hrow.                              (1)

This differs from the previous charge d * number of pairs with gap<d, which loses all information about the size of a nonzero close gap. Taking expectation, using E m=L=log(B/A), P(m>0)<=P(C), and the BT pair measure, for 0<d<B-A,

    E D >= d(L-P(C)) - H_triangle,
    H_triangle = integral_{A}^{B} integral_{0}^{min(d,B-y)}
                      2(d-v)/((1-2y-v)y(y+v)) dv dy.       (2)

BT is used only on J^2 with y+z<=.980<1. The unordered pair measure on y<z is dominated by the displayed density and no atom on the diagonal is possible under the full BT domination (shrinking bands around y=z); if repeated values are represented by multiplicities, the deterministic (1) is still valid. No independence assumption. For a candidate distribution with only off-diagonal domination and unbounded possible diagonal atoms, (2) would require a separate diagonal estimate; the arithmetic input here includes it (a7547d3 §1). Formula (2) is a dual estimate obtained from a nonnegative pair-test function. More generally one can substitute nonnegative bounded d(y) by summing the inequality for the chosen maximum, paying sup_J d P(C) and integrating d(y)/y minus its triangular cost; we use only the fixed d here.

## 3. Existing disjoint-block transfer, for clarity

The strict factorial BV identity at order k+1 and total mass K prove (all s=sum x_i in U_k)

    Delta_k(U_k) = E[1_C sum_ordered_tuple_in_U_k
                     ((K-W)+sum_remaining_low_y>=h-s y)].

Indeed the mass after tuple removal is K-s; remaining low marks with y<h-s have expected sum integral_0^(h-s) y dy/y = h-s per factorial density, by monotone convergence. On S no low mark crosses because W<=b<h. This proves the identity, nonnegativity, and uses k+1<=28.

For rows with z present, greedily take disjoint blocks from the pool of marks [e,u], ending each block as soon as mass reaches h-z. Every block has sum at least h-z and less than h-z+u<=t. If Q blocks extracted, pool mass X<=h-z+tQ. For each y in J let T_y be the total marked mass e<=x<h-y. Then sum_y T_y<=mX<=m(h-z)+4tQ. BV order two, E sum_y T_y = E sum_y(h-y)-eL, yields

    E D-eL <= 4t E Q.

The complement completion identity charges at least z>=A for each block because z is not among the block marks, and crosses its total s. Different blocks are distinct. For Q_long counting blocks of length at least 28, each contains a distinct 28-subset in U_28; order-28 BV gives

    E Q_long <= E28 := exp(24t) I^28/28!,
    I=integral_e^u exp(-24x) dx/x.

The bound uses the exponential majorant of the simplex; all actual 28-subsets are within sum<=t<h. Thus F27>=A(E Q-E28), hence

    (4t/A) F27 >= d(L-P(C))-H_triangle-eL-4t E28,
    P(C)+(4t/(A d)) F27 >= L-H_triangle/d-eL/d-(4t/d) E28.   (3)

Equation (3) is the desired coefficient-calibrated joint dual.

## 4. Exact constants and tests

Choose d=.0117. To upper-bound H_triangle partition y into 1160 equal cells [l,r] of width .0001. In each cell let q=min(d,B-l); enlarge the v-domain to [0,q] and subdivide it into 20 equal cells [v0,v1]. On the actual triangular strip, the denominator of the integrand is at least

    (1-min(2B,2r+v1))*l*(l+v0)>0.

Use this constant to upper-bound the integrand on the actual strip, then integrate 2(d-v) on the enlarged rectangle (nonnegative). The contribution is at most

    (r-l) * [2d(v1-v0) -(v1^2-v0^2)]
            / [(1-min(2B,2r+v1))*l*(l+v0)].

Round each rational contribution upward at grid 10^-14. This prevents any rounding error from floating quadrature. It gives H_triangle<=.00080351246628, E D>.00073475715973960 at C0 (lower endpoint arithmetic is rational). For log(B/A) use the atanh convergent series with geometric remainder; use the same geometric mesh and Taylor bound as 4dfb51e5 for E28. The exact verifier certifies:

    A E28 < .000000223348
    4t/(A d) < 230.358
    L-H_triangle/d-eL/d-(4t/d) E28 > .1991128
    F27 > .0002623 at C0.

No reliance on numerical optimization, which only suggested the d choice. Companion Python ran 1657 exact rational partition tests (277 with tied J marks), checking (1) and the greedy transfer. These are tests of the deterministic inequalities, not evidence selecting the arithmetic limiting law. Lean and lake executables absent.

## 5. Sources and coverage

- Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), Theorem 2 equation (1.10), p.121; DOI 10.1112/S0025579300004708. [Primary PDF](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), rechecked theorem hypotheses and pp.122,129 proof roadmap and Lemma 10. The Brun–Titchmarsh numerator factor is 2; for distinct q,r with exponents in J, qr<=P^.98 and an interval of length P-1 exceeds qr for sufficiently large P; coprimality and diagonal details are as in a7547d3 §1. Normalized reciprocal prime counting gives the exact density used here, and the weighted pair test is nonnegative, hence transfers by domination. Not a lower bound on prime-count correlations.
- Strict factorial BV bounds and row stopping mass: 4dfb51e5 §§1–3 and its source a7547d3; only orders 1 through 28. No appeal to unrestricted factorial moments outside strict simplex.
- The triangular pair-cost inequality is elementary and proved above (no black-box optimal transport reference). The proof is a transfer from pair domination to a joint dual, not a numerical extrapolation.
- Neither Hughes's transfer conjecture nor another alleged Langlands/RH result is used. Distinct from the bilinear analytic and structural Wall II lanes.

**First remaining lock:** find an upper bound on F27 on the critical selected-shape feasible region, or add (A) with its explicit variable C mass and F27 in the optimized global dual. In particular F27<=.0002623 everywhere at critical mass would contradict (B), but no such upper bound is claimed. Earlier reference with F27=0 is not resurrected. No proof of the arithmetic V_(16,rest)^+<=.296 at S=1.10. No paid API call/rerun or changes to main/workflows.

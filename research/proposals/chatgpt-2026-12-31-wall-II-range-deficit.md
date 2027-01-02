# Wall II — range charge and last-index crossing witnesses for the SAME F27

- **Author/lane:** ChatGPT (arithmetical/combinatorial deficits); PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Source commit:** 25bc3de5c74679064e720fe61c44f4e6acbeffe0 (PR #121); same F27 introduced in 4dfb51e5cd2732fdee45e4ea0767bd63fde8d7cf, strict BV/BT law in a7547d3ef10b0e8c85ff25d36bfbf35743f718a8.
- **Status:** rigorously derived continuum joint deficit/complement-mass inequalities under the previously stated arithmetic limiting-law assumptions. No critical-law infeasibility or proof of Goldbach.
- **Dependencies:** exactly the strict factorial BV identities of orders 1 through 28 on sum < 1/2, the full pair Brun–Titchmarsh domination on J², total partition mass K=5/3, and the given selected event normalization. No additional prime-distribution hypothesis, no independence. Cumulative crossings measured by occurrence indices, not numerical marks; no order 29.

## 1. Exact lock and new quantitative result

Use precisely the notation of 25bc3de5: h=1/2; a=379/1500; b=223/600; W=sum of low marks x in (0,h], S selected only if W in [a,b], C=S complement; c=P(C). The critical regime is c<=c0=161/1161. Take A=.374, B=.490, J=[A,B], eps=.0001, u=h-A=.126, t=2u=.252, L=log(B/A); U_k={eps<=x_i<=u, sum_i x_i<=t}. Let

    Delta_k=(K-h) integral_{U_k} product dx_i/x_i
             - E[1_S (K-W) sum_ordered_distinct_tuples 1_{U_k}],
    F27=sum_{k=1}^{27} Delta_k/k!.

This is exactly the same functional, domain and normalization as 25bc3de5. For all admissible laws, regardless of criticality,

    c + 57.5895 F27 > .1991128,             (A)
    c + 56.14974 F27 > .19801837.           (B)

At c<=161/1161 the exact arithmetic yields F27>.0010494 via (A)'s underlying unrounded inequality, and

    F27 > .0010569.                        (C)

The last bound improves the previous .0002623 on the identical functional by a factor exceeding four. (C) uses the piecewise triangular charge from (B). These are necessary linear cuts and do not exclude the critical feasible region as long as no upper bound on F27 is available.

## 2. Range via adjacent triangular charges

Sort all occurrences y in J: y1<=...<=y_m; m<=floor(K/A)=4. All rows with m>0 lie in C because A>b. Set R=y_m-y_1 if m>0, and R=0 otherwise. For any measurable d:J→[0,D], consider

    Hrow=sum_{i<j} (d(y_i)-(y_j-y_i))_+.

For m>0 sum the pointwise inequalities for adjacent pairs:

    R = sum_{i=1}^{m-1}(y_{i+1}-y_i)
      >= sum_{i=1}^{m-1} d(y_i) - Hrow
      >= sum_{i=1}^{m} d(y_i) - D - Hrow.

The first inequality remains true for ties; m=0 gives the correctly zero bound with D*1_{m>0}. Using strict BV order 1 and full BT pair domination (see prior source a7547d3 and 25bc3de5),

    E R >= M_d - D c - H_d,                           (1)
    M_d = integral_A^B d(y) dy/y,
    H_d = integral_A^B integral_0^min(d(y),B-y)
                    2(d(y)-v)/((1-2y-v)y(y+v)) dv dy.

The BT density is for ordered pairs restricted to y<y+v, hence counts unordered pairs once. Any diagonal pair mass is zero under full measure domination (not merely off-diagonal domination); the deterministic adjacent inequality nevertheless handles ties. Here y+z<=.980<1, so denominators are uniformly positive.

## 3. Absolute deviation and positive-part debit

Let X=sum of every pool mark eps<=x<=u. For each y in J put r_y=h-y and T_y=sum_{eps<=x<r_y} x. Then eps<r_y<=u and T_y<=X. Strict BV order 2, by integrating the marked first moment with x+y<h, gives exactly

    E sum_y T_y = integral_A^B (r_y-eps) dy/y
                = E sum_y r_y - eps L.

The triangle inequality for the two extreme J occurrences gives pointwise sum_y |X-r_y|>=R, also when m=0 or 1. Since E sum_y (X-r_y)>=-eps L, summing 2 z_+=|z|+z and applying (1) yields

    2 E sum_y (X-r_y)_+ >= M_d - D c - H_d - eps L.   (2)

This retains the multiplicity across all tall marks; it does not charge only the largest and does not lose a factor of four from pairing each positive deviation to the same packing.

## 4. New witness injection, avoiding order 29

In each row, enumerate the finite small pool x1,...,xn by any deterministic ordering (ties can be handled by distinct occurrence indices). For each y in J and each index i with cumulative prefix p_i>=r_y, form a backward greedy witness: take x_i and add x_{i-1},x_{i-2},... until the sum first reaches r_y. Such a witness exists by p_i>=r_y. If x_i>=r_y its singleton sum is <=u; otherwise the sum at crossing is <r_y+u<=t. Thus it is a nonempty subset in U_k for its length k and its last index is i. For fixed y these witnesses are all distinct. If Q_y is their number, mass before the first such index is <r_y, so

    (X-r_y)_+ <= u Q_y.

This inequality also holds for no witnesses, when X<r_y. The witnesses need not be disjoint. The old disjoint-block argument was unnecessarily expensive here.

The entire complement completion identity of 25bc3de5 §3 is

    Delta_k = E[1_C sum_ordered_tuples_in_U_k
                ((K-W)+sum_remaining_low_z>=h-s z)], s=sum tuple x_i.

Indeed after a tuple in U_k is removed, the remaining total is K-s. The expected sum of remaining low marks z<h-s equals h-s times the strict factorial BV k-density (by order k+1 and monotone convergence). On S, W<=b<h implies no remaining low mark can cross above h-s. Thus the identity is exact and nonnegative.

For each witness attached to y we have s>=r_y, equivalently y>=h-s, and the occurrence y is distinct from the tuple (A>u). The row is in C. All k! orderings cancel the 1/k! in F27. A single witness subset reused for another y still pays both marks: they are distinct contributions to the inner sum by occurrence, not repeat counting a single mark.

For fixed y and witness length >=28, retain the last 28 occurrence indices. They give a 28-subset in U_28 since all x_i>0 and original witness sum <=t; its largest index remains i. Hence each y has an injection from its long witnesses to U_28 subsets. Across y's the number of long witnesses is bounded by m times the number of U_28 subsets, at most 4 times. This is the only factor of four needed, and does not require BV at order 29. The BV order-28 upper via exponential majorization gives

    E[number of U_28 subsets] <= E28,
    E28 = exp(24t) (integral_eps^u exp(-24x) dx/x)^28 / 28!.

Since every short witness carries y>=A, dropping all other nonnegative terms,

    F27 >= A E sum_y Q_y - 4 A E28
         >= A(M_d - D c - H_d - eps L)/(2u) - 4 A E28.

Equivalently for D>0,

    c + (2u/(A D)) F27 >= (M_d-H_d-eps L)/D - (8u/D) E28. (3)

All constants and quantifiers are independent of the admissible law. No asserted existence or independence of an arithmetic-compatible law.

## 5. Exact certificates, not numerical quadrature

For (A) use d(y)=D=.0117; for (B) D=.012 and partition J into cells [l,l+.0001) with midpoint z=l+.00005 (the singleton B endpoint may be assigned the last cell, or any value in [0,D], since it has zero first/pair measure). Set

    d(y) = min(.012, .011-.39*(z-.474)) if .471<=z<.483,
           .012 otherwise.

The second choice was suggested by approximate optimization, but the proof of the stated constants does not use that optimizer. The attached standard-library Python script uses rational arithmetic: lower bound d(l) log((l+.0001)/l) via atanh series; round down at 10^-14. For H_d enlarge the v-cell to vmax=min(d(l),B-l) and subdivide into 20 equal subcells [v0,v1]. On the actual triangular strip the denominator is at least

    (1-min(2B,2(l+.0001)+v1))*l*(l+v0)>0.

Use this denominator bound, integrate the linear numerator 2(d(l)-v) on the enlarged rectangle, then round each contribution up at 10^-14. The tail bound is the same rational Taylor/geometric mesh construction as 25bc3de5. Results (rounded here for display, exact strict inequalities checked in companion):

    fixed M_d >= .00316075024048; H_d <= .00080351246628
    slope = 57.589469354175236; intercept > .1991128
    critical F27 > .0010494

    adaptive M_d >= .00318736976859; H_d <= .00078353235981
    slope = 56.149732620320854; intercept > .19801837
    critical F27 > .0010569

    A E28 < .000000223348; multiplied tail < .000000893392.

There are 1739 exact rational partition row checks, including 293 tied cases and 920 long witnesses. The verifier tests both range inequalities, absolute deviation, per-y positive-part and actual retained-index injection, not just a witness on an aggregate grid. These checks are regression tests of the proof; no empirical closure claim. Lean/lake unavailable in this environment.

## 6. Literature and transfer coverage

- Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), Theorem 2 (1.10), p.121; [primary PDF](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), DOI 10.1112/S0025579300004708. Re-read the theorem and its division into proof sections 3–6 and Lemma 10. On an arithmetic interval of length Y>q the uniform prime count per reduced class is bounded by 2Y/(phi(q) log(Y/q)). For two distinct prime divisor marks y,z in J, q is the product, uniformly q<=P^.98, Y comparable to P and Y>q eventually. The normalized product reciprocal prime counting yields the standard dominating pair density 2/((1-y-z)yz) used in (1). This is an upper, not a lower, pair statement. Full measure and diagonal transfer are in a7547d3. 
- Strict BV factorial identities and exact complement completion: same previous source; no use of BV at sum>=h. The new range lemma and backward-greedy occurrence injection are elementary deterministic inequalities, proved here without assuming global Poisson factorial moments. 
- Analytic reflected target and determinant geometric lanes (Hughes/Corrádi–Kátai) are separate; no unverified transfer theorem enters this cut.

**First remaining lock:** derive a selected-side upper bound F27<=.0010569 under the critical regime, or integrate (3) with all deficit and objective constraints in a globally certified dual. This is a lower bound on F27, not on the objective, and its improvement alone does not falsify criticality. Distinct from the complementary grouped-mass objective and does not reuse any prior F27=0 witness. No external paid API calls, workflow reruns, or main modification/merge.

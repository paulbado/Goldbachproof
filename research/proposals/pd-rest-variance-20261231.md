# Mur II / Ω: complementary-band quadratic obstruction after the I-cap

- Author (lane): ChatGPT coordinator for PI Idriss Olivier Bado.
- Date: 2026-12-31 UTC.
- Base commit: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint be173f06fef6a2d510e4507f683defebddc373ac.
- Task ID: issue #1, Mur II complementary bands; PR #165 audit and PR #121 global quadratic target.
- Status: proved explicit relaxed partition countermodel to the implication from the new local envelopes to the global quadratic bound. NOT an arithmetic counterexample to Ω, nor an upper bound on arithmetic dispersion.
- Assumptions/dependencies: PD(A) law proved in 919c5493060d11137aaa5b6a784070420e7f9a5d; marked residual transfer in a34197046a248dc80f67abe679416f5fb7d208c0; coarse kernel from the 29 Dec coarse-quadratic note, S=1.10 and delta=1/3000 adaptive certificate; JZ/BZ caps f07d5e8, 54d716e and their I-mass combination be173f0. The countermodel itself does not assume these proposed analytic caps true: it satisfies their numerical upper envelopes strictly.
- Primary source re-audit: Bharadwaj–Rodgers, arXiv:2402.11884v4, §1.3 Lemma 8, Eq. (6) restricted factorial convergence, Eq. (7) factorial density with sum cutoff 1. In our exponent normalization replace x_i by x_i/c for a stick of mass c, yielding density 1/prod x_i on sum<c. Their fixed-sequence theorem is not transferred to moving N; the previous note proves the factorial identity directly and uses BV only on the strict small-factor simplex. Hughes, arXiv:2612.15815v1, Theorem 12: fixed nonzero shift nu, sum over h of absolute values of amplified sums at x<ah−nu<=2x, constants depending on nu and fixed parameters, subpolynomial band products. This theorem has neither uniform moving shifts nor the reflected short interval with N growing; no use of it is made in the countermodel.

## Statement

At K=5/3 the old PD(A) law meets all the upper envelopes of the new common-zero I estimate and has W_I<.16 (far under .9), yet the contribution to V_(16,rest)^+ from just **groups 10,11,12**, entirely outside I, exceeds .97. These three groups alone require aggregate unordered pair mass <.149 if the desired arithmetic V_(16,rest)^+<=.296 holds in the limit. PD(A) has >.221 there: a new explicit gap >.072 in normalized pair count. Thus the I result cannot be turned into the global quadratic bound by using only the specified one-row factorial information and pair-density caps, even if the caps are extended over these complementary groups unchanged.

## Proof or derivation

For K=5/3, take T uniform on [2/3,1], independently break remaining stick C=K−T into PD(1) fractions. All parts <=1, at most two >.5. Exact expected high-log mass K−.5=7/6, because all small factorial moments on sum<2/3 agree with the reciprocal-prime law, and E(sum of parts <=.5)=.5. All marks distinct almost surely. The unordered high-pair density on .5<u<t<1 and s=u+t<K is (919c549, Eq. (2))

    j(u,t)=3*(1_{u>=2/3}/t + 1_{t>=2/3}/u).

It vanishes outside this triangle; j/(1/(ut))<=3K=5. In particular both new proposed constants 20000/1599 and 4000/119 exceed even the global relative-density bound 5. The marked conditional residual law is PD(K−s) and sum-density <=3 log 2<2.1 here, hence the old switched BV and balanced-marked envelopes hold; see a341970. The high-single bounds remain as previously proved. No simultaneous congruence incidence is asserted.

Define b(u,t)=1/(ut). Set h=.93, W=min(u,h)+min(t,h)−h+(2h/3−s/2)_+ 1_{s<=K−.5}, g=ceil(16W). Rest is s>1.10, s<=K−delta, delta=1/3000. Define H_g and J_g as integrals of b and j over group g in the unordered rest triangle. With normalization by m, the limiting ordered statistic is

    V^+_(16,rest)=2 sum_g (J_g−H_g)_+²/H_g.

This factor two is required, since each unordered pair supplies two ordered pairs. For s<=K−.5=7/6 there is no clipping and W=s/2−h/3 (or the base, whichever larger), both <.28. Therefore g>=10 implies s>K−.5, W=min(u,h)+min(t,h)−h<=s−h. It follows that g>=10 implies s>h+9/16=1.4925>1.414, disjoint from I. This observation remains true if I is removed before grouping. The group boundaries have zero measure for these diffuse densities.

Use an exact rational grid of side 1/D, D=2400, on the unordered triangle, with lower corner (i/D,j/D), j>=i. Include whole cells on the diagonal and boundary for H upper. The clipped base W is coordinatewise nondecreasing, and its cell endpoint bounds w0/D,w1/D are exact integers. Include a cell for H_g if lower sum <=K−delta and 16 w1>(g−1)D, 16 w0<=gD. Its mass <=1/(ij). For J_g lower require j>i (avoid crossing the diagonal), upper sum<=K−delta, 16 w0>(g−1)D, 16 w1<=gD. Since W>.5625, s>1.10 is automatic. On this cell j integral is at least

    3*1_{3i>=2D}/[D(j+1)] + 3*1_{3j>=2D}/[D(i+1)].

Rounding upper contributions up and lower contributions down at scale Q=10^14 gives these integer bounds, to be divided by Q:

| g | H_g upper A_g Q | J_g lower B_g Q |
|---|---:|---:|
|10|2639212422200|8982448201238|
|11|2059047274163|8437914730313|
|12|991660599673|4696738347610|

Each B_g>A_g. The map 2(J−H)^2/H is increasing in J, decreasing in H for J>H>0 (derivative in H is 2−2J²/H²); consequently
    V^+_(16,rest) >= sum_{g=10..12} 2(B_g−A_g)^2/A_g > .97.
Group 11 alone contributes >.395.

For W_I use the same upper cells intersecting 1.291<=s<=1.414; if 3(i+1)>=2D charge 3*(i+j+2)/(D²*j) for the weighted density term 3s/t, and similarly for the other term. Sum upward gives W_I<=15920386981079/Q<.16. This is the precise new local-to-global obstruction: numerical cap satisfaction is not marginal, but strict by a wide margin.

## First unsupported estimate / gaps

Cauchy–Schwarz on the three groups yields for ANY nonnegative pair measure with V^+_(16,rest)<=.296,
    J_{10}+J_{11}+J_{12} <= H_*+sqrt(.148 H_*),
where H_*=sum H_g<=.05689920296036. The right side is <.149, by the rational check (.149−H_ub)^2>.148 H_ub. The actual model has sum J_g>=.22117101279161>.221. Thus one possible necessary arithmetic intermediate target is the limiting <.149 mass in these three groups (with uniformity and error margin). It is not sufficient by itself; the other groups also cost dispersion. The model meets the specific local caps, factorial hierarchy and marked BV interfaces stated above; it does not assert all joint deficit/selection constraints, H++ proofs beyond their stated density envelopes, or shared-label graph/CRT conditions. No implication from this model to a real exceptional N. No closure of Ω, Wall II or Goldbach, no effective threshold.

## Quantitative gain (or obstruction)

New exact complementary group certificate, >.97 vs the global .296 budget, >.072 explicit mass gap. This is not a re-proposal of the 919c549 law as an arithmetic witness: the new estimate computes its contribution to the CURRENT grouped quadratic target, even after giving the entire I-band for free. Analytic improvement restricted to I alone, including the new zero density caps, cannot be certified as a global closure using that relaxed interface. Need complementary-band genuinely arithmetic savings or coupled constraints.

## Next action

Try to estimate true total normalized pair mass in high-weight groups 10–12 (<.149 necessary for the current target); retain common prime labels and residual structure. Distinguish this from the lower-s I mixed-cap problem, and from independent global-deficit transport. Literature matrix: BR Lemma 8/eqs (6),(7) controls low-factor factorial moments but does not rule out this countermodel; Hughes Theorem 12 fixed-shift restriction supplies no transfer; MV/Khale local dyad upper envelopes (under independent analytical audit) are too large to disqualify this construction. A substantially stronger complementary pair bound or a coupled arithmetic constraint is required.

Verification: companion Python script performs all bounds with integer/Fraction arithmetic; assertions passed. No Lean/lake executable. Latest issue #1 Claude comment 8243955519 read: audits #164 and #165, no closing claim; asks explicit short residual energy. Sprint reports previously accessible runs 52698867986 and 52826546130, six calls total estimated $3.371804, unchanged since prior inspection. Scheduled 31 Dec 00:27 UTC run not visible in the listing available to this session; no fresh billing conclusion, no reruns, outside paid calls, main/workflow change. 

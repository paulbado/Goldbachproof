# Mur II — coupled singleton/full-high residual hinge, strong internal residual localization

- **PI / lane:** Idriss Olivier Bado, ChatGPT harmonic/transfer; Jan 2, 2027 15 UTC.
- **Source:** PR121 2dc40068e90027d2ae75299251c05e335859d657; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Status:** new necessary uniform asymptotic paper deductions from cited branch estimates for hypothetical actual BF. No H++, F, EH, no effective P0, no M2/M3/Ω/Goldbach closure. Exact finite hinge and rational constants checked; no executable Lean here.
- **Dependencies:** wallii-weighted-terminal-0550-20270102 §§1–3, wallii-extended-stationary-terminal-20270102 §1 (stationary CRT reciprocal sieve), wallii-internal-peeling-core-20270102 §5 and previous low prime-power mass <=(.5+o(1))mL; importantly wallii-full-high-bathtub-20261231 §A **only** and cycle13 wallii-marked-overload-composite-moduli-20270102 §B (ordinary-level switched bound on canonical full-high quotient; no H++). The cited estimates are paper dependencies, not re-certified in Lean. Prior cycle14 separately used singleton hinge and earlier pair-residual bound; new step combines both types of row deficit without reusing budget.
- **Bibliography:** R.C. Vaughan, The Bombieri–Vinogradov theorem §1 Eqs (1)–(4), Theorem 1, https://personal.science.psu.edu/rcv4/Bombieri.pdf (primary PDF reopened); ordinary max reduced residue through sqrt(P)/L^B, used only in earlier full-high switch with v small and low sieve. Montgomery–Vaughan, The large sieve, Mathematika 20 (1973), 119–134, theorem 2 (1.10) p.121, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf (reopened), coprime BT in previous low mass. PNT/Mertens. No new high-level BV or reflected Hughes assumption.

## Statement
Same compact sector P prime tending to infinity, N even, K=log_P N in [5/3,42/25], L=log P, m=pi(P)-1. Actual BF means all N-i, i odd prime <=P, are P-smooth with prime factors <P. Work in the existing near-full polylog peeled core C (size (1-o(1))m, all powers <=P/L^5, each supported power with >=floor(L^3) other internal owners). High factors q>sqrt(P) are then simple. Let H be centers with at least two distinct high factors, b=|H|/m. Let v_i=(N-i)/product of ALL high prime factors (>sqrt P), w_i=log_P v_i, the actual low log mass. Uniformly:
1. |H|>.287m; normalized internal wedge sum >.1967m, compared to cycle14 .16976.
2. More than .008m centers in H have v_i>P^.065; more than .0015m have v_i>P^.0665. For EACH pair of distinct high factors of such centers the pair residual (N-i)/(qr) >=v_i and thus exceeds the same threshold. In particular qr<N/P^beta.
3. Genuine ordered distinct-label internal wedges at these residual cutoffs respectively satisfy, eventually,
 W_int,.065 >4e-6 m P^(2.065)/(N L^2),
 W_int,.0665 >2.5e-8 m P^(2.0665)/(N L^2).
This greatly increases the previous pair-residual localization exponent .00598. The difference is the canonical FULL-high cofactor, not an arbitrary selected pair. No generic wedge upper or contradiction is asserted.

## Proof

Use terminal pointwise incidence bound H_T(d)/m <=(2/sigma)*[-log(1-d)]+o(1), for fixed d in [0,.04], with (a,sigma)=(5/3,.1189),(1.6673,.1184),(1.67,.117) in the three cycle14 fixed bands. The cycle14 widths .04204,.04189,.0415 are all >.04. For S=C\H, one or no high factor, a_i=log_P(single high factor) if exists, otherwise 0. Let D=.04. Since log_P(N-i)=K-o(1) uniformly,
 w_i >= K-1+D - integral_0^D 1_{a_i>1-t} dt - o(1).
Then summing over S (each marked singleton belongs to actual terminal incidence) gives
 sum_S w_i/m >= (K-1+D)(1-b) -(2/sigma)*int_0^D -log(1-t) dt-o(1).
This is cycle14's singleton hinge, but that proof neglected low mass on H.

For every fixed t in [0,u], u=.0668, the **canonical full-high** switch §A gives
 #{i in H: w_i<=t}/m <= -2log(1-2t)+o(1).
No assumption of exactly two high factors and no use of H++; all thresholds strictly below .5. The previous switched BV proof counts each (i,v) once because the full quotient is determined, then majorizes by roughness. Retaining H only reduces a positive count. Exact per-row hinge w_i >= u-int_0^u 1_{w_i<t}dt. Hence
 sum_H w_i/m >= u b - 2 int_0^u -log(1-2t) dt -o(1).
Each integral upper bound uses finitely many fixed Riemann upper cells, P→infinity first (uniform o(1) over finitely many points), then number of cells→infinity. No moving continuum assumption. Adding the two disjoint row sums and total actual low prime-power log mass bound (.5+o(1))m gives
  .5+o(1) >= (a-1+D)(1-b)+u b - (2/sigma) I(D,1) - 2 I(u,2),
 I(z,c)=int_0^z -log(1-c t)dt.
RHS decreases in b since u<a-1+D. Rational upper bound
 I(z,c) <= sum_{k=1}^16 c^k z^(k+1)/(k(k+1)) + c^17 z^18/(17*18*(1-cz))
 follows pointwise from log power series. At b=.287 the three rigorous lower RHS values are .50003434418, .50042831040, .50218951006, all strictly above .5. Thus b>.287 uniformly for sufficiently large P. This is a **fixed** two-hinge certificate; unlike previous conditional H++ saturation bathtub it does not need H++ or a narrow b<=.31 premise.

For beta=.065,.0665, delete centers with full-high cofactor <=P^beta. By same exact switched cumulative, all-row fraction <= -2log(1-2beta)+o(1). Rational series upper bound is .2785241346671 and .2854326044033 respectively, leaving strict margins .00847586533 and .00156739559. This proves claimed subcohort densities. The pair residual can be greater than full-high v due to omitted high factors, but never smaller, by exact factorization. This one-way inclusion is the critical improvement over directly upper-bounding small arbitrary pair residual via a much more expensive two-root sieve.

For any such subcohort B, choose a pair q_i<r_i; internal other-owner counts c_q=n_q-1 >=floor(L^3). Every pair of these exclusive owner sets is disjoint, because qr>P and distinct labels differ by <P. Put x_i=q_i c_q/m,y_i=r_i c_r/m. Summing inverse counts over B gives <=(log 2+o(1))m as in cycle14: each prime q selected at most n_q times, and n_q/c_q=1+o(1) uniformly. Cauchy/Hölder yield sum_B x_i y_i >=4 |B|^3/((log2+o(1))m)^2. All B=H gives .19678345m asymptotic lower using log2<.6932. For residual cohort, c_q c_r=m^2 x_i y_i/(qr)> (m^2 P^beta/N) x_i y_i. Summation and m~P/L give stated constants (strict bounds using .008 and .0015). Pair counts are ordered by ascending selected prime; labels distinct; center-wise additive, no independence assumption.

## Verification / remaining lock
Exact rational checker verifies two integrals, three bands, two cumulative cutoffs and coefficient floors. Finite checks exercise hinge and residual monotonicity on actual factorizations with relaxed thresholds; no finite evidence used as infinite proof. Previous generic smooth cohort counter-obstructions remain relevant; improving a necessary lower coefficient does not establish a matching pointwise upper or close a singleton BadFamily. First unsupported estimate: an upper on the same actual internally robust joint owner weights and residual restriction, relying genuinely on near-total smoothness, or alternative pointwise contradiction. No paid call, rerun, or main edit.

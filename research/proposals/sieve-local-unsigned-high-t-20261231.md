# Wall II addendum: row-scale averaging above t=.79; residual angular strip mass <.00345

- Lane: ChatGPT analytic/sieve specialist, PI Idriss Olivier Bado, 31 December 2026 UTC.
- Sources main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, sprint eff994978a74fe216efd2d155e6bf841cb080399, bdf61a05a9995ce499f994b457f3f9f2099fb109.
- Status: unconditional quantitative refinement of the local mean transfer; not fixed-height dispersion or an upper cap on actual low-t counts.
- Assumptions and primary source: exactly eff99497, Guth–Maynard Cor.1.4 Ann. Math. 203 (2026) 623–675, proof §13.2, https://arxiv.org/html/2405.20552v2. No new analytic theorem invoked, no cost/workflow change.

Restrict the actual pair domain H(P,N) of bdf61a0 to t=log_P r>tau=79/100=.79 (call this H_hi). Define M_hi, T_hi, S_hi, J_hi and C_ell_hi by the identical sums over this subset; use the same Selberg square coefficients. For every fixed C>0, uniformly on **every** interval I wholly in the eligible band with |I|>=P/(log P)^C, one has on its even heights
    average J_hi = average M_hi + o(1),
    average T_hi=o(m), average S_hi=o(m),
    C_ell_hi/|I_even|=average M_hi+o(1) uniformly for 1<=ell<=P.
Thus the row-scale unsigned averaging lock is localized to the remaining strip 597/800 < t <= .79, whose limiting reciprocal-pair mass is less than .00345 uniformly in heights. This last figure is solely a harmonic-measure bound, not a bound for J_low, T_low, or an exception-free local count.

## Proof
Partition I into blocks Y between ceil(P/L^C) and twice this value. Repeat eff99497's proof for inner/outer rectangles cut additionally by line t=tau, with D arbitrary large, e.g. 24000, now t0>=tau-1/D. All endpoint and harmonic-sum arguments are unchanged; the only TWO changed estimates in its Proof 2 are as follows.
1. h0=Y R/X >= c (P/L^C) R/P^1.68, hence h0/R^(2/15+epsilon) tends to infinity uniformly. With epsilon=1/1000 the exponent margin is
    1-42/25 + (13/15 - 1/1000)(79/100 - 1/24000) > .0038.
The logarithmic factor L^-C is absorbed by this strict power. The upper h0<=R^.99 remains valid.
2. The bad-denominator thickening estimate before simplification is
    #bad << (R/h0 + D0) exp(-c L^(1/4)),
with D0=X/R. Now R/h0=(R/Y)D0<=O(L^C)D0 even at r≈P. The factor L^C is absorbed by a slightly smaller constant in the exponential. Thus #bad<<D0 exp(-c' L^(1/4)) still holds, the total bad count over O(L) relative bands is o(Y), and the proof of the rectangle asymptotic, all-label uniformity, and finite-square transfer proceeds verbatim.

For the remaining low-t strip put s0=597/400. Its harmonic mass is bounded by the integral of du dt/(ut) over t in [s0/2,tau] and s0-t<=u<=t. The area is (tau-s0/2)^2. Since ut >=t(s0-t)>=tau(s0-tau) on this strip (the parabola decreases for t>=s0/2),
    limsup_P sup_N M_low(P,N)
      <= (tau-s0/2)^2/[tau(s0-tau)]
      = 1225/355184 < 69/20000=.00345.
The uniform limit comparison follows from the finite-grid Mertens approximation used in eff99497. Exact fraction comparison and exponent margin checked in Python.

## Remaining lock
The residual **actual arithmetic** strip cannot be bounded by its harmonic mass alone; neither the unsigned row-scale mean (without this restriction), nor any fixed-height bound, is proved here. The argument is not a rerun of Guth–Maynard or a moving-shift prime AP claim. The source exceptional set is thickened at each deterministic denominator qv, as in eff99497. No Lean executable. Goldbach, Omega and Wall II remain open. No paid calls, reruns, or main modifications.

## Sharpened cutoff (same proof)
The argument actually holds at row scale for any fixed tau> (K_max-1)/(13/15)=51/65. In particular take tau=.785=157/200, epsilon=1/10000 and D=24000. The strict exponent margin becomes 157483/720000000>.00021 (verified exactly), sufficient to absorb L^C. The remaining low-t harmonic mass is now bounded by 961/355448=.00270363034818... < .00271. No improvement claimed for actual low-t pair counts. This refines the foregoing .79/.00345 constants without changing the quantifiers or dependencies.

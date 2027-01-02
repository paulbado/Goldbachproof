# Wall II — mixed tiny moments and marked harmonic joint slack flow

- **Lane:** ChatGPT arithmetic/deficit specialist, independent of paid API.
- **Date:** 2026-12-30 UTC.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source commit:** 8dc7fe7254baedbd349e1d371837dc511ca07fe5 (continuation of shared-bin-joint search); also 4061d4d and the bin-slack-capacity and joint-Hilbert notes.
- **Status:** proved necessary moment/marked constraints; exact finite abstract-profile separation. Not a proof of Wall II, Omega, or Goldbach. No Lean/lake executable in this environment.
- **First remaining lock:** feasibility/exclusion for *all* admissible pattern profiles with the combined static and lifted allocation constraints; then actual exponent-factor realization, uniform limiting estimates and effectivity. No new paid calls.

## Hypotheses and target

Use the inherited scalar saturation model, with fixed tiny cutoff eta=d=1/20, BV strict exponent budget h=1/2, bin endpoints L_j,U_j, n_j distinct bin primes, w total small-factor log, and R tiny-factor log counting powers. Put Z=sum over distinct tiny q of (log_P q/d)^2, D_j=U_j-L_j, T_c=prod_j binom(n_j,c_j), lambda_j=log(U_j/L_j), mu(c)=prod_j lambda_j^(c_j)/c_j!, t1=sum_j c_j U_j. Denote a within-bin slack by x_j=S_j-L_j n_j. On each row without repeated non-tiny prime factors,

    0 <= x_j <= D_j n_j,  sum_j x_j = A = w-R-sum_j L_j n_j.

This is a *single* bounded simplex allocation for all scores and selected marks, not a fresh slack allocation for each moment.

The known first-moment target is E[T_c x_j]=m_cj, where

    m_cj=mu(c)(1+c_j/lambda_j)(D_j-L_j lambda_j),

provided t1+U_j<h. Add the following equations under t1+U_j+d<h:

    E[T_c x_j R]=d m_cj,
    E[T_c x_j Z]=m_cj/2.

Under t1+U_j+2d<h add

    E[T_c x_j R^2]=3d^2 m_cj/2,
    E[T_c x_j RZ]=5d m_cj/6,
    E[T_c x_j Z^2]=m_cj/2.

In the current bin grid, there are 45 inherited equations and 117 additional mixed equations. These are stricter than separate tiny-moment PSD and bin-slack tests: they share the same x_j.

## Proof and uniformity

The original x_j equation decomposes into chosen tuple primes and one distinct extra bin prime, with reciprocal measure dt/t. Both cases admit at most two distinct tiny primes in the mixed quadratic scores. For each fixed tuple label and insertion pattern, modulus squarefree products stay below P^(h-epsilon) by a fixed epsilon>0, and the number of presentations is bounded by a constant depending only on the fixed tuple order. All weights are bounded. Inserting primes into the complementary N-ell divisibility constraints therefore uses the inherited ordinary BV estimate with maximum over reduced residues, uniform in the target N in the prescribed range. Primes dividing N make a uniformly vanishing contribution to reciprocal sums on positive exponent bins; for tiny weighted sums this follows by splitting at fixed positive exponent then sending it to zero. The sum of tiny-prime power exponents beyond the distinct part is o(1) in mean: below the strict BV cutoff use sum_p sum_{a>=2} (log p)/phi(p^a)<infinity divided by log P; above split the exponents at a fixed smaller positive power threshold and bound row positions by P/m+1 for a dividing prime power m, with squares of large primes contributing O(P^(1-epsilon)+P^(K/2)polylog P)=o(pi(P)) for K<=1.68. Since R and fixed tuple scores are bounded, replacing R by its distinct part in quadratic averages is also legitimate. Deletion of repeated non-tiny factors costs o(1) as in bin-slack-capacity.

The diagonal terms on tiny prime pairs are not dropped: the reciprocal integrals give E R=d, E Z=1/2, E R²=d²+d²/2, E RZ=d/2+d/3 and E Z²=1/4+1/4. Disjoint bin/tiny insertion factors give precisely the displayed targets; this is not independence of actual row patterns. No BV extension to the endpoint h is claimed.

For c_j>0, the total marked slack across all T_c choices is exactly T_c(c_j/n_j)x_j (zero if T_c=0). The inherited selected harmonic constraint can therefore be weighted by the marked exponent minus L_j. For each selected w-stratum J=[wl,wh], upper caps follow by reciprocal integration of

    sum over marked alpha in j (alpha-L_j) * 2 log((h-max(wl,t))/(h-wh))

with integrand zero for t>=wh, where t is the tuple's total exponent. Evaluate conservatively by splitting bin cells into eight pieces, moving marked exponents up and total exponent down, with outward rational enclosures of reciprocal/log measures; this yields 694 cap rows in the present grid (the nonzero coefficient factor is 1_J T_c c_j/n_j). This uses the same inherited harmonic domination, not an additional prime-distribution claim. Independent interval rounding is conservative.

## Exact relative-minimax comparison

Let delta be maximum relative deviation from the positive equality targets, and positive relative excess for upper caps. Minimize delta jointly over rowwise bounded-simplex choices. For any signed equality dual beta and nonpositive cap multipliers, form the row score Q=sum_j a_j x_j (where a_j includes the appropriate T_c times tiny scores plus marked coefficients). Its maximum over the bounded simplex is computed exactly by filling capacities in descending a_j order. If targets are enclosed in [lo,hi], a necessary condition is

    signed_target_lower - delta * sum |beta| hi <= E max Q.

For a cap with nonpositive multiplier, use its upper bound on the left; the same normalization applies. For fixed approximate weights and certified per-row correction bounds, expand the RHS by sum |max Q| times correction errors. Exact rational arithmetic therefore gives a lower bound on delta independent of the LP proposal. Conversely a stored per-row rational feasible simplex allocation gives an upper bound on delta by direct moment/cap evaluations with the same correction enclosures. This quantifies a gain, rather than comparing floating residuals only.

Two exact tests:

| Profile | Old 45 relative minimax upper | New exact lower | Gain lower |
|---|---:|---:|---:|
| Previous 297-atom shared-flow profile | .296410677838626 | .29659740546587404 | .0001864 |
| 381-atom intermediate static profile | .006812833152826668 | .11014992842671122 | .10333709527388456 |

For the intermediate profile even the 162 equality-only minimax problem has upper bound .10971792309064804 (lower ~.10971758 from exact dual); adding marked caps raises the certified minimum by >.0004320053. The 44-term exact selected dual uses six selected caps. The intermediate row weights have certified correction q<2.216883e-7, positive corrected minimum >3.65408e-8; all 149 equalities and 7692 static cuts hold. This is a stronger partial separation with shared slack, not a global contradiction or an assertion that an actual prime sequence creates these profiles.

## Reproduction

Run from research/proposals, using the companion scripts and existing exact witness/cut files:

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-shared-flow-intermediate-verify.py chatgpt-2026-12-30-wall-II-shared-flow-intermediate-witness.json
    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-slack-normalized-compare.py
    WITNESS=chatgpt-2026-12-30-wall-II-shared-flow-intermediate-witness.json MODE=old TARGETMODE=oldmixsel OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-slack-normalized-compare.py
    WITNESS=chatgpt-2026-12-30-wall-II-shared-flow-intermediate-witness.json MODE=oldmix TARGETMODE=oldmixsel OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-slack-normalized-compare.py

The stored primal allocations and rational dual cuts are independently evaluated; LP generation is only a proposal mechanism. The sparse LP launcher is optional. Lean is absent; exact Fraction tests are not Lean formalization. No changes to main or workflow.

## Dependency and literature matrix

- Ordinary Bombieri–Vinogradov with fixed strict product margin: inherited source and argument (the earlier Evertse chapter 11 reference was not independently downloadable in this cycle).
- Uniform reciprocal-prime Mertens/PNT: inherited; diagonal insertion evaluated explicitly here.
- Prior bin-slack first moments and selected harmonic window: reused, strengthened only by common allocation and new mixed moments. No claim that marked harmonic alone closes the wall.
- PSD/conditional tiny moments: independently compatible with the moment grid, but simultaneous exact constrained flow is still open. No anonymous/preprint claim used as an established theorem.

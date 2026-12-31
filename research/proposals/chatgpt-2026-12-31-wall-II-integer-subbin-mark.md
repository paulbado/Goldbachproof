# Wall II — conditional sub-bin counts with integer exponent-budget coupling

- **Lane:** ChatGPT harmonic/optimization specialist for PI Idriss Olivier Bado (independent of paid campaign).
- **Date:** 2026-12-31 UTC.
- **Base main:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Research source:** PR #121 branch research/chatgpt-prime-denominator-moment-20261226, head 02d2e90ae69cf86d72b02b71b54bc1f5930709a2; mixed slack coupling 8c6431c0b818d6b7c1f347238377b74290aff767; inherited certified intermediate witness and bin-slack capacity. No paid API calls/reruns, workflow or main edits.
- **Status:** new exact necessary inequalities and strict quantitative separation of the existing 381-atom abstract static profile. This is not global exclusion, actual arithmetic realizability, full PSD compatibility or a proof of Wall II, Omega, Goldbach. The first unsupported arithmetic estimate remains V_(16,rest)^+ <= .296.

## 1. Exact conditional subinterval mark law

Use the inherited row notation: h=.5, tiny cutoff d=.05, bin B_j=(L_j,U_j], width D_j, count n_j of distinct prime factors, total small-prime exponent w, tiny-prime exponent R counting powers, and Z=sum (log_P q/d)^2 over distinct tiny q. Neglect repeated non-tiny primes as in the inherited proof. The actual total spare exponent is A=w-R-sum_j L_j n_j, with 0<=A<=sum_j D_j n_j.

Choose a fixed subinterval I=(v,z] of B_j and let M_I count distinct primes in I. Put T_c=prod binom(n_k,c_k), lambda_k=log(U_k/L_k), mu(c)=prod lambda_k^(c_k)/c_k!, t1=sum c_k U_k, lambda_I=log(z/v). Under t1+U_j<h the exact limiting identity uniformly in N is

    E[T_c M_I] = mu(c)(1+c_j/lambda_j) lambda_I.                 (1)

Multiplication by R or Z (respectively R^2, RZ, Z^2) preserves this product formula with extra factor d or 1/2 (respectively 3d^2/2, 5d/6, 1/2), if t1+U_j+d<h (respectively t1+U_j+2d<h). All inequalities involving h here are strict with fixed endpoints; no BV endpoint claim.

Proof: split the mark prime into a distinct extra prime (factor lambda_I) and a selected prime in the same bin (c_j choices, proportion lambda_I/lambda_j by reciprocal-prime integration; all others unchanged). The factorial normalization is the inherited one for distinct tuples. Tiny factors are disjoint from the bin primes; expand their scores by insertion of one or two distinct tiny primes, with the diagonal of quadratic scores treated exactly. The tiny squareful contribution to R is o(1) by the inherited power estimate, all products lie below P^(h-epsilon) with fixed epsilon>0, and all tuples present each squarefree modulus a bounded number of ways. Apply max-residue ordinary BV uniformly to N mod modulus, discarding row primes dividing N and reciprocal masses of factors of N as in 8c6431c. Reciprocal-prime Mertens gives the integrals; for sharp subinterval endpoints the limit has no atom (or directly use the reciprocal-prime sums), and the tiny exponent endpoint 0 is controlled by the same weighted truncation as the inherited mixed equation proof. This is a conditional mark-count identity, not stochastic independence of the actual coarse row.

Primary proof cross-check: Bharadwaj–Rodgers, *Large prime factors of well-distributed sequences*, Canadian Math. Bull. (online 17 Apr 2026), DOI 10.4153/S0008439526101982, Lemma 8 / equation (7) / §2. Their restricted-support correlation formula uses the product reciprocal density on positive-coordinate strict sublevel simplex and explicitly discards repeated factors before applying level of distribution. It motivates the above count test, but their fixed-sequence hypotheses are NOT asserted for our moving-N family. The direct bounded-presentation BV calculation is required in our variables, with log_P normalization and exponent budget .5. No use of their level-1 theorem.

## 2. One common endpoint flow; stronger integer support

Divide each bin into J fixed subintervals. For a conditional row atom, each primal factor with exponent slack x in one cell [l,u] can be expressed as a convex combination of its two endpoint masses. This retains the cell count and the exponent sum exactly (allow duplicate adjacent endpoint labels only as an outer relaxation). Thus nonnegative endpoint masses y_(ja,e) satisfy

    sum_(a,e) y_(ja,e) = n_j,
    sum_(j,a,e) x_(ja,e) y_(ja,e) = A.

Simultaneously enforce (1) and its mixed extensions for all eligible c,j,subintervals plus the inherited common-slack equations and selected harmonic caps of 8c6431c. Any actual row must satisfy these; fractional endpoint masses alone need not be realizable by integer products. For an arbitrary rational signed combination of equality targets and nonpositive multipliers on upper caps, collect its row coefficient as a piecewise-affine score alpha_ja+beta_j x. For every gamma in R, the support of this row score is bounded by

    gamma A + sum_j n_j max_(a,e){ alpha_ja + (beta_j-gamma) x_(ja,e) }.

This is a valid rowwise Lagrange bound without strong-duality assumptions. The old common slack is precisely the case without subcell count tests.

For a single **top** subinterval I=(L_j+a,U_j], 0<a<D_j, improve the relaxation using genuine integer marks. Let M=M_I and B=sum_(k != j) D_k n_k. Each marked factor uses at least a of slack, each unmarked factor uses at most a, and all other bins together use at most B. Therefore

    max(0, ceil((A-B-n_j a)/(D_j-a))) <= M <= min(n_j, floor(A/a)).     (2)

If the interval is empty the coarse atom is already impossible. These bounds are necessary even at subinterval endpoints (we use non-strict inequalities conservatively). They survive limiting profiles: all underlying inequalities are closed in real coordinates and integer counts (which are bounded), so the same closed upper support at a limiting atom follows by compactness; no replacement of a floor by a discontinuous limit is needed.

For fixed rational multipliers b on the targets (1) and mixed versions let Q=sum b T_c F(R,Z), where F is the chosen tiny score. If Q>=0, the row support of Q M is Q times the upper endpoint in (2); if Q<0 use the lower endpoint. This gives a universal necessary inequality on coarse profiles

    sum b target_(c,F) <= E[H_Q].                               (3)

It does not need fresh per-row slack allocations or selected-mark harmonic capacities. Signed target lower bounds use lower/upper outward enclosures according to sign, and any certified relative correction of atom mass is propagated as sum err_i |H_Q(i)|. If all relative residuals are <=delta, inequality (3) instead implies

    delta >= (signed_target_lower - E[H_Q]_upper)/sum |b| target_upper.

This is a dimensionless diagnostic relative minimax deficit of the finite abstract profile. It is NOT the project's .296 bound on V.

## 3. Exact 381-atom separation

Using four equal cells per bin, run the common endpoint LP on the 381-atom intermediate static witness of 8c6431c. The floating optimizer proposes a relative residual .371854642552 with 13 nonzero dual coefficients, all involving the **same** top quarter of bin 0, I=(7/80,1/10], with a=3/80. Simplify to (2), (3), eliminating the LP and every rowwise gamma from the exact verification. All 13 coefficients, target enclosures and budget formulas are in the short companion top-subbin-exact.py. The largest insertion sum in the selected formula is strictly below .5, verified termwise by the script.

On this certified witness (same inherited correction q and basis), exact Fraction recomputation gives:

| Test | Bound on relative minimax residual |
|---|---:|
| Inherited 162 equality + 694 selected common-slack constraints, from a *new primal certificate* | upper < .110150274 |
| New count test, relaxed fractional row count | lower > .371854469 |
| Same test using integer row count (2) | lower > .475780795 |

The new integer bound has signed target lower -.4528761126219447, correction-safe row support upper -.9286569083294832, norm upper .9999999999674751 (display decimals, exact fractions checked); the certified gain over the old model is >.3656305. This now compares a lower with an **upper** on the same profile, not merely two lower estimates. The upper is computed from a stored feasible bounded-simplex allocation for each row, checking every old equality and selected cap with correction-safe enclosures. The improvement is not a consequence of allowing larger correction intervals or independent allocations.

These data do not prove the profile satisfies any additional PSD rows which were not part of its prior exact static verification; no full conic feasibility or global exclusion claimed. The old static constraints remain untouched.

## 4. Reproduction and next lock

From research/proposals with inherited companion files:

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-31-wall-II-top-subbin-exact.py chatgpt-2026-12-30-wall-II-shared-flow-intermediate-witness.json chatgpt-2026-12-31-wall-II-oldmixsel-primal.json

This verifies both the old upper and the new lower, no solver needed. Optional common endpoint generator: conditional-subbin-flow.py (J=4 with MODE=submixsel; J=1 MODE=oldmixsel gives upper primal). Lean/lake not present. The first remaining work is to include integer-mark cuts (3) for varying subintervals in the all-row static + PSD + harmonic transport search with joint profile variation. Coarse selected-window support, full PSD, actual arithmetic congruence and effectiveness remain separate locks. Classical BV and reciprocal-prime Mertens are inherited, and the new count coupling gives no additional prime distribution theorem. No increase in campaign costs or modification of capped workflow. Goldbach remains open.

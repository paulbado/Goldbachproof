# Wall II — shared within-bin exponent slack capacity and new first-moment obstruction

- **Author (lane):** ChatGPT arithmetic/deficits specialist for PI Idriss Olivier Bado; independent of the paid sprint.
- **Date:** 2026-12-30 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source:** #121 ad27f92e0ba3ff020ecc7504630995eb299362bb; exact witnesses b9db669cc1e466ed5082cd1681c346c9adb4fde4 and 076cbf1efe18e2f9789ab0600615d740cc99c3db. Factor count identities of 423fb69, 76af3ad and the companion residual-tuple transport note in this cycle. PR #161 at dadf94e1c0bf71331485ba765939d86935bbf50c audited previous harmonic inequalities, not these new cuts.
- **Task:** issue #1 / Wall II / joint complementary deficits.
- **Status:** new proved necessary inequalities and exact rejection of two stored finite abstract witnesses, without using the switched harmonic domination. No global infeasibility or cost change. No executable Lean/lake.
- **Assumptions:** inherited ordinary BV with fixed strict product margin, PNT and reciprocal-prime Mertens, fixed positive bin endpoints. The strictly interior extra-prime product budget below avoids any need to invoke a boundary extension. The witness tests specialize to the scalar saturation model (selected w and complementary w=K); the lemma uses actual small-factor log w in general.

## Statement

For one row n=N-ell, let w be the total exponent of prime factors ≤P^h, h=1/2, counting powers, and R the tiny-prime log below cutoff eta, counting powers. For bin j=(L_j,U_j] above eta, put n_j=#distinct primes in bin and S_j=sum of their actual log_P exponents. Exclude repeated large factors as in the companion residual-tuple note; their weighted normalized count is o(1) since <=P/(P^eta-1)+P^(K/2)=o(pi(P)) uniformly K<=1.68, even counting all integer positions. The row's available exponent slack is

    A = w-R-sum_j L_j n_j >=0.

On remaining rows, A=sum_j(S_j-L_j n_j), each summand lies in [0,Delta_j n_j], Delta_j=U_j-L_j. Fix a distinct-prime tuple specification c=(c_j), T=prod_j binom(n_j,c_j), t1=sum c_j U_j, lambda_j=log(U_j/L_j), mu(c)=prod_j lambda_j^(c_j)/c_j!. For any fixed subset D of bins with t1+U_j<h for every j in D, the following new all-row joint first-moment capacity holds:

    mu(c) sum_(j in D) (1+c_j/lambda_j)(Delta_j-L_j lambda_j)
        <= E[T min(A, sum_(j in D) Delta_j n_j)].                  (1)

The empty tuple c=0, T=1, mu=1 gives a particularly inexpensive family of inequalities unaffected by harmonic or conditional selected-row assumptions. The nonempty tuples use the same capacity but with conditional BV moments. This is distinct from the residual transport and local Htail families: it uses all rows simultaneously and the shared slack cannot be spent independently in different bins.

## Proof or derivation

For fixed tuple c and j with t1+U_j<h, expand T S_j by whether the prime counted by S_j is one of the selected tuple primes. The contribution of the c_j selected primes of this bin has limiting expectation mu(c)c_j Delta_j/lambda_j because reciprocal-prime measure on the bin is dx/x, and its exponent-weighted mass is integral dx = Delta_j. Distinct extra prime choices contribute mu(c)Delta_j; the factorials of repeated bins are the same as in the inherited T moments. Diagonal collisions of prime presentations vanish because all lower endpoints >0. Thus

    E[T S_j] = mu(c)(1+c_j/lambda_j) Delta_j.

Similarly T n_j = c_j T+(c_j+1) T_(c+e_j), so E[T n_j]=mu(c)(lambda_j+c_j). Both formulas follow under precisely the inherited BV insertion argument: each squarefree modulus is presented a bounded number of ways depending only on fixed tuple order, all relevant weights bounded, and all product exponents lie under h by a fixed strict margin. Excluded primes dividing N have uniformly vanishing reciprocal mass in positive-exponent bins, and prime positions dividing N contribute o(1). Mertens converts the reciprocal-prime sums to the stated exact limiting constants. No independence of factor patterns is assumed.

Subtract L_j E[T n_j] to get the target on the LHS of (1). On each row, summing the nonnegative slack over bins in D cannot exceed either total slack A or the individual capacity sum over D. Multiply by T>=0 and take expectations. Deletion of repeated large powers causes only o(1) since all row scores and T are uniformly bounded for fixed parameters. This proves (1).

At saturation the previous model uses w equal to selected cofactor log on S, and w=K on complementary rows; the small-factor log deficit on C vanishes in the limit. Hence the same formula applies to its finite pattern relaxations. Even without saturation, use actual w=X_h instead of K on C. The test (1) depends only on integer bin counts and the row's total spare exponent, not on finer actual exponent realization.

## Quantified obstruction

The exact companion `chatgpt-2026-12-30-wall-II-bin-slack-capacity.py` evaluates every subset of eligible bins for empty tuple and all inherited tuple box labels: 409 inequalities at eta=.05 with the strict product rule. The target is lower-enclosed by using the lower reciprocal mass mu and upper logs lambda separately in both positive decreasing factors (1+c_j/lambda_j) and (Delta_j-L_j lambda_j). The latter is positive by log(1+x)<x. The corrected capacity is upper-enclosed with the inherited basis relative correction q<2.208e-5 or q<7e-9 as applicable; all capacity coefficients are nonnegative. Every rejection is therefore robust across that previous certified correction family. Exact Fraction assertions verify:

| Witness | Violations / 409 | Worst certified gap |
|---|---:|---:|
| 218-column linear transport | 42 | >.00482982116 |
| 1408-column continuum-joint | 57 | >.00548581244 |

Both worst cases use **empty tuple** D={4,5,6,7} in zero-based bin numbering, i.e. exponent bins (.25,.30],(.30,.35],(.35,.40],(.40,.45]. Target lower bound >.01432520517219. The first witness's correction-aware upper capacity is .009495384005609338 (decimal display), the second .00883939272284616. Thus this obstruction is independent of whether the tuple-specific harmonic restrictions were imposed; the total slack capacity at coarse bin level is already too small in these candidates.

Reproduce from research/proposals:

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-bin-slack-capacity.py chatgpt-2026-12-30-wall-II-harmonic-transport-witness.json chatgpt-2026-12-30-wall-II-continuum-joint-witness.json

The same prior correction bounds are used, not independently rederived here. No numerical claim is made from floating residuals.

## First unsupported estimate / next action

For the empty tuple, if all bin first-moment targets are available and their sum equals expected A, a capacitated finite row-to-bin flow gives a full compatibility criterion for *only those moments*: capacity on cell (row i, bin j) equals weight_i*n_ij*Delta_j, row supply weight_i*A_i, and bin demands Delta_j-L_j lambda_j. The cut condition for bin subsets is (1), equivalent by max-flow/min-cut to full allocation. The strict-budget audit does not include the boundary bin ending at h, so we do not claim this full equivalence in the tested family. Weighted nonempty tuple cuts are further necessary constraints but separate conditional flows cannot guarantee a shared allocation satisfying all tuples. Add these inexpensive piecewise-linear rows alongside residual, t-window, Htail and PSD constraints in the next joint search, preferably introduce common S_j variables to enforce consistency. Rejection of stored candidates does not exclude all admissible profiles. The first global unsupported arithmetic estimate remains V_(16,rest)^+<=.296, costs 3.244 (3.121 conditional), F=3.008 versus 7/6; Mur II, Lemma Omega, Goldbach and effectivity remain open. No paid calls or main edits.

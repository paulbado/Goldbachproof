# Williamson obstructions at polynomial heights

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db
- **Task ID** Issue #1, first failure and Wall II
- **Status** Three proposals for independent review. Goldbach remains open.
- **Dependencies and assumptions** Each note lists its inputs and the range in which each conclusion applies. No change to the Lean theorems or the paper.

## Results proposed for review

| Note | Main claim | Scope |
|---|---|---|
| [Height and prime bases](chatgpt-2026-12-19-height.md) | No restricted support for $P^{31/2}\le N\le P^A$ for each fixed $A\ge16$ and sufficiently large $P$. At every polynomial height the number of nondeficient rows under restricted support is $o(P/\log P)$. | The compact range is independent of Theorem W. Applying the repository's Theorem W with $A=959$ gives $N<P^{31/2}$ for sufficiently large bad families. The rank threshold is uncomputed. |
| [Dispersion](chatgpt-2026-12-19-dispersion.md) | A proposed gain $(2t-K_0)/18$ over the level in F on compact intervals of $\max(7/8,K_0/2)<t<1$. | The proposed estimate gives at most $O(X^{0.48072}\log^3 X)$ exceptional heights in $[X,2X]$ for $5/3\le K\le1.8$. A pointwise exclusion via Elliott–Halberstam at level $0.9006$ remains conditional. |
| [Primal and dual pair bounds](chatgpt-2026-12-19-pairs.md) | In the limiting model at $K=5/3$ with the new profile, $\kappa=2.30764$ suffices and $\kappa\ge2.3107$ cannot suffice for the specified weights. | The arithmetic estimate (P) is open. The dual statement concerns the stated class of weights only. |

## Reproduction

Run from the repository root with Python 3 and assertions enabled.

~~~sh
python3 scripts/height_bounds_20261219.py
python3 scripts/pair_budget_20261219.py
~~~

These scripts certify numerical inequalities by rational arithmetic. The analytic arguments require mathematical review. Neither script is a proof of an estimate on primes.

## What remains

The first open input for the pair route is (P) in the third note. For the exceptional-set route it is the pointwise inequality on the centered sum in section 4 of the second note. Even an exclusion in the residual band would leave heights outside that band and the finite transition from the Lean threshold $74$ to the asymptotic arguments. No claim is made that either hypothesis of the conditional Lean bridge at rank $74$ has been discharged.

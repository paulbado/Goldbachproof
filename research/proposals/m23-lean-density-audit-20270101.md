# M2/M3 Lean certificate and exact obstruction

- **Author (lane):** ChatGPT coordinator, formal-combinatorics lane
- **Date:** 2027-01-01 UTC
- **Base commit:** `bbce82af58fb5e24d0536e55b187f1b1c6c2b95e`
- **Task ID:** issue #1 / PR #121 / Mur II
- **Status:** proved machine-checked finite identities; global analytic implication remains open
- **Assumptions:** only Mathlib arithmetic and definitions imported from `WilliamsonMurII`; no analytic estimate is encoded as an axiom
- **Dependencies:** `Goldbach/M23Rows.lean`, `Goldbach/M23Sweep.lean`, `Goldbach/M23Density.lean`, `research/proposals/m23-sweep-test.py`

## Statement

For (0<n<P^2), (y<P<(y+1)^2), the moving cutoff identity is
[
\operatorname{cut}+2\binom m3=\operatorname{good}+\binom m2,
]
where (m) counts the prime-factor list in ((y,P)) with multiplicity. If (n<(y+1)^3), the triple term vanishes. For any finite weighted family, Lean proves the corresponding sweep identity. A separate density certificate proves that hypotheses on a mass deficit, first moment, and second moment imply a good-row proportion (>1069/2500=0.4276).

## Proof or derivation

Lean proves `row_identity`, `pair_only`, `sweep`, `bad_sweep`, `two_cuts`, `pair_gap_iff`, and `density_certificate`. GitHub CI run [53109397216](https://github.com/paulbado/Goldbachproof/actions/runs/53109397216) completed successfully. The build reported no `sorryAx`, no new axiom declarations, and the explicit theorem checks used only `propext`, `Classical.choice`, and `Quot.sound`.

The independent integer checker covered 824337 triples ((P,n,y)) for (P<45), plus four larger sample families. It found 6897 counterexamples to the tempting substitution that removes multiplicities from the middle-factor list. The witness (P=7,n=9,y=2) already shows why that substitution is invalid. Thus the formal identity deliberately retains multiplicity.

## First unsupported estimate / gaps

The density theorem is conditional on its real-valued hypotheses. The code proves no lower bound for those moments from prime distribution. The exact identity itself does not force a positive good-row proportion because two cutoff equations can cancel the `good` term. No Goldbach, Mur II, or Lemma Omega closure follows.

## Quantitative gain or obstruction

The (42.76\%) certificate is kernel-checked under explicit hypotheses. The multiplicity counterexamples rule out a shorter distinct-factor proof. The cancellation theorem identifies the first remaining analytic target: an absolute one-threshold moment inequality, or an independent lower bound on the uncancelled good term.

## Next action

Audit the real-valued moment estimates and their uniformity in (N) and (P). Do not infer the hypotheses from the finite checker or from model agreement.

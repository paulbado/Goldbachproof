# Wall II — cycle 11, 2027-01-02 (research and referee record)

- **PI:** Idriss Olivier Bado
- **Base main:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2
- **Source PR #121:** 8b6fbfab4c169676d80ce0e7b0bade13ce5fc36a
- **Status:** additional unconditional exact finite lemmas, paper necessary conditions uniform for actual BadFamily, and genuine ordinary-height counter-obstructions. No closure of Wall II, M2/M3, Omega or Goldbach.

| Lane | Source / exact location | New result and limitation |
|---|---|---|
| Arithmetic | Tao Notes 1 Thms 13,15 / Notes 4 §2; prior two-root Selberg, BV/BT low mass | Adaptive reciprocal budget; .3255 exponent at K=1.68 (up to logs), after small residual cap. Ordinary high-multiplicity wedges refute raw count closure. |
| Sieve | Graham–Kolesnik Thms 2.1–2.2, MV MNT I Thm 16.3; prime Kloosterman bound Harcos Thm 1 / Weil; earlier terminal reciprocal notes | Unweighted pointwise terminal cap at sigma=.116, fallback .0999; 99.82% internally robust rows at delta=.0001 after peeling. Analytic derivation audited by coordinator, not formally certified. |
| Harmonic / polymath | Montgomery–Vaughan 1973 (1.4), PNT and exact CRT | Genuine early-owner rank cover with internally robust triple-high smooth cohorts; polynomial wedge exponent arbitrarily close to geometric maximum, even though not globally BadFamily. |
| Formal / combinatorial | Dietzfelbinger–Walzer ESA 2019 §1 for conceptual peeling; direct variable-threshold proof, finite Cauchy–Schwarz | M23ScaledWedges, M23ReciprocalWedge, M23PeelingCore: 14 new theorems. Core witness multiplicity holds internally. |
| Referee | Issue #1 latest Jan 1 12:39; PRs #178–180; preceding notes | New claims separated from almost-all and conditional claims. No use of unproved Hughes reflection or F. |

All four notes and their checkers are attached to this commit. No numerical experiment proves an asymptotic assertion; e.g. smallest polynomial robust internal cores may be empty at tested finite scale.

## Lean CI

Initial builds 53288870861, 53289258573 and 53289474456 failed on product notation / empty Cauchy case / multiplication orientation. These were repaired, not bypassed. Head 97f3aa35bea32c04900a61cf8174a48747214d50, run 53289861257, job 165031615643 completed SUCCESS: Lake build, placeholder/new-axiom gate and full transitive axiom audit. All 14 new theorem reports individually checked, all exactly [propext, Classical.choice, Quot.sound]. No local Lean executable. The analytic estimates remain paper proofs, not declared as Lean axioms or equivalent hypotheses.

## Campaign

Latest available artifact wallii-sprint-53262820179 (ID 18451333581), previously audited at research/audits/wallii-sprint-20270102-am-53262820179.md. No newer artifact at 11 UTC or 12:06 UTC. Most recent accessible ledger $11.136968 estimated, $17.579790 guarded, 20/42 calls. No additional paid calls, rerun or workflow modification. Main unchanged.

## First remaining lock

Raw wedge upper bounds, even polynomial-saving variants with full arithmetic rank coverage and internal smooth robust cohorts, are decisively refuted. The global near-full coverage of all odd prime labels in an actual BadFamily, plus the rank system, must enter a new inequality. Weighted internal owner mass, support of the full core and localized low-factor budget are the next targets. The full-label normalized weighted mass also needs a dedicated ordinary-height obstruction check; no bound claimed here. Distinguish Omega from Wall II.

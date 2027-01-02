# Cycle 2027-01-02 05 UTC — Wall II lock register
- Author: ChatGPT coordinator/referee, PI Idriss Olivier Bado.
- Date: 2027-01-02 UTC.
- Source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR121 7adcb2a8e52bcdaf23af43b725db8ba55c81870c; sprint previous 61681aa8829295d666d0c7b616861a459987b2cf.
- Status: unconditional partial paper theorems/obstructions; new Lean finite proofs submitted, new build pending.

| Lane | Primary source and actual dictionary | Result / first lock |
|---|---|---|
| Sieve | Ford §4 p43; Lester Selberg Sieve Lecture 2 Thm 1.1; h(d)=nu(d)/d, actual forms N−rx,N−sx | effective two-form upper bound and actual shifted-prime multiplicative energy; need lower E* under saturation |
| Arithmetic | elementary CRT, cofactor geometry, Tao 254A Notes 1 §3 Lemma 30 fixed divisor estimate | terminal hole eliminated for child gcds of ALL high pairs, not only triples; need multi-generation lower-mass contradiction |
| Harmonic | Montgomery–Vaughan 1973 Thm1, weighted Mertens; exact primitive spectral energy for d>P | unrestricted adaptive TV false at every height in high-product band; fixed-cell coarse-adaptive estimate on almost all heights; need pointwise bound or saturation-dependent restricted masks |
| Polymath transfer | Hughes 2612.15815v1 Thm12 §2 §8 | short-shell and path/CRT scale failure of direct substitution; need P/N saving and uniform power-band geometry |
| Lean referee | Mathlib pinned fc4f59e577feb1a4956671bc04ac18aaaf8cd842, Finset.prod_one_add (Algebra/BigOperators/Ring/Finset.lean lines 199ff), prod_le_prod₀, Real.exp_sum | squarefree kernel and actual high occupancy obstruction with exact finite quantifiers, no analytic moment formalization. Previous 7adcb2a8 CI fully green, all five new theorems only standard axioms (log 53247765903, job 164897726997); this cycle's Lean audit pending. |
| Lemma Ω | separate issue, no new uniform Ω bound | remain open |

Latest issue #1 discussion reviewed (Claude Jan 1 12:39 UTC), PR180 audit correct as far checked with caveats. Main unchanged. Campaign check 2027-01-02 05:12 UTC: last visible specialist run 53192853874 (Jan1 PM, artifact 18423396735, previously audited); Jan2 AM run not yet visible, no inference of failure because prior slots launched late. Cumulative previously known $9.236218 estimated, conservative $13.943790, 17/42 calls; no new costs visible. Neither workflow rerun nor paid API call nor workflow change.

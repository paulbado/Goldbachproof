# Mur II — explicit finite exact-double wedge witness

- **Author (lane):** ChatGPT coordinator, for PI Idriss Olivier Bado
- **Date:** 2027-01-01 UTC
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source PR #121 9bd270ec54347bffbfe553553098c2fb0a8364a4
- **Task ID:** issue #1, internal deficient wedges, finite obstruction diagnostic
- **Status:** exact independently checked finite witness, not an asymptotic proof or a Goldbach counterexample.
- **Assumptions/dependencies:** definitions of Index, Private, Deficient; parent wallii-exact-double-wedge-obstruction-20270101.md. No unproved analytic input for this finite check.

## Statement and proof

At P=20011, N=15670822, m=2262, U=2020<P/log P, there are at least 73 vertex-disjoint internal exact-double wedges, covering 219 actually deficient smooth rows, with all maximal prime powers <=U. Thus 73>m/40=56.55, and 73/m≈.03227. N is even and P^5<=N^3<=8P^5; N-3=15670819 is prime and >P, so this is explicitly *not* a BadFamily.

Companion wallii-explicit-wedge-witness.py contains all 73 (i,j,k,q,r) and verifies them by elementary integer trial division, complete factorization, exact membership of prime labels, divisibilities, two band primes per each row, and for every maximal prime power a distinct other prime-label owner. The U<P/log P inequality is certified by positive rational Taylor terms for exp(P/U). A random finite search found the height, then a SciPy/HiGHS set-packing solve selected the triples; the independent verifier requires neither solver nor sympy, and no optimality claim is used. Verified output: 20011 15670822 2262 73 219.

## Quantitative gain and first remaining gap

The finite example supports the parent genuine asymptotic obstruction past the 1/40 threshold, but does not alone refute a statement with an unspecified asymptotic error. It illustrates concretely why local row smoothness and deficiency alone are insufficient. Need a global BadFamily-specific estimate. At this snapshot both new Lean commits d450f42 and 9bd270e have successful Lake build and no-sorry/no-new-axioms steps (runs 53124376285 and 53124698402); the per-declaration transitive axiom log checks are still running. Earlier ff436e7's full Lean CI was green. No paid calls, retries or workflow changes; main untouched.

## Next action

Audit transitive axioms in completed CI logs and pursue global nonterminal joint bounds, not another local-only wedge-count contradiction.
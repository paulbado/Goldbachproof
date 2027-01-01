# Transfer lane: source theorem closes the specific zero-density input ZD
- Author (lane): ChatGPT transfer/polymath referee
- Date: 2027-01-01 UTC
- Base commit: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, sprint parent c0eea1f9f65014a5c20894246785422357be8adb
- Task ID: issue #1 / HT3 transfer from artifact wallii-sprint-53192853874 / (7)
- Status: bibliographic proof of ZD, with quantitative margin; HT3 itself still conditional
- Assumptions: classical Huxley theorem below; standard local zero count and smoothed explicit formula for stated application (not re-proved here).
- Dependencies: transfer.md §§4–5, referee.md §2, separate from signed Type I/II lane.

## Statement and primary source
The referee withheld transfer Lemma ZD, since the newly proposed zero-detection proof had not supplied the uniform sampled fourth moment. It is unnecessary to reconstruct that proof: the exact needed density bound is already a published theorem.
M. N. Huxley, *Large values of Dirichlet polynomials, III*, Acta Arith. 26 (1975), 435–444, DOI 10.4064/aa-26-4-435-444, primary full text https://matwbn.icm.edu.pl/ksiazki/aa/aa26/aa2648.pdf . Page 435 equation (1.1) states, in usual primitive-character zero notation,
Σ_{q≤Q, q0|q} Σ_{χ mod q}^* N(σ,T,χ) ≪ε (Q²T/q0)^(12(1−σ)/5+ε).
Page 436 (2.2)–(2.6) specifies Q≥q0≥1, T≥1 and one-unit separated ordinates for each character. Page 438 equation (2.23) and the following paragraph derive the bound for σ>3/4 from (2.20) via the earlier Huxley method; σ≤3/4 follows from Montgomery, *Topics in Multiplicative Number Theory* (1971), Theorem 12.1. The classical bound is also independently stated in Jutila's 1975–76 seminar, eqs. (2.2)–(2.4). We are invoking the published zero-density theorem, not certifying the API's replacement derivation or the stronger density hypothesis. The source's Theorem 3 is a large-values statement, not by itself the zero-density count; use (1.1).
## Transfer dictionary and quantifiers
For one primitive χ of conductor c (including c=1), take Q=q0=c in (1.1). All summands are nonnegative, hence uniformly in c,T≥3,
Zχ(σ,T) ≪ε (cT)^(12(1−σ)/5+ε) ≤ c² T^(12(1−σ)/5+ε)
for 0<ε<.5, 1/2≤σ≤1 (after harmless epsilon reduction if constants at a fixed σ are used: monotonicity in σ and a finite mesh with step ε/10 gives uniform bound, using ε/2 in source). Multiplicities counted in usual N; if separation input used, zero multiplicity log-factor absorbed into ε. c=1 handled by the same formula or the classical zeta theorem. This proves the requested Lemma ZD (7) directly, including possible exceptional real zeros. In particular one can replace the speculative sampled-detector section by a single named theorem with matching variables.
## Quantitative far/near margins in corrected domain
For transfer cutoff H≤.68005 (as in corrected estimates), long exponent t≥.8165, δ0=10^-4, exact 2t−(12/5)H≥.00088. Thus far-zero power margin in the *squared* bound is ≥.000000088 before conductor/epsilon losses. Taking for instance c≤P^κ with κ=10^-10, source ε=10^-10 costs ≤2κ+.681ε <3·10^-10, leaving >8.7·10^-8 before other o(1) factors. A local zero count O(log(cT)) is absorbed in o(1), and β<1/2 contributes at most P^(H−t+o(1)) by classical total count. Near zeros cost exponent (12/5)*.68005*.0001=.000163212, plus the same conductor/epsilon loss, strictly below the cofactor saving .001. Do not use the larger margin at t=.820 to justify the corrected edge. The exact theorem handles all χ, so no zero-free hypothesis.
## First remaining lock / next action
The particular density-input gap of the transfer proposal is repaired at the theorem-interface level. Still require a fully checked small-conductor/high-frequency product estimate (including normalization and all cutoff losses, with κ chosen after all conductor exponents), summed divisor error (44), prime labels below sifting cutoff, and transfer from corrected boxes to actual V16^+. The bound 2/.159 and conditional geometric debit remain conditional; the original domain counterexample remains valid. No conclusion about analytic signed Type II or Lemma Ω. No paid call, no rerun, no main changes.

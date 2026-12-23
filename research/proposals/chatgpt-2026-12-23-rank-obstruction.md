# Mur II. A lower bound for the number of exceptional residues for composite steps

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, limits of the full-band rank packing bound
- **Status:** elementary counter-obstruction for the fixed prime interval (2P,4P] at low heights and a constructed composite step. No obstruction to a prime-step theorem in the critical block.
- **Assumptions:** Chinese remainder theorem and ordinary PNT as in [#83](https://github.com/paulbado/Goldbachproof/pull/83), modulus one before (1.1) of [Dey and Savalia](https://arxiv.org/pdf/2301.12669).
- **Dependencies:** notation and comparison only, #83 at 62de7718a64cd419190f2738d59d77b8dd279565. The construction does not use its analytic estimates.

## Statement

For every integer function H=H(P) tending to infinity with H=o(log P), and every sufficiently large prime P, there exists an even composite step D in [P/2,P] for which at least

    P exp(-(6+o(1))H) = P^(1-o(1))

distinct even residues modulo D each admit a run of 2H consecutive terms with W identically zero, even for the full odd prime label set. All terms lie in [6P,(2H+7)P]. Here W counts rows whose difference N-ell is divisible by a prime in (2P,4P]. In particular the choice H=ceil(sqrt(log P) (log log P)^2) in #83 permits a density-zero exceptional set but no uniform estimate O(P^(1-delta)) for its size with any fixed delta>0 over all these steps and the full height range.

## Proof or derivation

Take R=2H. For each odd prime r<=R assign a distinct auxiliary prime s_r>R, using the first available primes beyond R. PNT gives max s_r=(2+o(1))R. Set

    M=2 product_(3<=r<=R prime) r² s_r.

The two products contribute respectively (2+o(1))R and (1+o(1))R to log M by PNT. Thus log M=(6+o(1))H. Choose D to be the least multiple of M at least P/2. As M=P^o(1), this is at most P.

Impose N even, N=0 modulo every r², and N=r modulo each s_r. This gives one class modulo M. Its representatives n in [6P,6P+P/3] are distinct modulo D since D>=P/2. Their number is P/(3M)+O(1), giving the lower bound. Each N=n+iD for 0<=i<R satisfies all the congruences.

Suppose N-ell=bq for an odd prime ell<=P and a prime 2P<q<=4P. Then b is odd and greater than one since N-ell>=5P. Also b<(R+7)/2<=R eventually. Each prime r dividing b divides N, so ell=r. Moreover the valuation of N-r at r is exactly one by r²|N. Thus b=r. But q=(N-r)/r is divisible by s_r since N=r modulo s_r and r is a unit there. This contradicts q>2P>s_r. No row works at any term of any of the constructed runs.

## First unsupported estimate / gaps

The step contains every small odd prime through R and cannot be twice the preceding prime. The cofactor bound b<=R uses low heights. At height P^(5/3) this would instead require controlling cofactors of polynomial size. Larger and smaller prime dyads than (2P,4P] can still provide witnesses.

## Quantitative gain (or quantified obstruction)

The obstruction rules out a power saving in the number of exceptional residues at the near-logarithmic scale for the full parameter range of #83. It leaves its o(P) estimate intact. It refutes neither Williamson nor Goldbach. The companion checks H=2 through 6 by exhausting all possible odd cofactors in each constructed run, including finite cutoffs for b.

## Next action

To seek a power saving, impose a genuine prime step or stay in the critical height block. Both restrictions remove a specific mechanism in this construction.

# Scope correction: unrestricted Case I already implies eventual Goldbach

- Author: ChatGPT for PI Idriss Olivier Bado
- Date: 2026-12-27
- Dependencies: ae7e0ac (additive band programme), 0580ede (critical-rank envelope)
- Status: exact elementary logical implication using PNT; no new Goldbach proof.

## Statement and proof

Suppose A_1 holds for all sufficiently large prime ranks P and all even 2P<=N<=4P. For every sufficiently large even N, ordinary PNT guarantees a prime N/3<P<=N/2. Then 2P<=N<3P<4P. The claimed certificate N=i+3r with r>=P is impossible because 3r+i>=3P+3>N. Consequently N=i+r with both primes, proving eventual binary Goldbach. An explicit finite threshold and certified coverage would then give full Goldbach.

Thus unrestricted A_1 is not a logically weaker intermediate goal than eventual Goldbach. Its proof would immediately establish eventual Goldbach, and the requirement i<=P at other ranks can be stronger than ordinary Goldbach. The previous almost-all and finite results do not close A_1.

## Revised modular target

For the near-linear first-failure region, focus on primes p<P consecutive and odd primes j<=p, N=3p+j, with the actual first-failure-chain necessary conditions. Exclude those candidate configurations using prime-complement or large-factor witnesses. This restricted target is different from demanding all even N in [2P,4P] for every P, and the scope correction prevents an accidental restatement of the whole conjecture as a purportedly easier first case. For a truly independent paper, seek a substantial proved subfamily or a quantified structural theorem. No claim of strict logical weakness or universal closure for the restricted target. Main unchanged.

# Hughes §8 scaling audit for the reflected Wall II shell

- **Author (lane):** ChatGPT coordinator / polymath transfer; PI Idriss Olivier Bado.
- **Date:** 2027-01-02 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR121 source 7adcb2a8e52bcdaf23af43b725db8ba55c81870c.
- **Task ID:** issue #1 / reflected mobile target, not Lemma Ω.
- **Status:** quantitative obstruction to DIRECT transfer, not a disproof of the source theorem or any possible reflected estimate.
- **Assumptions:** primary Hughes arXiv:2612.15815v1 (9 Dec 2026), https://arxiv.org/html/2612.15815v1, Thm 12 (§1 lines 139–148); §2 lines 194–208; §8 (U1)–(U3), Lemma31, proof of (8.6) lines 892–903, moment-to-pairing lines 909–913. Read those locations in the primary HTML. The paper is not treated as refereed; no result imported from it.
- **Dependencies:** wallii-hughes-actual-lambda-exception-20270101.md for the separate real-character obstruction; previous adaptive TV paper 7adcb2a8.

## Exact transfer target
P^K=N even, 5/3≤K≤2−epsilon. Need a uniform bound in N for actual sums of Lambda(N−ah) over 0<N−ah≤P, with a including products of high factors >sqrt P; target error o(P) (weighted primes), or finer as required by the deficit budget. Hughes Thm12, for fixed c,theta,kappa,A, fixed nonzero shift nu, estimates the L1 in h of the bilinear discrepancy at positive ah−nu in (x,2x]. Coefficients on one prime from each band can vary but shift and band parameters are fixed.

## New scale audit
1. If one uses x=P, reflecting ah−nu requires replacing nu by N and changing the sign and support of the prime variable. The supported products ah are near N, not x. This is outside the stated fixed-shift hypothesis and positive interval.
2. If one uses x=N so that products ah are at the ambient scale, even an x(log x)^−A bound for every fixed A, without extra short-shell saving, is not o(P): its ratio to P equals P^(K−1)/(K log P)^A→infinity. The shell length P inside the scale N needs an additional relative saving at least P/N. This is separate from the possible exceptional real zero.
3. §2 and (U1),(U2) give all band primes ≤exp((log x)^theta), theta<1/2, and a with fixed K0 has log a≤K0(log x)^theta=o(log P) at x=P or x=N. It therefore never contains a high prime q>sqrt P for large P. Selecting many such high primes cannot replace the construction: N<P² implies at most three distinct primes >sqrt P in one actual row. The fixed-band amplifier does not provide high-pair/triple moments.
4. In §8 eq. (8.9)–(8.6), the CRT modulus S is the product of visited primes. The primary error displayed before (8.6) includes S^4 x^(-1/600), controlled in the source by (U3), log S=o(log x). If the path visits even one q>sqrt P, S^4≥P²; at x=N≤P², S^4 x^(-1/600)≥P^(2−1/300), so this numerical error estimate is vacuous compared with the full volume. The result cannot be extended by simply substituting power-sized bands. The derivative and boundary-count argument also explicitly uses |nu||z_j|=exp(o(log x)), false as a uniform bound after nu=N. In the pairing step the displayed O(|nu|) interaction-neighborhood estimate becomes O(N), so the source's log savings do not compensate the stated bound. These are failures of the existing estimates, not lower bounds for every conceivable refined geometry.

## Quantitative gain / next
This identifies three independent quantitative repairs: relative shell saving P/N, power-band CRT/path counting (replace the trivial S^4 loss), and genuinely uniform moving-reflection determinant geometry. No transfer to balanced M2/M3 or to Ω is claimed. The new coarse fixed-cell high-product estimate in this cycle bypasses the need for these repairs for a restricted density-one target only. Keep the special character condition from the earlier note separate. 

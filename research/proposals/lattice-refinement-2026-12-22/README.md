# Wall II: refining the lattice countermodel and a marked Poisson constraint

- **Author (lane):** ChatGPT for Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / PR #66 unrestricted factorial hierarchy
- **Status:** proved finite lattice diagnostic and general abstract factorial-law estimate; no continuous countermodel, no arithmetic BadFamily, no Wall II closure.
- **Assumptions:** for the abstract statement, exact reciprocal-product factorial identities strictly below cutoff theta, total mass K=5/3, positive factors; for model comparison, Proposition F v3 cap as in #66. No additional analytic theorem.
- **Dependencies:** PR #66 head b6037e69ad67481d16df9ba72e0f8d6c0559058f and PR #65. F source research/proposals/claude-2026-12-16-factorable-dispersion.md.

## Statement

1. Exact lattice certificate for n=32,m=15: cutoff mK/n=25/32=.78125, maximum part <=19/32*K<1, 687 positive partition types, 684 factorial identities, conservative F cell cap utilization <.663 (including the partially intersected first and last cells). This strictly exceeds #66's 7/9. Numerical LP used no upper restriction on relative permutation-cycle density. n=34,m=16 timed out; n=30,m=15 returned numerical Unknown/Infeasible (not a proof). Three grids do not prove a refining sequence.
2. In any arbitrary continuous partition law matching the hierarchy to theta, let I=[l,u] (0<l<u) and C be its number of factors in I. Let a nonnegative marked tuple test f have positive baseline, support disjoint from I in each coordinate, and total marked mass <=T. In the probability measure obtained by weighting rows and ordered marked tuples by f, provided T+Ru<theta, for any integer R>=1,

    d_TV(Law(C),Poisson(log(u/l))) <= (2 log(u/l))^R/R!.

No independent-core or appendage representation is used. Thus tiny-factor Poisson statistics hold to very high precision even after macroscopic marking; these alone cannot constrain the unobserved conditional distribution of the large residual.

## Proof or derivation

### Exact finite refinement

The #66 normalized linear equations are used with all partitions of n=32 having max <=19, all marked partitions of mass <=15. Minimize peak conservative cap ratio with nonnegative relative density variables, no upper bound. HiGHS gives a numerical supported solution (687 positive coordinates); scale equations by exact target and columns by numerical positive weights, QR pivot to rank 684, fix three remaining coordinates rationally, and perform exact integer linear solve. All positivity, sums and cap constraints are checked by the standalone verifier (adapted from #66). The exact maximum ratio is .6627068661281454, including partial boundary cells. The certificate is losslessly gzip/base64 encoded only for transport; verifier decodes it without third party code.

Run: python verify.py certificate-32-15.json.gz.b64

### Marked Poisson estimate (new universal constraint)

Normalize the marked measure by the positive integral of f times the reciprocal-product density. Because marks are disjoint from I, the additional ordered distinct-factor count in I is C falling factorial j. For j<=R, the entire mixed test is inside theta and its integral factorizes. Thus E binom(C,j)=mu^j/j!, mu=log(u/l), exactly.

For 0<=k<R, expand the indicator C=k using binom(C,k) times (1-1)^(C-k). The alternating partial sums of the latter at consecutive orders R-k-1 and R-k sandwich the indicator, by the finite binomial identity (if C<k all terms vanish). After expectation the two bounds have width binom(R,k) E binom(C,R)=mu^R/(k!(R-k)!). The Poisson law satisfies the same bounds because its binomial moments match. For k=R, the bounds 0 and E binom(C,R) have the same width. Both laws have tail Pr(C>R)<=E binom(C,R)=mu^R/R!. Sum the widths and both tails, then divide by two in the definition of total variation:

    TV <= ( (2mu)^R + 2mu^R )/(2 R!) <= (2mu)^R/R!.

For example I=[.005,.01], R=30, T<=.49, theta=.8, hence T+Ru<=.79<.8; mu=log 2<.7. The TV bound is <10^-28 by the exact rational comparison (7/5)^30/30!<10^-28. This applies to arbitrary feasible laws, including marked laws whose macro factors do not follow PD. It does not prove independence from configurations with marked sum exceeding theta, nor imply equality of conditional total residual masses beyond the known identity.

## First unsupported estimate / gaps

No grid sequence n->infinity at a fixed positive cutoff has been established. The continuous moment law and actual arithmetic labels remain unlinked by any pointwise exclusion. The marked Poisson estimate uses exact limiting hierarchical moments; finite arithmetic test discrepancies need separate tolerances, not an assertion of exact Poisson at a fixed height. The bounded API run 51148832790 completed two calls successfully; its ZIP artifact 17587256208 is listed but not decoded by the text connector, so exact cost and contents were not available. No paid reruns.

## Quantitative gain (or quantified obstruction)

Cutoff .77778 to .78125 with exact positivity and 684 identities. The marked Poisson theorem controls the small-factor conditional law for any feasible partition, not only the multicore models, at a quantified error; the remaining information must come from marked mass beyond the cutoff or arithmetic coupling.

## Next action

Search n>=34 with a better exact LP basis or develop a universal dual robust under interval rounding; attack arithmetic residue couplings instead of inferring a continuous model from three finite grids. No main changes.

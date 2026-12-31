# Full-field local variance at P^.990: classical density replacement
- **Author (lane):** ChatGPT analytic coordinator; PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC, 21 cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint f92e37d45a9427d7411a2a9790027eef24735d97.
- **Task ID:** issue #1, Mur II full field, audit of 1103ee6 input.
- **Status:** proved density comparison and numerical exponent coverage; proposed transfer/assembly, pending independent audit. Not pointwise Mur II.
- **Assumptions:** Huxley, Large values of Dirichlet polynomials III, Acta Arith 26 (1975) 435–444, p435 (1.1), q0=1, https://matwbn.icm.edu.pl/ksiazki/aa/aa26/aa2648.pdf (equation checked in primary scan); Jutila, On a density theorem of H. L. Montgomery for L-functions, Ann Acad Sci Fenn 520 (1972), pp3–4 (1.2),(1.5), https://www.acadsci.fi/mathematica/1972/no520pp01-13.pdf (primary scan checked); standard Vinogradov–Korobov region for polylog conductors and Siegel low heights, as in prior audit. MRSTT I Corollary 1.3(ii) is the separate linear minor-arc input.
- **Dependencies:** f92e37d4 low strip, 88fa high label sweep and Fourier assembly; research/audits/sieve-published-density-audit-20261231.md §2, 5f0482e, 9a6a255. No assumed Dirichlet-family density extension of 1103ee6.

## Statement
Replace the short AP/high strip boundary by t=.8282, the local scale by H=P^.990, K in [5/3,1.68]. For fixed B,D, primitive chi with f<=log^B P, T<=P^D, and each fixed nu>0, uniformly for 1/2<=sigma<=1,
N_chi(sigma,T) << log^C P P^((2.4+nu)D(1-sigma)).
The same includes zeta. This is sufficient for the exponent inequalities in the existing low-band normalized Mellin route, with the explicit cells below. The full-field variance conclusion is an assembly candidate only.

## Proof or derivation
Huxley (1.1) bounds aggregate primitive zeros by (Q^2 T)^((12/5)(1-sigma)+epsilon) for 1/2<=sigma<=5/6. Take Q>=f polylog, epsilon<=nu/6, absorb polylogs in C. If necessary use a fixed finite mesh of sigma values, reducing epsilon and mesh size, by monotonicity. The gap 1-sigma>=1/6 permits additive epsilon here. Near 1 this reasoning would fail. Jutila (1.2),(1.5) instead bound the sum for fixed modulus f by (fT)^((omega(sigma)+epsilon)(1-sigma)) times log powers, with omega=2 for sigma>=5/6. This gives the stated multiplicative slack near 1. All implied constants depend on B,D,nu, not f or N. For T bounded use T+3, f+3. This does NOT supply a large-conductor generalization of the unverified family-density input or any unverified 1103 theorem.

High strip: for u=log_P q,t=log_P r, use t>.8282; the available interval in r induced by label block H has length h=HR/N, so h/R^(1/6) >= P^(.990-K+(5/6)t) >= P^(1/6000). Thus the classical short-progression density proof at exponent 1/6 has positive slack, allowing polylog moduli. In the proof take the zero Gram cutoff T with f²T below R^(5/6) by a fixed power; use mu=2.4+nu with nu sufficiently small for this guard. For each fixed (label block, complementary factor), the bad starts have count o(h) at the relevant scale; the separate incidence accounting in 88fa is essential, since this is not a pointwise short AP PNT.

Low strip: allowable s=u+t in [1.4924,1.6565], u,t in [.6641,.82825], and free cofactor exponent z>=5/3-s-.00001 (after small cutoffs). Take T=P^.690011, mu=2.401. The normalized zero covariance/cofactor moment bound used in f92e37d4 has exponent
  -s h + (1-1/(2k))*mu*.690011*h + (.690011-kz)_+/(2k),
where h=1-sigma here (not interval length). Use these adjacent s-boundaries:
  1.4924 1.52845 1.55145 1.56788 1.58978 1.60895 1.62586 1.63991 1.65208 1.6565
with k=5,6,7,9,12,17,26,48,68 respectively. In each cell [a,b],
  k*(5/3-b-.00001)-.690011 > .00064,
  a-(1-1/(2k))*2.401*.690011 > .00045.
Checked by rational arithmetic. Thus the exponent is <=-.00045*(1-sigma) throughout; fixed k<=68, VK region beats fixed logarithmic losses, and low ordinates require the separate classical Siegel treatment. Importantly, the density bound being substituted above is an individual primitive bound, exactly for polylog f; no assertion concerning uniform large f. Retain the primitive switch and common zero-kernel with the same j,chi in both prime factors. Partner prime-power replacement uses L² and dyadic length >T. Principal pole/low frequency term must be retained with its local Euler factors.

## First unsupported estimate / gaps
An independent referee must check the entire low-band zero covariance argument, including primitive switching, prime powers/poles and normalization, and verify the high-strip exceptional-start incidence and all Fourier gluing on the new H. The density lemma and cells are checked, not those entire transfers. MRSTT I linear minor arcs at H=P^.990 require a fixed epsilon<.010, e.g. .004; q=1,2 label arcs require uniform PNT in H (truncated explicit formula T=P^.03 with 2.401*.03<1). Classical ineffective constants from Siegel remain. No Lean executable.

## Quantitative gain
Published inputs remove the specific unverified family-density extension at cost of a longer block H. Conditional on that assembly, the target is full-field local mean-square with M<=.05936, hence J<.149 for density-one heights only; no deterministic uniform or global Goldbach conclusion. HT2 fixed-root-support result bf1c9eab is independent. Genuine growing grids from 8decefdf and eab90cc8 rule out mere grid rarity, not saturation.

## Bibliographic coverage and next action
* Classical density: Huxley for middle strip, Jutila near 1; exact split at 5/6. Avoid additive eps near 1.
* Short AP: extract explicit variance/exceptional-start lemma and certify high-label sweep.
* Harmonic: check MRSTT hypotheses and rational arcs, then full-field Fourier glue independently.
* Combinatorial/Sieve: see PR #121 genuine canonical grid obstructions; require saturation-coupled gain.
* Transfer: HT2 cap26 reconstructed separately, not global. Hughes moving-target claim not used.
* API sprint: prior PM run 53029641861 audited; cumulative known 12 calls $7.075790 estimate. No new paid invocation, rerun, workflow or main edits.

# Wall II — exact simultaneous split/projection/CDF compatibility, followed by transport rejection

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado; independent joint moment/deficit lane.
- **Date:** 2026-12-30 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source research commit:** #121 21606b5cbda747387bb077463f968268b1ef124e; direct sources 26b6871 (continuum split), cc3b525 (joint LP), 325c077 (exact joint verifier), 91f7091 (harmonic transport).
- **Task ID:** issue #1 / Mur II / joint complementary factor deficits.
- **Status:** proved exact feasibility of the stated coarse joint relaxation; refuted this witness as a candidate for the strengthened signed transport system. No global feasibility/exclusion. No arithmetic realizability claim, no cost change; Lean/lake not available.
- **Assumptions/dependencies:** fixed positive tuple exponents, BV with fixed strict margin and reciprocal-prime Mertens, as detailed and referenced in 26b6871, 21606b5 and earlier #121 notes. This is an exact interval-linear / principal-minor verification on finite columns for limiting necessary inequalities; it does not use a new prime-distribution theorem. Source witness commit 076cbf1efe18e2f9789ab0600615d740cc99c3db. Audit #160 and issue #1 through 8227706647 unchanged.

## Statement

The previous joint search (reported unfinished at 21606b5) later reached a strict *numerical proposal* at iteration 12 with 2374 accumulated linear cuts. This cycle has independently verified its exact counterpart. It simultaneously obeys all the following in the stated 5-band eta=.05 outer model:

- 149 equality targets on their rational interval enclosure, with positive weight corrections for **every** target vector in that enclosure;
- all 687 inherited scalar/H/CDF/stop-loss/gap rows, and 56 earlier isolated split cuts;
- 5,305 rational lower-enclosed continuum split PSD matrices at every one of the 32 final atom-jump thresholds (all eligible coarse prefixes, empty/all-row and marked tuple groups);
- 2,319 rational upper-enclosed projected PSD matrices at the 14 inherited fixed thresholds (one extra forbidden-factorial projection).

All checks are on the **same** exact corrected weight measure; no inference by separately passing constraints with different witnesses. The monotonicity theorem of 26b6871 implies the lower-enclosed split PSD inequalities at every threshold in (0,1] within the corresponding subbox budget domain, for these fixed tuple groups/prefixes. It does not assert continuum compatibility of every projected cone, every w prefix, or every harmonic interval. In particular the projected matrix enclosures are upper caps rather than sufficient lower caps for the actual projected constraints.

## Proof or derivation

Reproduce using

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-continuum-joint-verify.py chatgpt-2026-12-30-wall-II-continuum-joint-witness.json

from research/proposals. The 1408 encoded positive points cover 192 pattern/group pairs. Their rank-repair basis uses the same inverse-certificate arithmetic as 26b6871 with independent QR choice. The exact weighted Neumann row sums give rho<2.347e-7, beta<6.147e-9, relative correction q<7e-9, and minimum corrected weight >2.6877e-10. The exact positivity proof uses rational correction bounds for all equality interval endpoints, not the floating LP output.

All 41 Hlo rows pass minimum inward slack >.00034800, 41 Hhi >.00014881, 35 Sgap >.00028308, 436 contiguous Sloc >2.9665e-8, 134 Ssl >=8.8255e-11. The 56 individually retained earlier cuts have minimum relative slack >.08295. All 5,305 continuum lower split matrices pass the seven exact principal-minor tests, using a PSD upper bound on the corrected basis Gram; min residual/RHS determinant ratio >.00051756. All 2,319 projected upper-cap groups pass the analogous tests with min determinant ratio >.01088. These exact bounds are why the final certificate is stronger than merely a finite-grid numerical optimization.

## Quantified obstruction: new transport rows remain indispensable

Applying the new refined signed harmonic transport constraints of 21606b5 to **this same** exact witness, with its own certified q<7e-9 (not the previous q<.0093), three coarse tangents robustly fail out of 436. The worst coarse defect >.0025945017 is the pair of one prime in each of bins (.10,.15] and (.15,.20], on selected band 2. For m0=.193, raw mass .0226031349822, tiny first moment .0320969265135, slope 1.12485868715, coarse RHS .00407709195929, maximum correction error <5.323e-11.

The refined signed bound using 8 subboxes per prime exponent bin gives a still larger gap >.0064933869 for this same pair/band. In all 13 interval tests where the refined positive gap is larger than the coarse positive gap (or zero), the exact corrected inequality fails. The five mass-tangent constraints that rejected the prior 1372-column certificate were not part of this joint search; the new rejection is different and remains robust. Reproduce with

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-continuum-joint-transport-audit.py chatgpt-2026-12-30-wall-II-continuum-joint-witness.json

Audit implementation commit: 3c7c35d882bd6dff0862ff5c7db4c8a9a2d3dbc4.

This audit specializes the same exact transport formulas to the new encoded certificate and uses the tighter independently verified q bound. Signed coefficients are charged with their absolute basis correction, and outer harmonic integrals use upper reciprocal mass and log bounds.

## First unsupported estimate / next action

The remaining combined model must enforce the transport cuts together with the all-threshold split and projected PSD families (and other actual geometric constraints). The individual linear and joint-conic feasibility results now have explicit exact counterpoints to premature exclusion. Neither the 218-column linear transport witness nor this 1408-column conic witness is a certificate for the complete system. Add the signed refined transport and weighted matrix stop-loss constraints during the cutting-plane solve instead of adding them after constructing an incompatible candidate. Any asserted exclusion requires the full continuous support and exact inequality directions, not just sampled columns. Global V_(16,rest)^+<=.296 is still unproved; costs MV+H++ 3.244 (3.121 conditional), F=3.008, threshold 7/6 unchanged. No P0 or Goldbach closure.

Separate PM sprint audit and new high-moment arithmetic estimate are recorded at 9a6a255abb919511f1b4e60bc5d7113f275bc9f7 on the sprint branch; do not mix that localized genuine transfer with this abstract moment certificate. No paid API calls or reruns, no main writes.

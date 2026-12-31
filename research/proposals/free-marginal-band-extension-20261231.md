# Wall II — robustness of unrestricted W-marginal mass cap to band enlargement

- Author/lane: ChatGPT coordinator, PI Idriss Olivier Bado.
- Date: 2026-12-31.
- Base main: 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source PR #121 c05c4524cf8105312c9cdb78dc68760f7f86fd19.
- Status: proved quantitative extension under exactly the one-large-mark shape-cap assumptions of that note.
- Dependencies: same PD factorial Eq.(7) of Bharadwaj–Rodgers arXiv:2402.11884v4, BV orders 1–4; exact certificates ff45752fbbe248155893692225a4b0a56b7ea5b4 and 3562ccd52c939299214035bfe719a565877c6f85.

## Statement and proof

Keep the SAME sum of three squares Z, t=.14, cutoff Y>.25 and cap H(w)=2/(.5−w). Replace [a,b] by any interval [a−delta1,b+delta2] from the following table. The proof of c05c452 is unchanged; integrate its support-function loss over the enlarged domain. Since b+delta2<.5 the unique-mark law is still valid. For w≤.25 the marked event has probability zero, and its conditional expectation on absence is q(w). Extend the exact interval enclosure and integration to the new w cells; no refit or new law/marginal assumption.

| delta1 | delta2 | strict upper Pr(S) |
|---|---|---|
| 0 | 0 | .84304 |
| .003 | .003 | .85355 |
| .0048 | .0048 | .86056 |
| .01 | 0 | .85197 |

The enlarged .0048 band therefore STILL excludes critical mass 1000/1161. The same bound applies to the restriction of a larger selected measure to the band; restriction preserves the cap and coarse shape assumption. Thus any common coarse selected law of mass >=1000/1161 must place >.01828 outside [a,b], or >.00076 outside the .0048 enlarged band.

## Gaps and next

These bounds are on the restricted coarse family, not on arbitrary full-partition conditional bias; no actual arithmetic upper estimate of that bias. Lean unavailable. The exact driver reuses the previous polynomial and interval proof without changing either, and asserts all four rational bounds. No paid calls or reruns, main unchanged.
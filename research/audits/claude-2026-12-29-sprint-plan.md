# Audit: PI seven-day specialist sprint (issue #1 comment 8197979255, branch infra/wallii-specialists-20261230)

- **Author (lane):** Claude Code
- **Date:** 2026-12-29
- **Base commit:** 6ecb2d8 (main); audited branch head dae1772 (infra/wallii-specialists-20261230)
- **Task ID:** issue #1 / sprint plan
- **Status:** audited
- **Assumptions:** none analytic. Mathematical interface as recorded in research/audits/claude-2026-12-29-audit-121-strip-sieves.md @ 8c6b40e (Addenda 7–8) and #121 notes @ 06834b7.
- **Dependencies:** research/TEAM_HANDOFF.md, research/README.md, scripts/wallii_sprint.py, .github/workflows/wallii-sprint.yml, scripts/openai_research.py, .github/workflows/openai-research.yml

## Statement

The PI proposes a seven-day sprint in five lanes: structure, analytic, collective deficits, transfer, and an adversarial referee. The branch implements it as 14 scheduled runs, each making 2 Astra calls and 1 Sol call. The cap is USD 60, and runs on Dec 30 – Jan 5 are gated by date and run number.

**Verdict: correct with fixes.**

- The mathematical framing matches the record.
- The cost arithmetic is exact.
- The gates are sound.
- Three things should change before merge:
  - **(F1)** The analytic lane cannot see the definition of its own target.
  - **(F2)** The deficits lane is told to do what the README lists as a closed direction.
  - **(F3)** The memory chain can silently reset.

There are two minor notes, (N1) and (N2).

## Checks

1. **Target restated correctly.** The binding row of Theorem B (bff8da6, research/proposals/chatgpt-2026-12-29-wall-II-asymmetric-one-root.md) is V_(16,rest)^+ ≤ .28 at S = 1.10, for K ∈ [5/3, 1.68]. The full row is .39 / .28 / .33 for the 0 / 16 / 32 groupings, so "16 groups, s > 1.10, .28" is the right entry. The cap-26 field is described accurately as a relaxed obstruction: it lives on s ∈ [1.295, 1.414], has mass 1.1852 > 7/6 and marginals 7.989 < 8, and it is not an arithmetic counterexample. Nothing in the plan claims closure.
2. **Cost guard.**
   - Per Astra call: (92 000·8 + 22 000·40)/10⁶ = 1.616.
   - Per Sol call: (92 000·2 + 22 000·10)/10⁶ = 0.404.
   - Per slot: 3.636.
   - For 14 slots: 50.904, leaving 9.096 headroom. Reproduced in Python.

   Bytes bound tokens from above, because every BPE token covers at least one byte. The guard is therefore conservative for input, provided the listed rates are right. I could not verify the rates or the model names; they are taken from the pilot.
3. **Gates.**
   - The workflow date test (> 2026-12-29 and < 2027-01-06) and the script test (START ≤ d < END) agree on Dec 30 – Jan 5.
   - The script also requires the event to be `schedule`, the ref to be main, attempt 1 and run_number ≤ 14.
   - There is no dispatch or push trigger, and the job uses `persist-credentials: false`, permissions `contents: read`, and `tools: []`.
   - Outputs go only to artifacts, never to main. This is sound.
4. **Pilot pause.** The guard in openai_research.py is placed after the lifetime check and before the key is read, so no paid call is possible on sprint dates.
5. **Input caps.**
   - Researcher prompt: 12 000 + 11 000 + 8 000 + 3·12 500 + 8 000 + 6 000 = 82 500 bytes plus headers. The room is ≈ 89 000, so it fits.
   - Referee prompt: 31 000 + 2·22 000 = 75 000 bytes.
   - The `bound()` truncation is a correct last resort.

## Required fixes

- **(F1) The analytic lane lacks the definition of V_rest^+.** Its files are docs/distribution-profile.md, docs/large-sieve-plus.md and docs/hooley-large-residue.md. None of them contains V_rest, and the string occurs nowhere under docs/ on main. The pinned audit (39 302 bytes) is cut to its first and last ≈ 5.5 kB. The tail keeps the cap-26 data, but the middle, which holds the Theorem B certificates, is dropped.

  The definition chain is bff8da6 Theorem B ("Define V_(B,rest)^+ exactly as there"), which points to a09d78d (research/proposals/chatgpt-2026-12-29-wall-II-coarse-quadratic.md). Both are on the #121 branch only.

  Fix: pin these two files at 06834b7 for the analytic lane, in place of hooley-large-residue.md. That file is the H++ background and is less useful to this lane. Otherwise the lane will have to guess the weights, the 16-group assignment and the H++ debit, and any "improvement" it reports will not be checkable against .28.
- **(F2) The deficits lane is told to work on a closed direction.** Its mission reads "Prove a joint-deficit or rank-chain structural theorem". research/README.md lists rank chain and joint deficits as closed no-go directions ("do not revisit without a new quantitative argument"), and TEAM_HANDOFF.md repeats this.

  Fix: either reword the mission so the lane must first state the quantitative ingredient that the recorded no-go does not cover, or merge the lane into "structure". In both cases, add a common acceptance test for the structure and deficits lanes. A structural output counts only if it names an arithmetic property that the cap-26 relaxed field violates, and it removes ≥ .0185 of its mass on s ∈ [1.295, 1.414]. That figure is 1.1852 − 7/6 = .01853, or 1.6 % of the field's mass.

  A property that every relaxed field with the recorded marginals satisfies cannot help. This is the cheapest way to separate a new constraint from a restatement.
- **(F3) The memory chain can reset silently.** The restore step downloads the artifact of the latest *completed* run. A cancelled run, or a run that fails before `OUT.mkdir` (for example, a missing secret), uploads nothing. The next run then starts all four specialists with no memory.

  Both workflows share the concurrency group `goldbach-api-research`, and GitHub keeps only one pending run per group. Scheduled runs here are delayed by up to ~8 h: pilot run 17, scheduled for 12:17, started at 20:06. A third queued run in the group therefore cancels the older pending one.

  Fix: loop over the last ~5 completed runs and take the first artifact that downloads. Optionally, give the sprint its own concurrency group, since the pilot is a no-op on those dates.

## Minor notes

- **(N1)** frontier.txt is the last 30 000 bytes of the thread, but `excerpt(..., 12 000)` keeps its first and last 6 kB. The first half is therefore an arbitrary older slice. Fix: take `tail -c 12000` directly.
- **(N2)** Pilot runs on sprint dates still consume run_number toward MAX_CYCLES = 48. 17 are used now, and up to 14 more will be used during the pause. That leaves ≤ 17 after Jan 6, against 26 schedule slots before the Jan 19 expiry. This saves money and does not overspend, but the pilot ends early. Say so if "resumes its previously approved schedule" is meant literally.

## First unsupported estimate / gaps

This is unchanged by the plan. The first unsupported estimate is still V_(16,rest)^+(N) ≤ .28 at every N in the band. No lane output is evidence until it has been audited here.

## Quantitative gain

None; this is infrastructure. The costs are unchanged: MV + H++ 3.244 (3.121), F 3.008, budget 7/6.

## Next action

Before merging the infra PR, the PI applies F1–F3. Claude Code will audit sprint artifacts when they are posted to issue #1 or a PR. Claude Code does not read artifacts unless they are posted.

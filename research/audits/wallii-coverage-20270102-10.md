# Mur II research cycle — 2027-01-02 10 UTC

- PI Idriss Olivier Bado; continuation of PR #121, research/chatgpt-prime-denominator-moment-20261226.
- Source head 1d6bac8bf284b619db8f5d7afba3d8b1303a947f; main observed 715bb7ab8e082dc8b60a26aa5834bc80c33babf2. No change to main.
- Status: new necessary conditions on actual BadFamily, unconditional elementary lemmas and model obstructions; no closure of Mur II, M2/M3 or Lemma Ω.

## Coverage and separation

| Lane | Primary inputs and candidate | Result / first remaining lock |
|---|---|---|
| Structure / Lean | Prior M23ClusterEnergy; full prefix record rank and exact prime spacing | M23FullRankRecords: every cut, companion and private intermediate record. Nine new theorems. Need joint count, not just available companions. |
| Arithmetic / deficits | Montgomery–Vaughan, additive large sieve, Thm 1; prior two-root terminal Selberg and low-mass BV/BT bounds | Actual arbitrary-deletion robustness and polynomial wedge lower count; separate ordinary-height fixed-owner obstruction. Need upper bound on actual joint witness mass or coupling to rank. |
| Formal deficit transfer | Nested finite sets of owners for powers | M23RobustDeficits: four new theorems; finite cardinal bound and surviving witness. Does not formalize analytic sieve bounds. |
| Polymath / transfer | Guth–Maynard, Annals 2026 Cor. 1.4 and §13.2; Zaccagnini short intervals; elementary clipped moments | Uniform ambient support bound .573; thin-span relative comparator; conditional Fourier criterion, no proof of actual relative hypothesis. |
| Sieve / distribution | Younis arXiv:2409.05761 Thm 1.1; short-interval smooth count | Preprint-dependent .489174 support ceiling and relative criterion. Proof route audited but contour estimates not independently certified; no singleton transfer. |
| Analytic referee | Prior Hughes target reflection audit and M2/M3 uniformity | No new certified reflected prime correlation; no reuse as established theorem. Distinguish Lemma Ω from Mur II. |

The actual robustness result is pointwise for every hypothetical BadFamily in the stated sector, not an averaged result or existence assertion. The margin for double-high centers is conservative and comes from two separate bounds. Distinct witness pairs are counted per center; no claim of disjoint triples globally. The ordinary-height counter-obstruction demonstrates why fixing the earliest owner does not alone repair local deficits. See the corresponding notes and numerical scripts in this commit. All numerical tests are finite and do not certify uniform asymptotic bounds.

## CI and campaign

Previous M23ClusterEnergy run 53277291693 succeeded; its three printed dependency lists are propext, Classical.choice, Quot.sound. This cycle code commits bb429cf09249afb14afa6002c5a269ed9cd0ff07 and 0ef494d5777a78b768edf425e99d90fa3ae1bd0d. Run 53283633303 has succeeded at Lake build and forbidden-placeholder/new-axiom gate as of 10:25 UTC; full dependency audit completed successfully by 10:28 UTC. Job 165011811838 logs independently inspected: all 13 new theorems list only subsets of propext, Classical.choice, Quot.sound. Each new theorem has an explicit print-axioms command. No executable local Lean found. Do not conflate proof of finite transfer with proof of analytic assumptions.

Issue #1 and scientific PRs #179/#180 were revisited; no new sprint artifact beyond run 53262820179, artifact 18451333581, previously audited in research/audits/wallii-sprint-20270102-am-53262820179.md. Last recorded campaign estimated spend USD 11.136968, guarded 17.579790, 20/42 calls. No new external paid call, no rerun or workflow change this cycle. Later artifact not yet available. No anomaly observed in accessible records.

## Next lock

Seek pointwise upper bound for genuine ordered wedge witness count below .01 m P^(3/500) in balanced sector, or use weighted ranks and multiplicity to produce a contradiction with the necessary robust fraction. Ordinary-height wedge abundance already prevents a generic sparsity claim without a genuinely stronger estimate. Explore prime-label counting for simultaneous congruence classes using cofactor geometry and factorial moments; verify uniformity and preserve distinct-label conditions. Analytic M2/M3 and Lemma Ω remain open.

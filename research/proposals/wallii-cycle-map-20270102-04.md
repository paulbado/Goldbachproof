# Research cycle 2027-01-02 04 UTC — lane map
Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR121 2195b00ab51d0c5417570e85bc52916f32068277; sprint 61681aa8829295d666d0c7b616861a459987b2cf.
| Lane | Primary proof candidate and locus | Dictionary / outcome | Remaining lock |
|---|---|---|---|
| Harmonic/transfer | Montgomery–Vaughan 1973, Thm 1 eq 1.4 p119; Rosser–Schoenfeld 1962 Thm9 p71 | actual reduced denominator Z_d; adaptive sign sigma(N,d); weighted CRT collision kernel; proven paper theorem for all rough d<=P^beta | high-high products >P; exclude exceptional heights |
| Harmonic alternative | Vaughan 1977 §3 p137–138 | reflected convolution; major/minor arcs with log^14 exceptional loss; weaker than adaptive bound | no pointwise estimate |
| Arithmetic | Tao 254A notes 1 §3 Lemma30 | divisor bound applied to coefficient product in genuine directed prime-label cycles; elementary child-gcd theorem uniform per N | saturation forces neither cycles nor high child mass |
| Sieve | Tao–Teräväinen Lemma3.2 p14 | two forms N-rx,N-sx; candidate log saving for product collision energy | uniform two-form sieve transfer and saturation lower energy |
| Polymath / referee (coordinator) | prior sparse-set, row gap, and actual-factor proofs on PR121 | combine small-moduli adaptive theorem with existing terminal cap; generic AP/L²/row-weight countermodel not repaired by fake moments | actual N-dependent label masks and second-generation interaction |
| Hughes Thm12 / Corrádi–Kátai | previously requested 2612.15815, audit status unchanged in this cycle | do not identify unreflected fixed-residue theorem with reflected mobile N; no new use here | direct primary-source transfer and complementary bands |
| Lemma Ω | distinct from Mur II | no new uniform Ω estimate in this cycle | remain separate; not certified |
CI candidate finite Lean lemmas in Goldbach/M23AdaptiveCollision.lean; source has no holes or new axioms, but kernel/axiom audit pending at commit time. No local executable. Campaign last visible run 53192853874 (Jan1 PM), no Jan2 AM artifact visible at 04:13 UTC; previous cumulative estimate $9.236218, conservative $13.943790, 17/42 calls, unchanged as far as observed. No paid reruns or API invocation; no workflow changes. Do not infer Jan2 failure from delayed visibility alone.

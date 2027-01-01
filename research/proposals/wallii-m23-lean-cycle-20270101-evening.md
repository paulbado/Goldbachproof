# M2/M3 Lean-first cycle — 2027-01-01 evening

Status: unconditional formal arithmetic and scalar interfaces, conditional analytic reductions, separately audited corrected HT3. Goldbach, Lemma Ω, and full Mur II remain open. Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source research head 159a70f827e18f1898f7b756c438c483ce8cf1e5. No main edits; no external paid API or paid reruns.

## Formal checks (actual CI)
- M23MarkedEuler: principal_numerator, principal_euler, marked_density. For every f>0, the full divisor identity sum_{b|f} μ(b)/b=φ(f)/f, not just squarefree f; the normalized marked principal density is 1/(gpf) under stated nonzero hypotheses. The pinned Mathlib interface required a local totient definition from Nat.sum_totient and explicit casts; earlier elaboration failures were repaired. CI run 53197351194, job 164736315456, success, 18,322 build jobs. The three declarations depend only on propext, Classical.choice, Quot.sound.
- M23ExceptionalGram: threshold_pointwise, threshold_gram; if sum u²≤A, sum v⁶≤B, |u|≤s, t>0 (see exact Lean hypotheses), sum u²v²≤(t^6 A+s²B)/t^4. This is a replacement for a fractional interpolation step, not a proof of either moment. Same CI and standard axioms.
- M23LocalizedLevel: localized_level_opt, localized_eta_opt, localized_exponent. Constraints imply σ≤5/42 and η≤10/237; terminal exponent 217/395. CI 53195085710, job 164729152738, success, standard axioms.
- M23MajorArcGram: mobile_quotient_congruence, four_cycle_identity, four_cycle_sum_diff, rank_one_kernel_square. CI 53187146777 green. The identities do not establish cancellation of arithmetic coefficients.
 
CI forbidden-axiom guard and transitive audit passed on 159a70f; no sorryAx, no added axiom disguising M2/M3. The relevant methods prove actual arithmetic identities and reductions; the bounds on sums of primes over growing domains remain separate.

## Coverage matrix and first remaining locks
| Lane | Source/commit | Achieved | Gap / continuation |
|---|---|---|---|
| Hybrid large sieve and exceptional conductors | 26470db7ac361da0e6f2c42097d4c23f20bc50b6 | High even moment, polylog-size global exceptional primitive conductor list, uniform over t, windows and rough cutoff | Arithmetic divisibility exceptional heights not removed; reflected amplifier conditional |
| Localized reciprocal sieve | eb06a843985e253912034709e7c57a66761d2fb7 | Quantitative localized Type II candidate terminal exponent 217/395; rational check of 159 bands, scalar Lean | Analytic/collision transfer must be proved; not an unconditional bound for all heights |
| Hughes Thm 12 | 4be65787edd685b1e2639b781382adc2f179f384 | Fixed offset distinguished from mobile target; conditional uniform reflected actual-Lambda implies a strengthened real-zero-free bound | No claim Hughes invalid; reflected extension not proved |
| Arithmetic joint deficits | 650892828cd43e892233a889b5e920c96df3efce | Positive-density genuine prime subset with BV-type distribution and all existential rank cuts, marked true deficits robust against small deletion; fixed 5/3≤K<2 | Not full-family BadFamily, K=2 excluded; must use structural information beyond those properties |
| Sprint analytic HT3 | aa6bd550675257fb8081e5f3558969a8d9e5ecd1 | Huxley 1975 density + hybrid LS + smoothed Mellin + Gram + Selberg, reconstructed corrected domain (44), independent mathematical review, cap 2000/159 | Global V16 redistribution; complementary domain; effective threshold; no Lean proof of analytic (44) |
| Marked low Mellin | c0eea1f9f65014a5c20894246785422357be8adb | Exact principal factor, elementary low-height saving incl nonsquarefree d, 47,200 exact tests | Signed full Type I high heights and Type II |
 
The sources of HT3 are classical, including Huxley, Acta Arithmetica 26 (1975), pp.435–444, eq. (1.1); the proof is supplied in the sprint branch, with independent detail on the smoothed explicit formula and primitive Gauss/large sieve derivation. No assertion that a preprint or model agreement validates a theorem. All numerical tests are finite diagnostics. No mixing of the Ω task with Mur II.

Next exact Lean analytic target: use real arithmetic Mellin/character sums with the quantifiers from the analytic note; prove the remaining moment estimates or provide a weaker sufficient pointwise/global V16 bound. No assumption equivalent to the target accepted as closure. In parallel, seek redistribution of mass across groups, not merely the cap-26 slab.

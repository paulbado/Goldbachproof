# 31 Dec 2026, 16 UTC — specialist cross-audit and common local-height bound

- **Author:** ChatGPT coordinator / PI Idriss Olivier Bado; issue #1; PR #121 and specialist sprint.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 initial c43600395087f21254bcc711aefcc5a933032937; sprint initial e4b230d6bde6083cc03e1e53651af1db753d5737.
- **Status:** partial proofs and necessary conditions; no deterministic uniform closure. Independent review of new sieve/variance dependencies still required.
- **Assumptions / dependencies:** source notes below; GM Cor.1.4, dual additive LS, inherited (D), Xi–Zheng individual residue estimates and shared cofactor envelope.

## Statement and proof: two different locks on the SAME local height set

Let P→∞, I an integer interval of length ≥P^.134 throughout [P^(5/3),P^(42/25)], E=I∩2Z. Define weighted Omega target R_1≤(K−.5−.002)P as in 9804385e, and genuine high-pair J<.149 as in b31f4646. The former has limiting lower density ≥1994/3293=.605526875... from the published analytic inputs. The latter has limiting lower density >.5140 given inherited fixed-height cap (D). Both uniform in I. On the same E, the union bound for failure sets gives

    liminf_{P→∞} inf_I # {N in E: R_1≤(K−.5−.002)P AND J<.149}/#E
        ≥ .5140−1299/3293 > .1195.

No independence, no assertion for EVERY height or other bands. For K≤5/3+.0001 prior J lower bound .5968 gives common fraction >.2023. Fixed P, not all P simultaneously.

## Coverage matrix

| Specialty / primary source | New result and reference | First remaining lock |
|---|---|---|
| Sieve, Xi–Zheng I §6.4 proof regimes (author v3, DOI 10.1090/tran/9727), II §3.4 ν=8 (IMRN rnaf337) | 9b310e061f39626e9ed01923d0cdf6b043cd8199; checker 05266bd4b57ac1911374ecaeb3c83cc87f5f3652. Root checked source min formulas and theorem II. Necessary h_.001>.0774, Y_.001>.1259, h_.044>.0007, positive excess >.0018247, triples <.211, narrow cohort >.0569. Publisher PDF inaccessible; use proof not overlapping printed branch. | Joint upper cap on same saturated rows. |
| Arithmetic, cofactor PD / stick-breaking, Iwaniec cofactor cap | 4f0a3a2fd3ccec5c1f7eede2bb4574ce19368baa. Narrow-b saturation forces >.070 exact-double marked rows with w∈[.0004,.138], r≤P^.9901, p=P⁺(v)>v^(1/5), covered by balanced cycles ≤12; >.058/.044/.026/.009 for length14/16/18/20. Generic >.0128 for length20 refutes generic upper .009. 89997 finite checks. | Saturation-conditioned arithmetic upper, not generic cycle cap. |
| Harmonic / transfer, MV III Cor.28.2, Khale (3.3), Siegel and Vaughan | e0605386642948cfa760ad3ed247dac1d4bafa0c. For each fixed C weighted high-pair variance O(P/log^C P); density-one on windows ≥P/log^A P (A fixed). Root checked proof structure, not all inherited analytic inputs. D-dependent full J. | Ineffective constants; no polynomial-short L² or pointwise control. |
| Analytic referee, GM Cor.1.4 + MV Thm1/duality | 9804385e89357df693a96644ed830d645e700ac3, checker 7b45834cb8fd607c4b3a785a5fd569b855591b4f. Prime-label reversal gives complementary mass 1−θ; dual LS concentrates lower band. Local Ω failure fraction ≤(1−ρ)/(2k−1−ρ−2η), ρ>2/15, without F or D. Source theorem/formulas reopened. | Exception set not shown empty. |
| Polymath / transfer | Common-height intersection above; Hughes moving-reflection not licensed by cited zero-density estimates. Keep determinant/large-residue and Ω dependencies separate. | Exact pointwise estimate and effectivity. |

## Campaign audit and next action

Read main, #121, issue #1 (125 comments, latest 8254188506), Claude #168/#169. Three successful completed sprint runs visible: 52698867986, 52826546130, 52919879271 (AM/PM/AM). Prior lanes/referee objections retained; cycles errors empty. Nine observed paid calls, estimated USD 4.917372, below guard 50.904 and 42 calls; not actual billing. At 16:12 UTC the scheduled PM 12:27 run is not visible: no fourth artifact or diagnosis of provider/key failure; recheck, never manually rerun. Lane excerpts not certified. Lean/lake absent. First unsupported estimate remains genuine saturation-dependent upper cap or uniform deterministic Ω/high-pair bound; local success on two statistics is not Goldbach. No paid call, rerun, workflow or main change.

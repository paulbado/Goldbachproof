# Cycle 2027-01-02 06 UTC — Mur II lock register / independent referee

- **Author/lane:** ChatGPT coordinator, PI Idriss Olivier Bado.
- **Date:** 2027-01-02 UTC.
- **Source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 head 94618112561936b4662fad04e4d80754df4493e7.
- **Status:** unconditional partial paper results, finite Lean interfaces submitted for existing CI. No cost-envelope change, no M2/M3 closure, no Omega transfer.

| Specialty/source locus | Actual transfer | Remaining lock |
|---|---|---|
| Arithmetic: CRT; elementary divisor bound; prior actual terminal injection | Cross-root two-sink pair capacity, and cofactor-pair/terminal packing of directed two-edge paths | Need saturation to force more mass than a sparse target core or cofactor support can absorb. Short cycles do not imply global expansion. |
| Sieve: Ford §4 p43; Montgomery–Vaughan Thm2 (1.10); previous effective two-root lemma | Exact root count of s(N-as); F(N) times sum of F(a) over (a,N)=1 cancels inflation by Möbius/divisor averaging; actual weighted path counts in product-long and descending dyads | Ascending short windows and terminal intermediate labels; need saturation-dependent lower mass. |
| Harmonic: Baier math/0512228v1 Thm1, Lemmas1–4; Montgomery–Vaughan Thm1 and duality; Rosser–Schoenfeld (3.5),(3.32),(3.42) | Direct sparse-fraction determinant counting with rough denominator sieve, effective spectral logarithmic gain at Q=P^(4/3), simultaneous coarse moving boxes | Exceptional heights nonempty in bound; fixed positive power beyond 4/3 still inaccessible; no arbitrary per-modulus adaptive masks. |
| Lean arithmetic: Mathlib pinned fc4f59e577feb1a4956671bc04ac18aaaf8cd842, Finset.card_le_card_of_injOn, M23RoughCollision.terminal_interval_unique | Exact two-step path formula and three injections, finite cofactor rectangle card, dyadic sink scalar optimization | CI not yet certified at initial commit. Analytic sieve and spectral estimates are not yet formalized. |
| Polymath: off-diagonal incidence geometry / sparse LS / cofactor product transport | Three different projection injectivities are genuinely cross-root, but product alone can repeat (explicit numerical witness), so divisor multiplicity is necessary | No claim of contradiction from path growth alone. Hughes fixed-shift transfer remains blocked as reported in previous cycle. |
| Lemma Ω | Separate wall, no new estimate | Remains open. |

Referee checks this cycle: reread source #121 notes and existing Lean modules, main recent commits, #1 discussion and Claude audits #176–180, plus prior cycle map. Re-derived local root counts, divisor Euler factors and cancellation error in the path-sieve note; checked critical sparse-fraction proof's coprimality, t divisor of rho restriction, interval length, explicit R^4 sieve remainder, dyadic coefficient square sum, and moving-box error quantifiers. These are paper checks, not certified external referee or Lean verification. Earlier cost cap remains unchanged since the new logarithmic/geometry bounds do not supply the pointwise budget.

Campaign: at 06:18 UTC schedule run listing still ends in specialist run 53192853874 (Jan1 PM) and regular API run 53191485656, previously audited. Jan2 AM slot not yet visible; prior delays up to seven hours, so no claim of failure from absence alone. Cumulative known estimated $9.236218, conservative $13.943790, 17/42 calls. No extra paid calls, no paid rerun, no workflow edit, no main edit.

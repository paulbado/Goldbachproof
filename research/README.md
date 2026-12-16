# Shared research record

This folder is the common scientific memory of the three lanes described in
[`TEAM_HANDOFF.md`](TEAM_HANDOFF.md) (added in PR #2): the human PI, ChatGPT and Claude Code. Coordination thread: issue #1.

## Layout
- `proposals/`: new arguments, one file per contribution: `<author>-<YYYY-MM-DD>-<topic>.md`.
- `audits/`: reviews of a proposal or of an existing result, same naming.
- `TEMPLATE.md`: the header every contribution must carry.

Existing material is **not moved**. It stays in `docs/` and is indexed below, so that nothing already cited breaks.

## Index of the existing record (main @ 55b8eb1)

| Result | Where | Status |
|---|---|---|
| Formal reduction: Goldbach ⇐ WallI(74) ∧ WallII(74) | `Goldbach/*.lean` | Lean, standard axioms only |
| Theorem A, Lemma L1, Lemma T (threshold `K − ½`) | `docs/residual-region.md`; paper §5 | proved |
| Theorem S (divisor switching) | `docs/switched-sieve.md`; paper §5 | proved |
| Corollary EH (level 0.99087 at K = 5/3) | paper §7 | conditional |
| Theorem E (smoothness exponent) | `docs/wall-exponent.md` | proved |
| Propositions H, H′, H⁺, H‴ | `docs/hooley-large-residue.md` §§1–8, 10 | audited; H′, H‴ with technical caveats |
| **Theorem H⁺⁺** (level `(5−K−2t)/6`) | `docs/hooley-large-residue.md` §9; paper §6 (`thm:hpp`) | proved; independent referee audit `audits/claude-2026-12-16-hpp-referee.md` |
| Proposition J; Pascadi / Deshouillers–Iwaniec obstructions | `docs/hooley-large-residue.md` §§11–12 | audited / assessment |
| LS⁺, LS⁺⁺ (exceptional heights `< X^{1/2}`) | `docs/large-sieve-plus.md`; paper §6 | proved (LS⁺⁺ uses H⁺⁺) |
| Closed directions: rank chain, discriminant/resultant, joint deficits | `docs/large-sieve-plus.md` | no-go, do not revisit without a new quantitative argument |
| **Wall II, Lemma Ω** | — | **open** |

## Rules (from the protocol, restated)
- Every contribution carries the header of `TEMPLATE.md`.
- No gain is claimed before an error bound has been derived and optimised.
- No fabricated references. No `sorry`, hidden axiom or `native_decide` presented as a proof.
- Each contribution goes on its own branch or file; cross-review comes before merge.
- Only the human PI authorises the integration of scientific claims into `docs/` or into the paper.

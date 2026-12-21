# Goldbach API research pilot

This is a separate research lane, not a proof certificate. It uses the public repository's existing scientific record and follows the proposal / adversarial-audit separation. It leaves all Lean statements and proof statuses unchanged.

## First run

1. In OpenAI organization EST use a key belonging to the intended project. The key's display name can be Research.
2. In GitHub Goldbachproof Settings → Secrets and variables → Actions ensure a repository secret named exactly `OPENAI_API_KEY` exists. Never commit or paste the key in an issue.
3. Review and merge this infrastructure PR if the PI approves. GitHub requires the dispatch workflow to exist on the default branch before it can be manually launched.
4. Actions → Goldbach API research (manual pilot) → Run workflow, using the reviewed default branch.
5. Download the artifact containing proposal.md, audit.md and usage JSON. Only submit reviewed mathematical material in research/proposals or research/audits, with the shared TEMPLATE header and exact source commit.

Following the PI's activation request, the first merge touching the workflow on main starts one cycle; thereafter GitHub schedules cycles at 00:17 and 12:17 UTC. Manual dispatch is still possible on vetted code. PR events never spend credits. The workflow uses the read-only GitHub token and only sends a fixed list of public research documents to the OpenAI Responses API; it does not send repository secrets as model input, execute model-generated code, or write to main.

## Cost and stopping

- Exactly two sequential requests at most: GPT-6.3 Astra (proposal) and GPT-6.2 Sol (referee).
- Standard reasoning high, at most 25,000 output tokens (including reasoning) per request; no automatic retries or outside tools.
- The guard limits input bytes and rejects a call if its conservative indicative price exceeds USD 3, using the current standard short-context rates (2026-12-21). The two-call guard is therefore approximately USD 6 maximum per run, not a binding platform billing limit. Actual usage is reported using returned token counts and the listed rates, before discounts or any cache surcharges. Check actual charges and remaining credits in the API billing dashboard.
- Lifetime cap: GitHub run_number <= 48, first attempt only (reruns are skipped), plus the expiry guard. At current standard rates and the 220,000-byte request guard, the conservative indicative combined bound is $3.47 per cycle, about $166.56 across 48 cycles, not an enforceable provider billing cap. Manual runs count toward the cap; other applications using the same organization are not included. Monitor actual remaining credit; do not enable recurring billing blindly.
- Stops on or after 2027-01-19 UTC, conservatively before the date specified in the credit email. A timeout or incomplete response may still incur costs; partial artifacts are retained, not retried automatically.
- The second call is skipped if the proposal fails, is incomplete, or the prompt exceeds its guard.

## Scientific scope

Each cycle rotates through six distinct technical targets and reads the tail of the last successful proposal/audit artifact as untrusted data to reduce duplication. Primary aim: new quantitative argument for the pointwise Wall II / Lemma Omega estimate, especially the residual band P^(5/3) <= N <= P^(2-epsilon). The source record includes the large-sieve, dispersion and factorable-weight work. Missing or trimmed source text is marked. The generated candidate and referee opinion are both unverified; matching conclusions from two models are not an independent mathematical proof.

Lean execution and counterexample searches are intentionally not automated in this pilot. Generated code and proofs require human review; run existing Lean/finite-check workflows only on vetted changes.

## Local non-billable check

    python -m py_compile scripts/openai_research.py
    python scripts/openai_research.py --dry-run

The dry run reads selected source files and never calls the API. A local mocked HTTP test of the proposal/audit loop is possible without a real key. After credits expire or 48 workflow run numbers have been consumed, disable the workflow in Actions to stop even free/skipped scheduled triggers.

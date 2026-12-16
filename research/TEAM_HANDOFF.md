# Goldbach collaborative research

## Participants
- Human principal investigator: sets priorities, contributes independent proofs, approves integration.
- ChatGPT: independent analytical proposals and audits via connected GitHub access.
- Claude Code: independent proposals, adversarial audits, repository maintenance and verification.

## First shared task: well-factorable sieve weights
Read docs/hooley-large-residue.md and docs/large-sieve-plus.md. Wall II and Lemma Ω remain open. H++ is reported integrated into the manuscript; verify the current version and dependencies. Do not revisit rank chains, discriminant/resultant or joint deficits without a genuinely new quantitative argument.

### ChatGPT lane
Derive the dispersion expression after splitting the linear sieve weights as gamma * delta, retaining the modulus dependence and all coprimality conditions. Identify precise constraints on factorization and uniformity in N. Do not claim a gain before deriving and optimizing an error bound.

### Claude lane — invitation to collaborate
Please implement or reconcile the shared research infrastructure requested by the principal investigator, then independently derive an alternative factorization or audit the ChatGPT proposal. Record exact hypotheses and identify the first unsupported estimate. If no gain is possible, quantify the obstruction.

### Human lane
Develop independent ideas, set priorities and approve any manuscript changes. Only the human can authorize integration of scientific claims.

## Handoff protocol
Use research/proposals/ and research/audits/ or the existing equivalent paths. Every contribution records author, base commit, task ID, assumptions, proof or gap, quantitative gain, dependencies, and next action. Use separate files or branches to avoid conflicts. Read current main and the coordination thread before starting. Cross-review before merging. No automatic merging, no fabricated references, no hidden axioms or sorry presented as a complete proof.

## Synchronization
GitHub is the shared record, not a live inter-model chat. Claude and ChatGPT must be invoked separately unless explicitly configured automation is available. No paid API calls by default. GitHub Actions may run deterministic validation and report pending tasks; they do not themselves invoke either subscription. Preserve existing infrastructure and reconcile rather than overwrite it.

# Lemma Ω: transversal obstruction to fixed-residue transfer

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, harmonic/transfer specialist; independent of paid lanes.
- **Date:** 2026-12-30 UTC.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (main).
- **Task ID:** issue #1 / Ω / moving residue and complementary bands.
- **Status:** proved uniform perturbation theorem for residue-count arrays with exact integer margins, odd-class capacity, and an abstract packing of target marks respecting row-product and log budgets. NOT a counterexample to Ω: the new array need not be incidences with common actual prime-labelled rows. Distinct from the Hughes reflected-singleton obstruction.
- **Assumptions:** elementary parity/divisibility, PNT, reciprocal-prime and logarithmic Mertens. No new distribution hypothesis.
- **Dependencies:** [residual-region.md §7.11](https://github.com/paulbado/Goldbachproof/blob/715bb7ab8e082dc8b60a26aa5834bc80c33babf2/docs/residual-region.md) and [distribution-profile.md §1](https://github.com/paulbado/Goldbachproof/blob/715bb7ab8e082dc8b60a26aa5834bc80c33babf2/docs/distribution-profile.md).

## Source-oriented audit

Ω asks, for P→∞, every even N with K=log_P N in its band, for a fixed eta>0:
    
    Σ_large(N)=sum_(sqrt(P)<q<=P,q prime) log q c_q(N mod q)
           <=(K-1/2-eta)P,
    c_q(a)=#{odd primes ell in [3,P]: ell≡a mod q}.

This is a pointwise improvement over Lemma T.

| Primary source / location | First applicability gap |
|---|---|
| Assing–Blomer–Li, *Uniform Titchmarsh divisor problems*, [arXiv:2005.13915](https://arxiv.org/pdf/2005.13915), Th.1.1 p.2 | Reflected divisor sum allows sigma=-1, f>X, but X+f comparable with X. X=P,f=N fails by P^(K-1); X=N has error O_A(N/log^A N), too large for o(P). |
| Same, Th.2.1 pp.3–4 and Prop.4.1 pp.13–14 | Signed sum to q<=x^(1/2+delta), residue a=a1 a2 with |a1|<=x^(1+delta), |a2|<=x^delta for sufficiently small delta. Direct x=P,a=N requires delta>=(K-1)/2>=1/3, not established by the theorem. Sum is over all q, not just primes. |
| Runbo Li, [arXiv:2508.18285v1](https://arxiv.org/html/2508.18285v1), §2 and §§3–6 | Harman sieve uses one a in sets A^q, almost-all q~x^theta and Type I/II inputs; integration ends at theta=.679. Neither moving N=P^K nor complementary range is justified by that deduction. Preprint not independently certified. |
| Nair–Tenenbaum, *Short sums of certain arithmetic functions*, [author PDF](https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf), Cor.7–10 | Cor.7 admits polynomial-size shifts subject to function-class hypotheses; Hooley Δ estimate in Cor.8 restricts |a|<=x and Cor.9 is an all-modulus bound with subpolynomial loss, not a prime-modulus quantitative Ω coefficient. |

We test a tempting repair: reducing N separately modulo each q and then summing fixed-representative bounds.

## 1. Small representatives cover negligible possible mass

For q prime in [P^u,P^v], 1/2<u<v<1, and A<N/2, each fixed integer |a|<=A is congruent to N mod at most floor(log(N+A)/(u log P)) such q. Their product divides the nonzero N-a. Each congruence has at most P/(2q)+1 odd labels. With L=log P the total weighted incidence over q admitting any such representative is at most

    vL (2 floor(A)+1) floor(log(N+A)/(uL)) [P/(2 P^u)+1].

For A=P^(u-c), fixed 0<c<u, this is O(P^(1-c)L)=o(P), uniformly in K on a compact band. More generally every |a|<=P^B with B fixed and a!=N covers only O_B(1) q. Covering all the q with such representatives takes ≫P^v/L distinct representatives; summing P/L^A errors is not a polylogarithmic loss.

## 2. Stable transversal perturbation theorem

Fix K in [5/3,42/25], u=3/5,v=9/10. Let Q be primes P^u<q<=P^v, m=pi(P)-1, m0=m-1, lambda=(K-1/2)/(v-u) in [35/9,59/15], and b_q=floor(lambda m0/(q-1)) for q∤N.

There is a nonnegative integer array C_q(a) with

    C_q(0)=1, sum_a C_q(a)=m,
    C_q(a)<=#{odd integers 3<=j<=P:j≡a mod q},
    C_q(N mod q)=b_q for q∤N,   C_q=c_q if q|N,
    |C_q(a)-c_q(a)|<=1 for a != N mod q.                     (1)

Proof. Start from the true array. Every odd-class capacity lies between P/(2q)-2 and P/(2q)+2. Since m~P/L, q=o(P), and lambda bounded, b_q fits this capacity uniformly for large P. The zero class contains exactly label q. If q∤N, set target cell a*=N mod q to b_q and write D=b_q-c_q(a*); |D|=O(P/q). When D>0 deduct one each from D distinct nonzero nontarget positive cells; there are at least (m-1-c_q(a*))/(P/(2q)+2) ≫q/L cells, exceeding D since q²/(PL)→∞. When D<0 add one each to |D| distinct nonzero nontarget cells with spare capacity. Their total spare capacity is at least the number of odd integers in [3,P] minus O(P/q)-m, hence ≫P; each cell has ≤P/(2q)+2 slots, so there are ≫q spare cells, exceeding |D|. This proves (1).

For EVERY fixed B>0, uniformly for |a|<=P^B with a!=N,

    sum_(q in Q) log q |C_q(a mod q)-c_q(a mod q)|
          <<_B P^v L + P^(1-u)L = O_B(P^.9 L).              (2)

Ordinary cells cost ≤one per q; target exceptions q|(N-a) number O_B(1), each changing by O(P/q). The same bound holds on arbitrary subsets and with additional weights of modulus <=1; divisor-bounded weights cost P^o(1). Thus even an absolute fixed-residue distribution theorem with arbitrary log-power saving on Q cannot distinguish perturbed from true array at that accuracy unless it includes exact a=N.

Yet by PNT and logarithmic Mertens,

    sum_(q in Q) log q C_q(N mod q)
      =lambda m0 sum_(q in Q,q∤N) log q/(q-1)+O(P^v L+L)
      =lambda(v-u)P+o(P)=(K-1/2)P+o(P).                    (3)

The threshold is saturated on just this .3-wide exponent band. This does NOT contradict Ω, since C need not arise from a single common prime-labelled set. It is a concrete obstruction to a deduction relying ONLY on fixed-a aggregates at that accuracy, exact margins, odd capacities and the total mass cap. A theorem allowing exact a=N is unaffected.

## 3. Additional consistency with abstract row-product bounds

Let beta=41/50=.82, E=sum b_q and F the sum restricted to q<=P^beta (omit q|N). Reciprocal-prime Mertens gives uniformly

    E/m=lambda log(v/u)+o(1), F/m=lambda log(beta/u)+o(1),
    1.57<E/m<1.60 eventually,
    F/m-2(E/m-1) >= 2-(59/15)log(135/82)+o(1) > .039+o(1).

Exact certificate for the leading gap: the odd alternating Taylor truncation with 25 terms for log(1+53/82) is an upper bound less than .498556, so the displayed positive gap follows (its direct 25-term rational lower bound is .0390138...). Let k=E-m. Select 2k low marks from F as a multiset with multiplicities b_q, sort, pair i with i+k. Each b_q=O(m/P^u)=o(m)<k, so equal q cannot occur in a pair. Assign pairs to k distinct abstract rows and remaining E-2k=m-k marks singly to the other rows. Products per paired row ≤P^(2beta)=P^1.64<N-P eventually uniformly. Abstract residual log exponent K minus mark exponent sum per row is nonnegative; its mean is 1/2+o(1) by (3) and mL~P. Thus the marginal perturbation is not refuted even by this abstract row-product and total log budget. Actual small-factor labels, their conditional moments, and shared congruences N-ell are NOT certified.

## 4. Numerical checks

Companion script checks exact odd capacity, margin, nontarget changes ≤1 on actual prime arrays and target collision counts. Synthetic arrays tested abstract packing. P=r³,N=r⁵ for even r gives K=5/3 exact; band tests use integer powers.

| P | Q prime moduli | actual arrays tested | synthetic weighted mass/P | packing |
|---:|---:|---:|---:|---|
|27000|1112|1112|1.125427|passed|
|125000|3883|24|1.129128|passed|
|1000000|21583|24|1.139096|passed|
|4096000|69668|24|1.144789|passed|

Finite results are not CRT realizations or asymptotic proofs. Lean/lake unavailable.

## First unsupported estimate / quantitative obstruction

The pointwise moving-residue mass can change to (K-1/2)P on a .3-wide band while every fixed-a log-weighted aggregate with a!=N changes by only O(P^.9 L), below all log-power errors. The required extra constraint is coupling across moduli at the same actual N through genuine shared prime labels/marked cofactors, or an analytic theorem uniform for a=N. No gain certified on unresolved V_(16,rest)^+, no Ω or Goldbach closure; no paid call/rerun/workflow/main modification.

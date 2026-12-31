# Mur II — strict critical-mass exclusion for ALL harmonic-capped selected shape laws

- **Author/lane:** ChatGPT independent common-row deficits / harmonic probability, PI Idriss Olivier Bado. Date 2026-12-31 UTC.
- **Task:** issue #1 / PR #121. Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; preceding this cycle 6da5c0490af4a9b3e443635603d68a967e76445d (unrestricted Janossy projection with coarse box BT). Exact new verifier commit c24e6668e3f37f3316b85169e20052a0ef091a15.
- **Status:** proved exact conditional continuum exclusion of the critical selected mass for arbitrary measurable selected shape bias. Not a proof of arithmetic full-shape domination, Mur II, Lemma Ω, or Goldbach.
- **Hypotheses:** common low partition total ≤K=5/3, h=.5. Full row factorial measure is reciprocal product on strict simplex s<h and dominated by 2/(1-s) times reciprocal product on strict s<1. Selected S supported W in [a,b]=[379/1500,223/600], dominated as a measure by H(w)dw PD(w), H(w)=2/(h-w). No assumption on W marginal; neither E W=h nor W=K on C needed in this stronger proof.

## Statement

    Pr(S) ≤ .8602012626373282... < .86021 < 1000/1161.
    Pr(C) > .13979 > 161/1161.

The strict gap to critical S mass is >.00112. This is an exclusion of the entire unrestricted capped shape class, not only densities depending on one large mark. To stress the distinction: the needed arithmetic full-shape harmonic cap does not follow by subtracting individually upper-bounded factorial measures. It suffices to establish jointly the 660 reference Janossy count-W upper bounds used here (44 possible patterns, 15 bands); strict BV and BT alone provide the common-row inequalities, not these upper bounds.

## New estimates

Retain ten bins and exact finite count inversion from 6da5c049. For an ordered tuple box B_k with lower and upper sum s_min,s_max, set
    L_k = integral_(B_k ∩ {s<h}) prod dx_i/x_i.
If box straddles h then the common E F_k ≥ L_k, by counting only tuples in the strict BV simplex. For s_max<1 use the upper bound
    E F_k ≤ U_k = integral_(B_k) psi(s) prod dx_i/x_i,
    psi(s)=1 for s<h; 2/(1-s) for h≤s<1.
This is stronger than the coarse endpoint BT bound; follows by partitioning inside strict BV and BT regions. The separating hyperplane uses both new families, with nonnegative multipliers on U_k and on −L_k (the inequality is −E F_k≤−L_k); BV equality multipliers arbitrary. Boundaries at s=h carry no mass by BT absolute domination on the strict s<1 simplex. This bypasses any distribution assertion beyond P^(1/2) except standard BT upper bounds with fixed strict margin. 

The candidate was found with numerical LP using approximate cell integrals. Its **exact proof** uses 83 rational terms at scale 10^16: 21 BV, 9 partialBV, 53 refined BT (two spurious negative numerical multipliers clipped to zero). There is no mass constant and no W coefficient. Write polynomial P(N) with the signed coefficients as in companion, including MINUS the nonnegative partial BV multipliers. Enumerate every integer count pattern with lower sum≤K, 34055 in total, giving eta=max(0,−min P)=3.826666e−10. Thus P(N)+eta≥0 every row. For any selected cell n,J set d=(1−P(n)−eta)_+. Integrate the pointwise inequality as in preceding note:
    Pr(S) ≤ E P + eta + sum_(n,J) d C_(n,J).

## Exact arithmetic audit

The standalone code embeds all coefficients and checks their signs. Atanh logs, integer convolution and exact count probabilities are enclosed exactly as in 6da5c049. New refined BT integration uses each product-cell tuple's upper endpoint sum; psi is nondecreasing, including jump at h. The product-cell approximation lower weights have total l1 deficit bounded by convolution errors; multiply that error by the maximum 2/(1−s_max). Round psi upward at 10^9 and sum using Python arbitrary integers. Partial BV lower integrals retain only cells whose upper sum<h, so the sign on −L_k is correct and outward. All 83 coefficients, even tiny nonzero multipliers, retained at 10^16, after sign clipping; no solver accepted as proof. For the selected cap use all W subcells exactly as previous certificate. Reproducible output:
    uniform correction eta 3.826666e−10
    E P upper 0.6220037037255497
    loss upper 0.2381975585291118
    verified S mass upper 0.8602012626373282
Exact assertion upper < 1000/1161 passed. The stated .86021 is outward, as is complementary >.13979. No finite arithmetic test is represented as proof of all integer N. Lean/lake absent.

## Source audit and first lock

Bharadwaj–Rodgers arXiv:2402.11884v4 Lemma 8 Eqs.(6)–(7) and §2 (primary https://arxiv.org/html/2402.11884v4): exact PD factorial formula, not uniform moving-sequence theorem. Montgomery–Vaughan *The large sieve*, Thm2 (1.10), https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf: for fixed tuple strict s_max<1 use BT on ell≤P, reduced residue N mod d, d product distinct, then reciprocal Mertens; strict BV gives equality on s<h. Refine fixed boxes before asymptotic limits. The primary Hughes Theorem 12 arXiv:2612.15815v1 fixes nonzero nu; no uniform transfer supplied. 
**First remaining lock is sharply isolated:** establish the simultaneous arithmetic count-event caps or a weighted upper bound on sum d C; the certificate allows an additional absolute mass error up to .00112 in that weighted sum. This is not a guarantee that the actual arithmetic measure obeys the hypothesis. Also need passage from exact critical profile to a uniform margin on the true deficit functional and effectiveness. No paid API/rerun/main/workflow changes.

# Mur II. A forced middle interval on deficient rows near five thirds

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a via [#102 at 449217f](https://github.com/paulbado/Goldbachproof/tree/449217fd3172c7427d85b2f08feaa0320363f4ef)
- **Task ID:** issue #1, joint deficits at the critical height
- **Status:** proposed necessary conditions with an exceptional set. No exclusion of an individual height.
- **Assumptions:** elementary divisor bound, PNT, Poisson summation, Weil bound as stated after [Demirci Akarsu and Marklof (3.18)](https://arxiv.org/pdf/1207.1607#page=9), and the elementary sieve and sampling arguments cited next.
- **Dependencies:** [common modulus §§1–3](chatgpt-2026-12-26-common-modulus.md) only through the completion estimate, [#97 §§1,6](https://github.com/paulbado/Goldbachproof/blob/5874b527c45356df41460a279662ce5d6a94f5c9/research/proposals/chatgpt-2026-12-23-mean-spacing.md) for the low mean, Selberg square, powers and switched endpoint, [#77 §1 (1)](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md). No periodic VMVT, path estimates or API result.

## Statement

For real p let I consist of odd prime labels l<=p. A row N-l is deficient if each prime power dividing it divides at least one other row in this family. For b=.90 or .95 define

    M_b(p,N) = (1/p) sum_(l deficient) sum_(p^.624<q<=p^b, q prime, q|N-l) log q.

For even N<=X, outside a single set of O(X^.15) heights the following holds **simultaneously** for every real p with p^(5/3)<=N<=p^(7/4). If fewer than .001 p/log p labels l<=.9998p have a prime divisor above 1.0002p in N-l, then

    M_.90(p,N) > .316,                 M_.95(p,N) > .662.                (1)

At a single sufficiently large fixed p the excluded set has size O(p^.25) and the thresholds in (1) can be increased to .318 and .664. A restricted-support family has zero such witnesses. The reference length .95-.624=.326 uses a unit log density. No independence or expected-value hypothesis enters (1).

## Proof or derivation

### 1. A complementary log budget at a fixed anchor P

Take real P large and even N in [.99 P^(5/3),P^(7/4)]. Split at P^1.70 and set B=1.70 or 1.75 for the upper height exponent. Let C_b(P,N) be the sum of log q over all labels l<=P and prime powers q^j dividing N-l with q<=P^.624 or P^b<q<=P, divided by P. For each b and each part select any ceil(P^.25) distinct heights. The normalized mean contribution through .624 is <=.624+o(1) by #97 since 2(.624)<1+.25. All higher powers together contribute o(1) uniformly by #97 §1, using sqrt(N)<=P^.875.

On q dyads Q=P^t above P^b let u=1-t and take

    z=min(.249+u,.259+.4u)      for B=1.70,
    z=.249+.4u                  for B=1.75.

Truncate at t<=1-tau, with any sufficiently small fixed tau>0. In #102 (3) the diagonal costs at most P² times P^(.249-.25) up to suppressed losses because H<=P^(z-u). In (4) the near-product condition holds since UQ<=P^1.249 and the half heights exceed .49 P^(5/3). Also Q/U grows by a fixed power, so completion has just the required zero term there.

For the remaining products w0<=B-1+v+2xi<3t/2 as v<=z<=.299 and t>=.90. Thus **only the first bullet** of #102 §3 is used. The extra restriction v<t/4 for shifts is unnecessary. The saving after paying 2(v-u) is at least

    t-(B-1+v)/2-2(v-u)-xi = (3-B+2u-5v)/2-xi >= .0025-xi.

Choose xi sufficiently small in terms of tau. This justifies integration of 2/z as in #97. The terminal strip costs O(tau)+o(1) uniformly by #77, since 2-B>=.25. Let tau and the enlargement of the smooth majorant tend to zero after taking the large-P limit.

For s=1-b and d=1/60 the resulting high budgets are

    C1(s)=2 log((.249+d)/.249)+5 log((.259+.4s)/(.259+.4d)),
    C2(s)=5 log((.249+.4s)/.249).

These are the integrals split at the crossing d for B=1.70, and unsplit for B=1.75. The companion verifies the following upper bounds by the positive log series with a geometric tail.

| b | B=1.70 | B=1.75 |
|---|---|---|
| .90 | .72059 | .74488 |
| .95 | .37443 | .38630 |

Consequently outside O(P^.25) heights, C_b(P,N) is below .624 plus the corresponding table entry simultaneously for both b. Indeed a set of ceil(P^.25) violators for one entry contradicts the strict mean bound. This argument selects on the **combined** cost.

### 2. From all labels to deficient rows

Write L=log p. If the buffered condition holds, at most (.0014+o(1))p/L labels give any prime factor above p. Indeed the extra labels cost (.0002+o(1))p/L, and each prime q in (p,1.0002p] divides at most one row, also costing (.0002+o(1))p/L by PNT.

Among rows with no factor above p, only o(p/L) can have a private power. For any fixed small tau, at most pi(p^(1-tau)) rows have such a power with base below or equal to p^(1-tau). Each such prime base can have only one unique maximum valuation. For larger bases up to p the switched bound of #77 gives O(tau)+o(1) in normalized log mass, so their rows number at most (O(tau)+o(1))p/L. Let tau tend to zero. This deletion uses the original p family throughout.

Each retained row costs log(N-l)=(log_p N)L+o(1). Their normalized total is at least .998 log_p N for sufficiently large p. At P=p remove C_b and the o(1) from repeated middle powers. Subtracting the two columns from .998 times 5/3 or 1.70, respectively, after also subtracting .624, gives lower bounds above .318 and .664. All bounds count distinct middle primes per row.

### 3. A cutoff chosen after seeing N

Take P the first power of 1.0002 at least 1.0002p. Then p<=P<1.00041p and .99 P^(5/3)<=N<=P^(7/4). Use the upper budget on **all** anchor labels from §1, before any deletion. The normalized cost for the p family is bounded by P/p times this budget plus the omitted strip p^b<q<=P^b and o(1) for powers. Low bases are included by monotonicity. The omitted strip costs at most

    (log(P/p)) b + o(1) < .00041+o(1)

by summing (1+p/q) log q over those primes, using PNT and partial summation on a fixed relative interval (or enlarging to the fixed ratio 1.00041^b). If the second column applies then log_p N>=1.70. The transfer loss is at most .00041 plus .00041 times the full budget, less than .001. This proves (1) with room. The sum of P^.25 over the geometric anchors through 1.001 X^.6 is O(X^.15). Bounded p allow bounded N.

## First unsupported estimate / gaps

A possible isolated bad height may belong to the excluded set. Outside it the next target is an upper bound of .662 for M_.95 or .316 for M_.90 under the same witness condition. The first target still requires controlling two middle primes in the same row. Even obtaining it off the exceptional set would leave that set to treat separately.

## Quantitative gain (or quantified obstruction)

For the adaptive event, all failures lacking the forced concentration number O(X^.15), compared with O(X^.3594) for all proposed failures in #97. This is a refinement for a subset. The forced .662 exceeds twice the unit-density integral .326. The result leaves the total exceptional exponent unchanged.

## Next action

Test whether the mass in this shorter interval can be capped by retaining both middle primes in the same incidence estimate. The companion checks the constants and the uniqueness of a private maximum against direct valuation counts in eight small ranges.

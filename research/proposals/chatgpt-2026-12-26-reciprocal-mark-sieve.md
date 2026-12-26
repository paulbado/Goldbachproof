# Mur II: a genuine gain beyond the unchanged-level Buchstab subtraction by reciprocal-prime moments

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Lemma Ω / actual composite labels and large residues
- **Status:** proposed unconditional marked remainder theorem and strictly improved lower-sieve main coefficient on a specified strip, for independent review. No closure of Mur II.
- **Assumptions:** PNT and Mertens; elementary finite Fourier orthogonality, Hölder and the fixed-k divisor bound; classical dimension-one lower linear sieve (e.g. Ford, [Linear sieve, §VII](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf), the lower-sieve theorem with f(s)=2 exp(gamma) log(s−1)/s for 2≤s≤4, also stated in [Tao, linear sieve notes](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)). The reciprocal moment method is related to Munsch–Shparlinski, [Smooth square-free numbers in arithmetic progressions, arXiv:1710.04705, Lemma 3.11](https://arxiv.org/abs/1710.04705); the precise weighted divisor-remainder estimate here is derived from scratch. No FA/F analytic input for the new lower bound.
- **Dependencies:** [#115](https://github.com/paulbado/Goldbachproof/pull/115), head 752cd1bf62bd8a0dcc635b82fcd62b98d9828ad6, especially §4 (exact cancellation at unchanged Buchstab level); [#118](https://github.com/paulbado/Goldbachproof/pull/118) for the remaining genuine composite-character deficit. This proposal treats all rough composite labels, not prime factors of N−ell on prime rows.

## Statement

Let P→infinity through primes, L=log P, and N even, P^(5/3)≤N≤P^1.667. Use the #115 profile lambda(t) and u(t)=2lambda(t)/7. On full dyads (Q,2Q], define t=log Q/L. Consider the patch

    T=[.5001,.53],      V=[.15,.165].

For Y=P^v, v in V, take any fixed multiplicative box I=(Y,(1+eta)Y], with 0<eta≤.01. Let H=floor(P/((1+eta)Y)), D=floor(P^delta), where

    delta(t,v) = (6−7t−3v)/5 − .003.                            (1)

If q∈(Q,2Q] is prime, q∤N, and d odd, define

    A(q,d) = # {(p,m): p prime in I, m odd, 1≤m≤H,
                       d|m, pm≡N mod q},
    R(q,d) = A(q,d) − #I_primes H/(2dq).

Then for every fixed positive integer k, uniformly over t,v, and over N,

    sum_(q∈(Q,2Q] prime, q∤N) log q
          sum_(d≤D, d odd) tau_k(d) |R(q,d)|
       ≤ P^(.9975+o(1)).                                       (2)

The first moment does not replace actual q|N−pm by an incidence-table model. The absolute values are *inside* the d and q sums. In particular the full cofactor level delta on this patch improves on the nominal cofactor level lambda(t)−v by at least .01314 in the exponent.

Write C_patch(N) for the actual log-q-weighted count of composite odd ell≤P with q|N−ell, q in full dyads of T, and **least prime factor** between P^.15 and P^.165. Each label counted in this definition is rough at the original cutoff P^u(t). The new bound is

    liminf_(P→∞) inf_(N in band, N even) C_patch(N)/P
       ≥ G1 := integral_T integral_V g(delta(t,v)/v) dv dt / v²,

where g(s)=2 log(s−1)/s (equivalently exp(−gamma)f(s)). Here and below the notation means integration of g(...)/v² over the rectangle. In contrast the optimistic unchanged-level first Buchstab step of #115 §4 gives the patch main coefficient

    G0 := integral_T integral_V g(lambda(t)/v−1) / v² dv dt.

We certify

    G1−G0 > .00032,       G1 > .0021.                           (3)

This is a strict improvement of the *available lower-sieve main bound*, not a lower bound on a difference between two actual counts. If the ordinary unchanged-level marked lower estimates outside the patch are granted, the patch can replace their contribution and improve the identical upper-prime budget by >.00032 P. That outside-patch analytic input is not proved here. In particular we do not claim the 1.94 P two/three-prime-label correction of #115.

## Proof or derivation

### 1. Uniform third reciprocal energy across genuine prime moduli

For q prime in the dyad let J(q) count ordered sextuples p_i prime in I with

    inv_q(p1)+inv_q(p2)+inv_q(p3)
       = inv_q(p4)+inv_q(p5)+inv_q(p6) mod q.

All p<q, and p>3. The corresponding rational equality holds only when the two multisets agree: multiply by the product of the distinct primes, then reduce modulo any prime p occurring. The difference of multiplicities is an integer in [−3,3]; since p>3 it must be zero. Thus rational diagonal sextuples number O(Y³), independently of q. For each other tuple, clearing denominators gives a nonzero integer of absolute size at most 6((1+eta)Y)^6. It has O(1) distinct prime divisors >Q, uniformly in the stated exponent ranges, by taking logarithms. Counting all such tuples trivially gives

    sum_(q∈dyad prime) J(q) << Q Y³ + Y⁶.                      (4)

This does not assume distribution of inverse primes in individual moduli.

For each q let b_d be ANY complex coefficients on odd d≤D with |b_d|≤tau_k(d). They may depend on q and on an arbitrary nonzero a mod q. Since D<q, the inverses of d are distinct. By Hölder, the uniform bound tau_k(d)=P^o(1), and complete additive orthogonality,

    | sum_d b_d sum_(p in I prime) e_q(a inv_q(d) inv_q(p)) |
      ≤ P^o(1) D^(5/6) (q J(q))^(1/6).                        (5)

Indeed expand the sixth absolute moment over ALL residues x mod q of the prime reciprocal sum sum_p e_q(x inv_q(p)), which is exactly q J(q); the terms x=a inv_q(d) are a subset. No condition on b other than its modulus is needed. In particular the bound is simultaneous in a and all such b.

### 2. Absorb the divisor index into the completed sum — without a factor D outside the moment

Write m=d(2j+1) with 0≤j<M_d, M_d=#odd positive integers≤H/d. Then j≡ (N inv_q(dp)−1)/2 mod q. The finite Fourier expansion of the interval 0≤j<M_d, counted with multiplicity modulo q, has constant M_d/q, and normalized nonzero coefficients

    c_(q,d,h) = q^(-1) sum_(0≤j<M_d) e_q(−hj),
    |c_(q,d,h)| ≤ 1/(2 min(h,q−h)), 1≤h<q.

The latter is the geometric sum bound and also holds for M_d>q after complete cycles. Choose signs sigma_(q,d)∈{−1,1} so that sigma times R(q,d) is nonnegative. The rounding error in the constant term is ≤#I_primes/(2q) per d. For each h≠0 the remaining sum over p,d is of the form (5), with a=h N inv_q(2)≠0 and coefficient b_d proportional to tau_k(d) sigma_(q,d)c_(q,d,h), after pulling out the common e_q(−h inv_q(2)). The d-dependent c may simply be absorbed into b_d: (5) applies even to coefficients depending on h and q. Summing over h costs O(log q), not D. This also proves the absolute d-remainder claim rather than merely bounded-coefficient signed cancellation.

Now sum (5) over q by Hölder, using (4) and q≤2Q; with the log weights and the rounded constant term this yields

    sum_q log q sum_d tau_k(d)|R(q,d)|
       << P^o(1) [Q D^(5/6) (QY³+Y⁶)^(1/6)+ YD].

Since 3v≤.495<.5001≤t, the first exponent is

    t + 5delta/6 + t/6 + v/2 = 1−.0025.

The second exponent v+delta≤.563, and delta<.407<t. All prime energy constants and divisor exponents are uniform. This proves (2). If q|N, it is simply omitted; there are O(1) such q on the retained patch since log N≤1.667L and t>.5. Their missing weight sum log(q)/q is O(L/Q).

### 3. Lower-sieve the true cofactor

For each box, form the positive sequence on odd m≤H by summing log q over p≥Y in the box and primes q in the dyad coprime to N with q|N−pm. In the odd-prime divisor sieve the main factor is 1/d and the sequence mass parameter is X=H #I_primes w_Q/2, where w_Q=sum_(q∤N) log q/q. Equation (2) verifies the full weighted absolute remainder at level D. The ordinary dimension-one lower sieve at z=(1+eta)Y has s=log D/log z=delta/v+o(1). Here 2.15<s<2.72 for large P, uniformly, so its positive lower main is

    (1+o(1)) H #I_primes w_Q g(delta/v)/(v L),

using product_(2<p≤z)(1−1/p)~2 exp(−gamma)/log z. More precisely the error is o(X/log z)+O(P^(.9975+o(1))); this remains negligible when summed over O(L²) boxes and dyads. The lower sieve counts m with all prime factors >z. Exclude m=1: its total cost over the patch is O(P^.165 L), since each such label p has at most three distinct q>P^.5001 dividing N−p. For every remaining product ell=pm, p is its unique least prime factor. Hence no duplication across the disjoint boxes in p, and each true composite ell≤P is counted with its correct q weight, once per q.

Partition (P^.15,P^.165] into full consecutive boxes of ratio 1+eta, discarding only a final partial box; also omit partial dyads in t. The floors in H and D have negligible relative effects. H #I_primes ≥ (P/(1+eta)) sum_(p in box) 1/p − #I_primes. Mertens by partial summation (or PNT and fixed mesh in v) converts the sum of the main terms to at least

    (P/(1+eta)) integral_T integral_V g(delta/v)/v² dv dt + o(P).

Indeed w_Q=log 2+o(1) uniformly; the t mesh has size log 2/L and the prime reciprocal measure is dv/v. Removal of q|N costs o(P) by the estimate in §2. All errors are uniform in N; o(P) may depend on fixed eta. Taking eta→0 AFTER the uniform liminf proves the asserted lower bound. No switch from generic to pointwise heights occurs. The definition of C_patch permits all rough composite labels, including those with four or more factors; the proof supplies no separate count of labels with exactly two/three factors.

### 4. Certified strict gain relative to the unchanged-level cancellation

On T the first branch of lambda is active. On V, v≥.15>u(t). Across the rectangle the two s parameters lie in [2.04,2.72], and

    delta−(lambda−v) = (6−7t+2v)/5 − .003 − lambda(t)
                      ≥ .013142857... > .01314.

As g'(s)=2[s/(s−1)−log(s−1)]/s², for 2.04≤s≤2.72 we have g'(s)>.25: use s/(s−1)≥2.72/1.72, log(1.72)<.55 (exp(.55)>1.72 by its first four Taylor terms), and s²≤2.72². Thus pointwise g(s1)−g(s0)>.25*.01314/.165. Integration over the rectangle, dividing by at most .165², proves

    G1−G0 > (.53−.5001)(.165−.15)*.25*.01314/.165³
           > .00032.

Also s1≥.356/.165>2.1575; g(s1)>.13 follows from monotonicity and log(1+x)≥x−x²/2 at x=.1575. Hence G1 > area*.13/.165² > .0021. All these scalar bounds are certified by exact fractions in the accompanying test. Ordinary unchanged-level Buchstab cancellation in #115 §4 used *exactly* the lower main term g(lambda/v−1) from each least-prime strip. If its lower remainder inputs are granted elsewhere, replacement on our patch gives the claimed strict budget gain. Products with least factors outside V are disjoint from this count, so no over-subtraction occurs. This is a new independent marked distribution estimate, not repetition of the unchanged-level argument.

## First unsupported estimate / gaps

The gap to the 1.94 P correction in #115 is not closed. The new lower bound counts all rough composites in a narrow least-factor strip; in particular m may itself have ≥3 prime factors. It does not supply a lower bound on exactly Omega(ell)=2 or 3. The optional comparison to a global Buchstab bound assumes the remaining marked estimates, which are not inferred from the unmarked FA/F output. The new remainder (2) applies only on the displayed t,v patch; o(1) constants are not effective numerical thresholds in P. No Lean/Lake executable available. Numerical checks concern the exponent inequalities and exact finite identities, not an asymptotic proof. No paid API call, no rerun; main unchanged.

## Quantitative gain (or quantified obstruction)

Unconditional mean-over-moduli absolute cofactor remainder at a total marked level v+delta exceeding lambda by >.01314 throughout the patch, with power saving .0025. It gives a uniform actual lower count of >.0021 P on this composite patch (asymptotically, with strict slack) and an improvement of >.00032 P over its optimistic unchanged-level lower-sieve main. This is small relative to the required overall saving; no Goldbach closure is implied.

## Next action

Optimize the reciprocal-moment bound for more t and v, with independent marked sieve information for the other strips. To reach the specific #115 target, need either genuine prime or two-prime cofactor estimates, or a sufficiently large disjoint ALL-rough-composite subtraction. In particular a lower sieve at the new level alone cannot require cofactor Omega≤2; do not replace the patch bound by a purported two/three-prime-label result.

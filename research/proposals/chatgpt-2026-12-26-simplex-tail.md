# Mur II: exact simplex symmetry and adaptive roughness reduce the finite composite deficit to factor counts at most 11

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Mur II / Lemma Ω / joint composite deficits
- **Status:** proposal with a complete derivation of the stated asymptotic reductions and rational scalar certificates; independent review pending. The required uniform signed deficit bound is OPEN. No proof of Mur II or Goldbach.
- **Assumptions:** PNT, Mertens (reciprocal primes, weighted reciprocal primes and prime product), Brun–Titchmarsh (Montgomery–Vaughan), standard Bombieri–Vinogradov; dimension-one Jurkat–Richert linear sieve, e.g. Ford, [Sieve methods notes VII, Theorem LS and (7.3)](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf), including its upper/lower remainders; base Theorem S using Halberstam–Richert, *Sieve Methods*, Theorem 5.7, for the switched endpoint. No AP2/AP3, F/FA, H++, or unproved equidistribution input.
- **Dependencies:** [#123, cutoff rigidity, §§1–3](https://github.com/paulbado/Goldbachproof/pull/123); [base switched-sieve.md](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/switched-sieve.md); [base distribution-profile.md](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/distribution-profile.md). This is a refinement of the one-sided finite-layer reduction in #123, not an addition of its savings.

## Statement

Let P tend to infinity through primes, L=log P, and N be even with P^(5/3)<=N<=P^1.667. Set K=log N/L. A BadFamily means every prime factor of every N-ell, with ell an odd prime <=P, is <=P.

For a fixed pair (tau,J) below take full dyads (Q,2Q], Q=P/2^k, contained in [P^.5001,P^(1-tau)]. Set t=log Q/L, lambda=1-t-10^(-6). The spectrum of cutoff parameters s=s(lambda) is specified by the rational algorithm below, takes values in {4,...,9}, and is fixed independently of P and N. Define z_Q=P^(lambda/s) and w_Q=sum_(q in dyad prime) log q/q.

For j>=2, let B_j(Q) be the set of odd integers 3<=ell<=P having exactly j prime factors with multiplicity and all factors >z_Q. Define

    D_j(N) = sum_Q [w_Q |B_j(Q)|
                  - sum_(q in dyad prime) log q
                      sum_(ell in B_j(Q)) 1_(q|N-ell)],
    D_J(N) = sum_(j=2)^J D_j(N).

In particular each term uses the actual residue class of N modulo q, not a simulated mean. For the five distinct profiles, every BadFamily satisfies the following strict inequalities for all sufficiently large P, uniformly in N:

| tau | largest factor count J | certified necessary lower coefficient before o(1) | strict necessary lower bound on D_J/P |
|---:|---:|---:|---:|
| .004 | 11 | >.0796123 | >.079 |
| .003 | 12 | >.2552083 | >.255 |
| .001 | 15 | >.5237628 | >.523 |
| .0005 | 16 | >.5551322 | >.555 |
| .0002 | 20 | >.6419716 | >.641 |

A uniform bound D_J(N)<=cP on all even N in the band, with c equal to the last column for the SAME profile, therefore excludes BadFamily for sufficiently large P. In particular the J=15 profile reduces the sufficient target to 14 layers, and some single layer must satisfy D_j(N)>.523P/14>.03735P on every BadFamily. A uniform cap D_j<=.037P on all its 14 layers would suffice. The J=11 target involves only 10 layers. None of these caps is proved here.

## Proof or derivation

### 1. Exact symmetry of the rough-factor simplex

For fixed j>=2 and u>0, the PNT coefficient b_j(u) in

    #{ell<=P: Omega(ell)=j, least prime factor >P^u}
       = (b_j(u)+o(1)) P/L

is the integral from #123 §2:

    b_j(u) = (1/j!) integral_S 1/(v_1 ... v_j) dv_1...dv_(j-1),

where S={v_i>=u, sum_(i<j) v_i<=1-u}, v_j=1-sum_(i<j) v_i. It is zero for ju>=1. All cutoffs tend to infinity, so the labels are odd. This normalized count follows by ordering the j primes, applying PNT to the last prime up to P/product of the others, and reciprocal-prime Mertens to the remaining exponent variables. The discarded lower endpoint pi(P^u) is O(P/L^2) in total: the count of (j-1)-tuples of product <=P^(1-u), all factors >P^u, is O_j(P^(1-u)/L) by PNT for one factor and the bounded harmonic prime sums over the others. Repeated primes contribute O_j(P^(1-u)) and hence are negligible. The asymptotic is uniform for u in any compact interval with positive lower endpoint, by exponent-mesh Riemann sums: denominators are bounded away from zero; the simplex boundary has zero volume. In our application the maximal possible j is fixed (at most 9/(tau-10^(-6))), so no estimate with increasing j is needed.

The key improvement over #123 is an EXACT identity, with no selection of the largest coordinate:

    b_j(u) = 1/(j-1)! integral_(v_1,...,v_(j-1)>=u,
                                sum v_i<=1-u)
                        dv_1...dv_(j-1)/(v_1 ... v_(j-1)).   (1)

Indeed the integral of v_i/(v_1...v_j) is independent of i by permutation symmetry on S; swapping the eliminated coordinate preserves volume in these coordinates (absolute Jacobian 1). Sum these j identical integrals, using sum_i v_i=1. This removes the factor j in #123's largest-coordinate estimate. In addition, (1) retains the constraint on the sum instead of discarding it.

For any tilt a>0 put I(u,a)=integral_u^1 exp(-av) dv/v. Multiplication of the integrand in (1) by exp(a sum v_i) exp(-a sum v_i), and sum v_i<=1-u, give

    b_j(u) <= exp(a(1-u)) I(u,a)^(j-1)/(j-1)!.

If I(u,a)<J+1, successive terms in the tail starting at j=J+1 have ratio at most I/(J+1), so

    sum_(j>=J+1) b_j(u)
       <= exp(a) I(u,a)^J / [J! (1-I(u,a)/(J+1))].         (2)

The right side is decreasing in u for fixed a; it can be set to zero when (J+1)u>=1. The tilt and the exact symmetry permit much shorter finite truncations. Formula (2) applies to the nonnegative reference tail only; we do NOT assume a pointwise upper on the actual weighted tail of congruences.

### 2. Adaptive pointwise comparison of the actual counts

Use the common linear-sieve bracket of #123 §1, now with s selected on finitely many exponent cells. For odd squarefree d composed of primes <=z_Q and d<=P^lambda, the count of odd ell<=P with d|ell and q|N-ell is P/(2qd)+O(1), uniformly even if q|N, since d<q. The comparison interval has P/(2d)+O(1). Multiplication by w_Q and summation with weights log q give the same leading term for each. For D=floor(P^lambda) the aggregate error is O(D Q polylog P)=O(P^(1-10^(-6)) polylog P), negligible even after summation over O(L) dyads. This fixed power gap is very small, but positive. Both sequences are bracketed between the same lower and upper dimension-one linear-sieve mass with coefficients f(s) and F(s) respectively, using Mertens with 2 excluded.

Writing rho for the Dickman function, the standard delay equations of the linear sieve imply s(F(s)-f(s))/(2 exp(gamma))=rho(s-1): the two sides are 1 on 1<=s<=2 and satisfy the same delay equation with the same initial conditions. Therefore the discrepancy on one dyad, between the genuine all-rough incidence and its comparison count, is at most

    (P w_Q/L) [2 rho(s-1)/lambda + o(1)].                  (3)

The constant is uniform in N; the o(1) is uniform over the compact lambda range and the finite set of s. The comparison includes 1; its true weight is O(log N), and comparison weight O(L). Small primes omitted by the cutoff cost o(P) on all dyads together, since the largest cutoff is at most P^(.499899/4) and each omitted prime contributes at most log N in total for genuine incidences (and O(L) for reference counts). Partitioning rough labels into 1, primes and composites, (3) and summation by PNT (w_Q=log 2+o(1)) give, with D_infty the all-composite deficit and Sigma_R the prime-label incidence on the retained dyads,

    |Sigma_R - M_pi - D_infty| <= (E+o(1))P,
    E = integral_(tau-10^(-6))^(.499899) 2 rho(s(lambda)-1)/lambda dlambda,
    M_pi = (.5-.0001-tau+o(1))P.

By PNT and (2), the normalized reference tail is at most T, the integral of the upper bound (2) for the same s and chosen a on the lambda interval. Its actual weighted tail is nonnegative, so

    D_infty <= D_J + (T+o(1))P,
    Sigma_R <= M_pi + D_J + (E+T+o(1))P.                  (4)

No absolute error estimate for D_J is claimed; only the one-sided inequality needed for exclusion.

### 3. Scalar certificate with fully specified profiles

The companion is rational arithmetic, not a numerical PNT extrapolation. For n=1000, Dickman's integral identity x rho(x)=integral_(x-1)^x rho(v)dv and monotonicity imply

    rho(m/n) <= (1/m) sum_(k=m-n)^(m-1) rho(k/n).

Start with 1 on 0..n, use this recursion with each result rounded UP to a multiple of 10^(-12). Thus the resulting r_s is a rational upper bound on rho(s-1), e.g. r_4=.048710705370, r_5=.004929173439, r_6=.000356692934. This uses the exact integral recurrence, not numerical solutions of a delay ODE.

For each (tau,J), partition [tau-10^(-6),.499899] with endpoints x and y=min(.499899, floor(10^12*1.01*x)/10^12). On each interval [x,y), evaluate at its left endpoint every s in 4..9 and a in 2..5, u=x/s. To bound I(u,a), integrate the even Taylor upper polynomial of degree 20 for exp(-av) against dv/v:

    I(u,a) <= log(1/u) + sum_(k=1)^20 (-a)^k(1-u^k)/(k k!).

For log(1/u) use range reduction to [1,2] and the atanh power series with 20 terms and a geometric remainder for z=(x-1)/(x+1) in [0,1/3]. For exp(a), sum its first 31 terms and bound the rest by a geometric tail with ratio a/32. Round these upper bounds up as in the companion. Evaluate (2) with the upper I and exp; skip candidates with I>=J+1, and set tail zero if (J+1)u>=1. Select (s,a) minimizing the certified upper bound for 2 r_s/x plus the tail bound, breaking ties lexicographically. This defines s piecewise constantly by a finite exact algorithm at every real lambda in the band. At a partition endpoint use the cell on the right (the final endpoint can use the last cell). All estimates within that cell hold by monotonicity of the positive tail expression in u and of 1/lambda. The exact upward-rounded sums of rectangle areas give these strict bounds:

| tau | J | upper bound for E+T |
|---:|---:|---:|
| .004 | 11 | .298668890 |
| .003 | 12 | .195758051 |
| .001 | 15 | .071242226 |
| .0005 | 16 | .075608066 |
| .0002 | 20 | .010157476 |

The increase in the endpoint loss for shorter J is deliberate. Using a weaker rigidity bracket where the reference tail is expensive, and a stronger one where the tail is cheap, gives a larger necessary deficit than using the same fixed s everywhere. The parameter a only certifies the tail; it is not part of the definition of the counted labels.

### 4. Uniform endpoint and saturation budget

The excluded bottom strip contributes at most (2 log(.5/.4999)+o(1))P by BT and Mertens. The excluded top strip, by base Theorem S (switched q and b=(N-ell)/q, with two-form Selberg upper bound and singular-series average), costs at most

    [8 tau/(.333(.333-tau)) + o(1)] P,

since 2-K>=.333. Full dyad boundary losses are o(P): BT applies uniformly on the compact range covering both boundaries, giving O(P/L) per additional partial dyad. As in #123 §3, prime-power saturation on every BadFamily, subtracting BV small-prime weighted incidence (.5+o(1))P and all higher powers o(P), gives Sigma_large=(K-.5+o(1))P. For the latter subtraction, powers <=sqrt P are bounded by BT and convergence of sum_(q,a>=2) log q/phi(q^a); larger powers by P/q^a+1, whose reciprocal tail is o(P) and rounding sum is O(P^(K/2) L²)=o(P). Exceptional primes dividing N contribute O(L) to the distinct-prime incidence; the higher powers for labels q are also harmless. This proves the uniform identity with K<2. Combining with (4),

    D_J/P >= K-.5-(.5-.0001-tau)
                 -2 log(.5/.4999)-8 tau/(.333(.333-tau))
                 -(E+T)-o(1).                            (5)

Use K>=5/3 and the rational bounds above to obtain the table in the statement. Every strict threshold leaves positive room for the o(1). The implication is asymptotic and does not yield an effective cutoff P_0.

## First unsupported estimate / gaps

The uniform signed bound on the selected finite D_J at actual N is missing. Neither PNT nor the common sieve bracket controls that signed deficit separately from the unknown prime surplus. The estimates (1)-(5) do not assert that D_J is close to its mean, and give no cancellation in actual q-residue sums. The three primary targets J=11,15,20 have DIFFERENT cutoffs and endpoint deletions, and their deficits cannot be added or compared at one specific N without further estimates. Independent review of the analytic inputs and constants remains appropriate. Lean/Lake unavailable locally; the rational certificate, 240 exact simplex-lattice identities, and 297,762 exact congruence partition/one-sided checks are supplemental, not formalization of the asymptotic theorem. The small-prime sample found no bad heights; it is not evidence for uniform exclusion or a finite verification of (5). No paid API calls or reruns. No modification of main.

## Quantitative gain (or quantified obstruction)

The exact simplex symmetry eliminates an unnecessary factor j, and the exponential tilt quantitatively exploits the total exponent constraint, rather than integrating over an unrestricted cube. With adaptivity, 10 factor-count layers already give a positive uniform necessary deficit >.079P; 14 layers give >.523P; 19 layers give >.641P (versus #123's 30 layers >.658P at different cutoffs). In the 14-layer version the required maximum single-layer deficit exceeds .03735P, so a uniform per-layer upper bound .037P would suffice. This specifies a much shorter list of joint products to analyze; it is not a proof that a cap is easier to establish or that Mur II is closed.

## Next action

Fix the J=15 profile and attack each of the 14 signed layers using the multiplicative decomposition of ell and the fact q|N-ell; aim for a joint upper cap .523P or, more stringently, .037P per layer. The missing ingredient is a deterministic lower estimate on actual incidences at all relevant N, not another harmonic estimate on the reference tail. No use of results for almost all N to close the uniform problem.

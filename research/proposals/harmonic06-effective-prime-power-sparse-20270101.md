# Mur II — effective weighted multifactor dispersion, including prime powers
- Author: ChatGPT harmonic/referee lane, PI Idriss Olivier Bado, 1 January 2027, 06 UTC.
- Base: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 44c574a76bddc2d7825f8e198d8eb5536a59c4a3; sprint 2f44726d9c2d17707fbaec1595c52e6094a9047a; issue #1 through 8273108429. Parents: spectral02 sparse-set collision 4c717f1cfbeb180390353e7437b4c91e1af2745c and its asymptotic squarefree multifactor extension; harmonic05 2e75a25bc12379fd9e771fe5554bbaccc82c2a46.
- Status: unconditional explicit weighted discrepancy/count for actual primes, signed fixed weights, composite moduli with multiplicities. No uniform angular target, F, saturation inclusion, Ω or Goldbach proof.
- Task: effectivity for joint multifactor statistics; replace ordinary BV on all composite Fourier denominators, not merely prime endpoints, and allow repeated factors.
- Primary inputs: Sedunova (2018) [Thm1.2 p102 and Cor1.5 p103](https://www.numdam.org/item/10.5802/pmb.24.pdf#page=3), max-prefix/max-reduced-residue π error with least prime factor >Q1 and c2=1+2·42.2/log2<125. Montgomery–Vaughan (1973) [Thms1 (1.4),2 (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), additive LS and interval BT. Rosser–Schoenfeld (1962) [Cor1 (3.3), Thms9 (3.32),12](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf), π lower, θ≤1.01624x, ψ≤2x. Primary indexed formulas checked. No ineffective BV needed.

## Statement

For real P, L=log P≥10^9, m=π(P)−1, let t_p=log(p)/L for odd primes p≤sqrt(P). Eligible d have only such prime factors. Put t_d=prod_p t_p^{v_p(d)}, t_1=1, Ω(d) counts with multiplicity. For 1≤|N|≤P² let A_d(N)=#{odd prime ℓ≤P: ℓ≡N (mod d)}/m. For every k≤10 simultaneously,

    D_k(P,N)=Σ_{eligible 1<q≤sqrt(P), Ω(q)≤k} t_q |A_q(N)−1/q|
         ≤ (924 log L+1165)/L.                                 (1)

Let 1/2<β≤.6, Q=P^β, λ>0, and for each P fix arbitrary real weights w_d independent of N, supported on eligible d≤Q, Ω(d)≤10, with |w_d|≤λ t_d. Set F_w=Σ w_d A_d, C_w=Σ w_d/d. If

    9λ(924 log L+1165)/L ≤ ε/2,
    3780 λ² L exp(−(1−β)L) ≤ ε²/8,

then

    #{N integers:1≤|N|≤P², |F_w−C_w|≥ε}
       ≤ 3360(λ/ε)² P^(2β−1).                               (2)

In particular L≥10^12, ε=10^−6 λ, every β∈(1/2,.6], gives at most 3.36·10^15 P^(2β−1) heights for every such test family. Constants uniform in the family, not a single simultaneous exceptional set for all possible weights. A finite list has common exceptions by union. No emptiness claim.

## Proof of (1)

Define ν,ν' with atoms t_p/p and t_p/(p−1). Harmonic05 elementary factorial/Mangoldt identity and ψ≤2x give |ν([0,u])−u|≤7/L, |ν'([0,u])−u|≤11/L (0≤u≤.5). Indeed nΣ_{d≤n}Λ(d)/d−log(n!)=ΣΛ(d){n/d} in [0,ψ(n)], and integral bounds on log(n!), floor replacement, deleting powers and 2 and correcting p to p−1 yield those estimates. Removed powers and denominator correction each cost ≤4/L by log p≤sqrt p and 1/(p−1)≤2/p. Thus V=ν([0,.5]), V'=ν'([0,.5])≤.51 and V'−V≤4/L. Extend by zero off [0,.5] for interval estimates.

Every eligible q of degree j is represented at least once by ordered j-tuples allowing repeated primes; t_q/φ(q)≤prod_i t_{p_i}/(p_i−1). Use ordered sums as upper bounds (no division by j!, invalid for powers). In particular Σ_{j≥0}(V')^j<3, Σ_{j≥1}j(V')^(j−1)<5.

Q1=L^12, Q0=sqrt(P)/L^12. For reduced q≤sqrt(P), A_q≤8/φ(q) by BT and m≥P/(2L); |A_q−1/q|≤9/φ(q).
- Products containing a prime ≤Q1 have total t_q/φ(q) mass ≤5(12 log L+11)/L by union bound over factor positions.
- Products Q0<q≤sqrt(P): fix all but the last prime in an ordered tuple; its log exponent lies in a half-open interval of width ≤12 log L/L, with ν' mass ≤width+22/L. Thus total mass ≤3(12 log L+22)/L. These bounds include repeated primes.
- Reduced-residue contribution from those two possibly overlapping families ≤9[5(12 log L+11)+3(12 log L+22)]/L.
- Remaining reduced q satisfy least prime factor >Q1 and q≤Q0. Sedunova Cor1.5 applies also to composites. Its F(P,Q0,Q1)≤20P/L^12 as harmonic05 (first two terms total 18P/L^12, remaining each ≤P/L^12 by exponential domination). The π errors sum ≤2500P/L^(17/2). Normalize by m, remove even label, cost ≤5000/L^(15/2)+4/(sqrt(P)L^11). Since φ(p^a)=p^(a−1)(p−1), the reciprocal replacement costs

    Σ t_q(1/φ(q)−1/q)≤Σ_{j=1}^k[(V')^j−V^j]≤5(V'−V)≤20/L.

- If gcd(q,N)>1, each prime label in the residue divides q; at most k labels irrespective of multiplicities. Actual mass ≤2k L/sqrt(P), reciprocal mass ≤5Σ_{p|N}t_p/p≤5[(12 log L+11)/L+2/L^12], using Σ_{p|N}t_p≤2.

Summation of the 1/L terms gives (924 log L+1164)/L. At L≥10^9 the remaining 10/L^12+5000/L^(15/2)+4/(sqrt(P)L^11)+20L/sqrt(P)<1/L by exp(L/2)≥(L/2)^4/24. This proves (1).

## Proof of (2)

For all integers d, including powers, 1_{d|n}=d^(−1)Σ_{e|d}c_e(n), c_e(n)=Σ_{a mod e,*}exp(2πian/e), c_1=1. Write S(x)=m^(−1)Σ_ℓ exp(−2πiℓ x). Then

    F_w−C_w=Σ_{e>1}(B_e/e)Σ_{a*}S(a/e)exp(2πiaN/e),
    B_e=Σ_{d:e|d}w_d/(d/e).

Complete multiplicativity of t_d gives |B_e|≤λt_e Σ_s t_s/s≤3λt_e. For e≤sqrt(P), c_e(n)=Σ_{q|e}μ(e/q)q1_{q|n}; the constant disappears. The low-mode total is bounded by Σ_{q≤sqrt(P)} |A_q−1/q| Σ_{e:q|e}|B_e|/(e/q)≤9λ D_10≤ε/2.

Let Z(N) be the sum for sqrt(P)<e≤Q, and E the set in (2), s=|E|, δ=ε/2. For N∈E, |Z(N)|≥δ. With real weights and conjugate symmetry Z is real; use σ_N∈{−1,1} matching its sign. Put

    A=Σ_e (|B_e|/e)Σ_{a*}|S(a/e)|²,
    D0=Σ_e |B_e|.

In each dyad [D,2D) with D≥sqrt(P), reduced fractions are distinct and spaced ≥1/(4D²) modulo 1; MV gives Σ|S|²≤(P+4D²)/m≤5D²/m. Using |B_e|≤3λ and summing D≤2Q gives A≤30λQ/m≤60λ L Q/P.

For D0 use ordered tuples to majorize the degree-j sums, and sum the last prime using θ(x)≤1.01624x. Then Σ_{Ω(e)=j,e≤Q}t_e≤1.01624 Q V^(j−1)/L, hence D0≤3λ·1.01624 Q/[L(1−.51)]<7λQ/L.

For distinct N,M∈E, Δ=N−M≠0 and |Δ|≤2P²≤P³. Every eligible divisor multiset of Δ is represented by at least one subset of its prime occurrences. Hence

    Σ_{e|Δ}|B_e|≤3λ prod_{p|Δ,eligible}(1+t_p)^{v_p(Δ)}
       ≤3λ exp(Σ_{p|Δ,eligible}v_p(Δ)t_p)≤3λ exp(3)<63λ.

Weighted Cauchy and extending the second primitive energy to all residues give

    δ²s² ≤ A Σ_e (|B_e|/e)Σ_{a mod e}|Σ_{N∈E}σ_N exp(2πiaN/e)|²
           ≤ A[sD0+63λ s(s−1)].

Congruence orthogonality gives the second inequality, with cross terms bounded absolutely. The hypothesis 3780λ² L exp(−(1−β)L)≤ε²/8 gives 63λ A≤δ²/2, so s≤2 A D0/δ²≤3360(λ/ε)² Q²/P. At L≥10^12, log L/L decreases, log(10^12)<28, so 9(924 log L+1165)/L<5·10^−7. Also L exp(−.4L)≤24/(.4^4 L³), ensuring the condition on A for ε=10^−6 λ.

## Transfer and first unsupported estimate

Earlier squarefree multifactor dispersion used ineffective ordinary BV on composite low modes. Harmonic05 dealt explicitly with prime endpoint modes only. Here weighted small-factor deletion and the least-prime theorem apply to composite and prime-power lower modes, and the collision argument handles repeated factors. The result allows valuation indicators p^a|N−ℓ with weights satisfying the stated domination; it does not give unrestricted valuation moments or N-dependent weights. The reference C_w is finite, no unknown effective Mertens limit for general weights. No emptiness, pointwise uniform angular exclusion or effective saturation inclusion. In particular, one can control a finite family of truncated low moments outside a common explicit sparse set, but the corner losses in arith05 were already so small that simply extending the moment cutoff from .5 to .524 gives less than 10^-7 improvement of its V_.071 certificate; not a meaningful new angular frontier by itself. F, broad b, Ω and sprint signed Type-II remain separate. Lean absent; finite tests validate algebra only. No paid calls or main/workflow modification.

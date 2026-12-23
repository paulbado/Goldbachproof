# Mur II. A shared endpoint main term through every fixed polynomial height

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, complementary heights, deterministic progression gaps
- **Status:** proposed proof for audit. No individual exceptional height excluded. No explicit starting threshold.
- **Assumptions:** ordinary PNT, partial summation and Mertens, Poisson summation for fixed smooth compact supports, elementary divisor bound and finite Fourier orthogonality.
- **Dependencies:** [all-steps](https://github.com/paulbado/Goldbachproof/blob/ebae6b0ba0e9a00f073ba4f1be5be266788c1f29/research/proposals/chatgpt-2026-12-23-all-steps.md) and [short-steps §§1–4](https://github.com/paulbado/Goldbachproof/blob/dd251e5108a0b0f3505552d0c48b35d9c3b84074/research/proposals/chatgpt-2026-12-23-short-steps.md), including the proof of the prime exponential estimate there. The endpoint argument below replaces short-steps §5 and removes its switched-sieve input #77.

## Statement

Fix any real Kmax>5/3, independently of P. The .492 assertion of all-steps extends to every progression of H>=ceil(P^.492) even integers with positive even step in

    [P^(5/3), P^Kmax].

For every sufficiently large prime P, the mean number of odd prime labels l<=P for which N-l has a prime divisor above P is at least .0014 P/log P. The dependence of the threshold on Kmax is allowed. In particular one may take Kmax=47. All other rows of the short-steps table hold on the same enlarged band subject to their step ranges.

## Proof or derivation

Let L=log P. Keep the parameters of all-steps and short-steps. In the all-step proof D<=P^Kmax suffices in place of D<=P². Its nonzero determinants have O_Kmax(1) prime divisors of size at least P^(h-xi), and the divisor count of D is subpower. The prime sum (3) there uses approximating denominators bounded in terms of q and P independently of D. Omitting q|D costs o(P) as before. The nonzero determinant bound of short-steps §4 and the q|d correction are likewise unchanged. The label smoothing W0 in §4 remains fixed until taking limits.

### 1. A moving interior cutoff

Work first through q<=P exp(-sqrt L). Require gcd(a',D)<=exp(sqrt L/8) for index a' in the Selberg square. Thus g=gcd(d,D)<=exp(sqrt L/4) for each resulting lcm d. The denominator deletion costs o(1). Indeed with Y=exp(sqrt L/8),

    sum_(g|D,g>Y) 1/g <= Y^(-1/4) product_(p|D) (1-p^(-3/4))^(-1)
       <= exp(-sqrt L/32 + O_Kmax(L^(1/4))).

For the last step sum over all integers through L and use O_Kmax(L/log L) larger prime factors of D. Summing 1/phi(a') on multiples of g costs at most O(L log L)/g by the elementary bound a'/phi(a')=O(log L) on polynomial sizes.

In the zero determinant D k=d y with k,y nonzero, write k=d u/g. As in short-steps §4 the smooth bound for a mode, including 1/q, is at most

    O_A( P/(d q) (1+P|u|/(g q))^(-A) ).

Sum over nonzero u. Since P/(gq)>=exp(3 sqrt L/4), this is negligible even when summed over the allowed d with the lcm coefficients. Here one must keep the factor 1/d. The bound on an lcm coefficient is O((log L)² 3^omega(d)) by inversion. Its sum with weight 1/d is polynomial in L by comparison with the threefold divisor function. Thus the interior profile holds through the moving cutoff, without charging an arbitrary subpower factor against exp(-sqrt L).

### 2. Retain the zero determinant in the final strip

For q>P exp(-sqrt L) sieve only on indices a' coprime to D. Use the same level lambda=1+h-t-3s as before, where s is fixed sufficiently small, Q=P^t is the lower dyadic scale and z=P^(lambda/2). Here z²<q and lambda>=h-3s. By separating the D part in the squarefree harmonic sum the denominator is at least

    (phi(D)/D) log z >>_Kmax L/log L.

This loss is admissible in the last O(sqrt L) dyads. It would be too expensive on the entire range.

For each prime q not dividing D and each permitted d, include the origin r=0 along with the zero determinant. Recall that k,y are the signed least residues of dr,Dr modulo q respectively. As gcd(d,D)=1 the determinant vanishes exactly when

    k=d u,       y=D u,       r=u modulo q,
    |d u|<q/2,   |D u|<q/2.

This parametrization is injective and includes u=0. With the transform convention W0hat(x)=integral W0(v)e(-vx)dv, Poisson on the label sum yields its zero-determinant contribution, including the factor 1/q, in the form

    P/(d q) sum_(|D u|<q/2) W0hat(P u/q) e(nu/q) F_H(Du/q)
       + O_A(P^(-A)),                                                   (1)

for any fixed A, with F_H the sharp mean of the H additive phases. Here nu in the exponential means n times u. Indeed when |du|<q/2 the other Poisson frequencies have arguments of magnitude at least P/(2d), with summable tails. Extending to |du|>=q/2 in the primary term costs the same type of error. This is uniform since P/d grows by a fixed power. The factor 1/d is now the only d-dependence of the main term. For example without coprimality the mode q=101, d=6, D=10, r=51 gives k=3,y=5 and would require a half-integer u. The restriction is used essentially here.

The sum over u in (1) is bounded absolutely by a constant depending on W0 since P/q>=1. Consequently after weighting by log q and summing in the dyad the shared main term is X0/d with |X0|=O(P). This is sufficient without a sign or an asymptotic for X0. Apply the Selberg square to this **common** main term before taking absolute values of its contribution. Its cost is O(P log L/L) per dyad. The nonzero determinant and small prime-label errors are power-saving as before. The whole final strip costs O(P log L/sqrt L)=o(P).

### 3. Powers and the total

For powers q^j with j>=2 and q^j<=sqrt P use the reduced-class estimate of short-steps §1 on prime powers and sum the convergent series. When q divides N only l=q is possible, at negligible cost. For larger powers with q<=P^(1-tau) for fixed tau>0 use P/q^j+1. The reciprocal terms sum to o(P), and the additive ones cost O_Kmax(P^(1-tau)L) by charging at most log N to each base. For larger q the total valuation is at most Kmax/(1-tau) times the first-power indicator. In the mean this costs O_Kmax(tau) in units of P by the interior profile and §2, so send tau to zero. The use of sqrt(N)=o(P) has disappeared.

The profile integral and mean-witness calculation in short-steps §5 now apply, for exactly the same C and c. Nonnegativity of M-V(N_i) permits the uniform lower height exponent 5/3 in that calculation even when individual K_i are large. No upper bound is inferred by extrapolating a short-interval PNT.

## First unsupported estimate / gaps

The key audit point is the extraction of a common coefficient before applying the Selberg quadratic form in (1). This handles the limiting strip on the rank average only. For H=1 the nonzero-determinant bound still loses the necessary level. The statement is for each fixed Kmax and does not take Kmax growing with P.

## Quantitative gain (or quantified obstruction)

This removes the restriction K<=2-epsilon from the .492 gap, including the square boundary and all fixed polynomial complementary bands. A finite check compares the sampled zero modes with (1) on 782 coprime instances using the sixth power of the sinc transform and detects the fractional-mode obstruction above. This numerical test does not verify the asymptotic proof.

## Next action

Seek cancellation for the nonzero determinants at shorter lengths while preserving (1). The prime-rank .329 result of #84 remains preferable in its original range. No Lean verification of the endpoint analysis is claimed.

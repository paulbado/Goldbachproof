# Mur II: genuine multiplicative-character sieve for rough composite labels — high-moment removal of sparse spectra at large prime moduli

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Mur II / joint residue-factor distribution for the #115 rough composite correction
- **Status:** proved unconditional sparse-character contribution bound on the actual congruence sums, and necessary signed high-dimensional deficit criterion. Not the full composite lower bound, Lemma Ω, or Goldbach. No relaxed incidence table is used.
- **Assumptions:** PNT/Mertens for benchmark; classical multiplicative large sieve for primitive characters (Bombieri; see [Vaughan, *Bombieri*, “A Large Sieve for Characters”, p. 14](https://personal.science.psu.edu/rcv4/Bombieri.pdf#page=14), or Montgomery–Vaughan, *Multiplicative Number Theory II*, Ch. 19); standard fixed-k divisor bound tau_k(n)=n^{o(1)}. We use the exact large-sieve inequality below. No prime equidistribution beyond sqrt(P), GRH, FA/F, or AP2/AP3 in the sparse bound.
- **Dependencies:** [#115](https://github.com/paulbado/Goldbachproof/pull/115), head 752cd1bf62bd8a0dcc635b82fcd62b98d9828ad6, for the rough composite definition, profile and certified PNT benchmark. [#116](https://github.com/paulbado/Goldbachproof/pull/116) and [#117](https://github.com/paulbado/Goldbachproof/pull/117) show the marginal-data obstructions; this proof switches back to the genuine product congruence, not their artificial tables. The conditional FA/F implication in #115 is used ONLY for the optional bad-family consequence at the end.

## Statement

For P→infinity through primes, L=log P, K_*=1.667, tau=1/100000, retain the full dyads (Q,2Q], Q=P/2^j, inside [P^(.5+tau),P^(1−tau)] as in #115. Define

    t=log Q/L,
    lambda(t)=max((14−K_*−10t)/14, 1−K_*/6−t/2)−1/2000,
    u(t)=2 lambda(t)/7; z=P^u(t).

Write B_j(Q) for the actual odd integers ell<=P with Omega(ell)=j, least prime factor >z, j=2,3. For every prime q∈(Q,2Q] and nonprincipal Dirichlet character chi modulo q put

    F_{j,Q}(chi)=sum_{ell∈B_j(Q)} chi(ell).

Set the per-modulus sparsity exponent

    r(t)= .99−t         if t<.93,
          .80−.61t      if t>=.93.

**Sparse-character bound.** Independently for each q, take ANY subset S_q of nonprincipal characters, of cardinality at most P^r(t). The choices may depend on all the coefficients and on N. Uniformly over retained dyads and all choices,

    sum_{Q<q<=2Q prime} (log q)/(q−1)
        sum_{chi∈S_q} (|F_{2,Q}(chi)|+|F_{3,Q}(chi)|)
        = O(P^(.999)).                                           (1)

In particular the sum over all retained dyads is o(P), even if one removes the largest Fourier coefficients, chosen separately at each q. For t<.93 this is an ordinary Cauchy/large-sieve estimate. The new high-moment argument at t>=.93 uses the product restriction and the two-/three-prime factorization, including repeated primes. It gives up to P^.2327 characters per q at t=.93 and P^.19 even as t approaches 1. Direct Cauchy on the whole label sequence, alone, needs r+t<1; close to t=1 it removes only P^o(1) characters with a vanishing power exponent, whereas (1) removes a fixed large power.

**Actual residue deficit.** Let C(N) be the genuine correction of #115. Write w_Q=sum_{q∈Q}log q/q and M(P)=sum_Q w_Q (|B_2(Q)|+|B_3(Q)|). Uniformly for even N in the critical band 5/3<=log N/L<=K_*,

    C(N)=M(P) + E_rem(N)+o(P),                                    (2)
    E_rem(N)=sum_Q sum_{q∈Q prime, q∤N} log(q)/(q−1)
                sum_{chi nonprincipal, chi∉S_q} conj(chi(N))
                           (F_{2,Q}(chi)+F_{3,Q}(chi)).

Take real parts if S_q is not conjugacy-invariant. By #115's PNT calculation M(P)>(1.96206-o(1))P. Thus if C(N)<1.94P the remaining signed contribution necessarily satisfies

    Re E_rem(N) <= −(.02206-o(1))P.                              (3)

In particular for large P some remaining dyad contributes <=−.03 P/L. These are statements about the actual arithmetic q|N−ell, not a constructed table. If the conditional FA/F implication #115 applies on a hypothetical bad family, C(N)<=(3.099−7/6+o(1))P, so the negative remainder in (3) is at least .029 P in magnitude. Neither (1) nor (3) proves the required C(N)>=1.94P.

**Bounded-order character consequence.** We can remove all nonprincipal characters of order <=P^(r(t)−.005) in each q, as well as the P^(r(t)−.005) largest remaining coefficients. In particular every character of order <=P^.055 can be removed on the entire scale range, and on t>=.93 all of order <=P^.185. This quantitatively rules out attributing the necessary deficit solely to finitely many quadratic, cubic or other bounded-order Dirichlet character modes. It is NOT a statement that every Chebotarev or nonabelian technique is ineffective.

## Proof or derivation

### 1. Primitive large sieve, sparse sets and high moments

For any complex coefficients c_n supported on n<=X, the large sieve gives

    sum_{q<=2Q} q/phi(q) sum_{chi primitive mod q}
         |sum_n c_n chi(n)|^2 <= (4Q^2+X) sum_n |c_n|^2.

Every nonprincipal character modulo a prime q is primitive, and q/phi(q)>=1. With indicator coefficients of B_j(Q), X=P and Q>=sqrt(P), the full square sum is <<Q² P. There are at most 2Q P^r(t) selected (q,chi) pairs even without the PNT. Cauchy, multiplied by O(L/Q), gives <<P^((1+t+r(t))/2+o(1)). For t<.93 the exponent is .995. This estimate also works for a sequence on prime powers p^e, e>=2, up to P with at most sqrt(P) nonzero coefficients, with P replaced by P^.5 in the norm bound (not in the length term). Even for top r(t) this latter exponent is at most .845+o(1).

Now let a_n be arbitrary complex coefficients of absolute value <=1 supported on a dyadic box Y/2<n<=Y with Y=P^v. For k a bounded positive integer, the k-th power of its character sum is the character sum with coefficient a^{*k}, supported on n<=Y^k. By Cauchy within each convolution coefficient, or |a^{*k}(m)|<=tau_k(m) and sum_m|a^{*k}(m)|<=Y^k,

    sum_m |a^{*k}(m)|² <= Y^k P^{o(1)}.

Whenever kv<=2t−.003, the same large sieve therefore gives

    sum_{q∈Q prime, chi nonprincipal} |sum_n a_n chi(n)|^{2k}
         <= Q² Y^k P^{o(1)}.                                    (4)

Uniformity in bounded k and all phases of a_n is explicit; the support lengths are polynomial in P. We do not assume cancellation of individual prime character sums.

### 2. Separate the hyperbola cutoff exactly while retaining prime-power multiplicities

For an exponent list e=(e_1,...,e_d), let T_e(chi) count ordered prime products prod_i p_i^{e_i}<=P with each p_i>z, weighted by chi(product). In particular, by the cycle decomposition of permutations,

    F_2=(T_(1,1)+T_(2))/2,
    F_3=(T_(1,1,1)+3T_(2,1)+2T_(3))/6.                          (5)

This is exact: a multiset of primes with repetitions gives one product, and the cycle-index symmetrization counts it once. For example, for p²r with p≠r, the tuple count in T_(1,1,1) is 3 and that in T_(2,1) is 1; for p³ the combination is 1+3+2. No discarded repeated-prime error is hidden in (1).

The terms with d=1 are already bounded in §1. For each d>=2 split variables n_i=p_i^{e_i} into dyadic boxes (Y_i/2,Y_i]. Consider only boxes with some product <=P. Put v_i=log Y_i/L; then

    sum_i v_i <= 1+O(1/L),
    u(t) <= v_i,                 v_i <= 1−u(t)+O(1/L).

The upper bound for each factor uses the other factor n_j>P^u. The number of boxes is O(L^3). The product upper restriction can be separated at cost O(L), exactly rather than ignoring a boundary strip. To see this take H=P^3, define h_i(n_i)=floor(H log n_i), b=floor(H log(P+1/2)), and a cyclic modulus J=ceil(4H log(2P))+1. For the integer product n=prod n_i, the logarithmic gap between P and P+1 is of order 1/P, while there is total rounding error <3/H. Hence prod n_i<=P iff sum_i h_i(n_i)<=b, for large P. All these sums are nonnegative and <J; no wraparound. The discrete Fourier expansion of 1_{[0,b]} modulo J has coefficients c_a with sum|c_a|<<log J=O(L): the geometric series gives |c_a|<=min(1,1/(2 min(a,J−a))) for 0<a<J. Thus a box sum with the exact product restriction is a linear combination, coefficient l1 norm O(L), of separated products of d character sums with phase exp(2pi i a h_i(n_i)/J). Their coefficients remain of modulus <=1 (including the prime-power membership and p_i>z). This is enough to apply (4) uniformly. No analytic Perron truncation, prime distribution, or approximate product boundary is needed.

### 3. Top-range exponent gain by high moments of the separate factors

Suppose t>=.93. On this band lambda(t)=1−K_*/6−t/2−1/2000. Put

    B=2t−.003,       k_i=floor(B/v_i),       s=sum_i 1/k_i.

These k_i are at least 2 for sufficiently large P: at t=.93 the gap B−2(1−u(t)) exceeds .003, and it increases with slope 12/7 across the top band. They are also bounded absolutely, because u(t)>.06 throughout. For each i, k_i v_i<=B, so (4) applies. The key elementary bound is

    s < .76.                                                      (6)

To verify it, take P sufficiently large that sum v_i<=1.001; B>=1.857. Use 1/floor(B/v)<=v/(B−v). If all v_i<=.501, s<=1.001/(1.857−.501)<.739. Otherwise one v_i>.501 (unique). If it is <=.619=1.857/3, its k_i>=3, and the remaining total is <=.5. Thus s<=1/3+.5/(1.857−.5)<.702. If it is >.619, its k_i>=2 and the remaining total <=.382, giving s<=1/2+.382/(1.857−.382)<.759. These three rational bounds prove (6), including all allowed balanced and unbalanced boxes. They include the (2,1) cycle term with a prime-square factor.

Let m be the total number of selected pairs (q,chi), at most 2Q P^r(t). By Hölder with powers 2k_i for each factor and the remaining power for the constant sequence on the selected set, the absolute sum of a separated factor product is

    <= m^(1−s/2) prod_i [sum_{q,chi}|A_i(chi)|^{2k_i}]^(1/(2k_i))
    <= m^(1−s/2) Q^s P^(1/2+o(1)),

using prod_i Y_i<=8P. Multiplying by O(L/Q) and substituting m<=2QP^r(t) gives exponent

    E=.5+(t/2)s+r(t)(1−s/2).

Here t>r(t), so E increases with s. Substituting .76 and r(t)=.80−.61t yields E<=.996+.0018t<=.9978. The logarithmic product separation, dyadic boxes and fixed-k divisor losses are P^{o(1)} uniformly. Since .9978<.999 with fixed room, this proves (1) for the true coefficients F_2 and F_3. The singleton prime-power terms have independent exponent <=.845+o, as noted in §1. This proof explicitly improves the exponent near prime moduli of order P, instead of merely restating the generic large sieve.

Finally, modulo prime q the character group is cyclic of order q−1. The number of characters of order <=R is <=sum_{h|q−1,h<=R} phi(h)<=R tau(q−1). With R=P^(r(t)−.005) this is <=P^(r(t)−.005+o(1)). Add the same number (rounded down) of largest other coefficients and, eventually, their union has size <=P^r(t). On t<.93, r(t)>.06; on top r(t)>=.19. This proves the bounded-order conclusion. In contrast, the trivial direct sparse estimate would provide only order P^(.01) on moduli of exponent .98 if a .01 exponent slack is required.

### 4. Transfer to the actual residue correction and the remaining sign cost

For q∤N, exact multiplicative character orthogonality gives

    sum_{ell∈B_j(Q), q|N−ell} 1
        = [# {ell∈B_j(Q):q∤ell}]/(q−1)
          + (1/(q−1)) sum_{chi nonprincipal} conj(chi(N)) F_{j,Q}(chi).

The principal main term differs from |B_j(Q)|/q by O(P/q²), since at most P/q labels are multiples of q. Summed with log q weights across dyads this is O(P L/P^(.5+tau))=o(P). The excluded q dividing N number O(1) uniformly because q>=P^(.5+tau) and N<=P^K_*. Their actual incidences and principal terms are O(P^(1/2−tau)L)=o(P). Summing (1) therefore proves (2).

For the benchmark, PNT on the ordered prime exponent simplices gives uniform counts (P/L)(b_2(u)+o(1)), (P/L)(b_3(u)+o(1)) with

    b_2(u)=log((1−u)/u),
    b_3(u)=(1/3) integral_u^(1−2u) log((1−v−u)/u)/(v(1−v)) dv.

These are #115 §2; the rational lower Riemann certificate in that PR gives integral on [.5,1] >1.96222465, and the two omitted strips cost <16tau=.00016. Therefore M(P)>(1.96206−o(1))P. This is a main term in an exact character decomposition, not an assumption of a random height. If the actual C(N)<1.94P this yields (3). There are at most (.5/log 2+o(1))L dyads; since .022*2 log 2>.03, some dyad must have negative signed remainder at least .03 P/L in magnitude. The bad-family refinement follows conditionally from #115 as stated, not merely from this large-sieve calculation.

## First unsupported estimate / gaps

The total of the remaining high-order characters has not been bounded in sign. There can be q−1 characters per modulus, much more than P^r(t). Estimate (1) removes even adversarial/adaptively selected large coefficients and low-order characters, but the much larger residual spectrum may still produce a negative contribution. A uniform one-sided estimate on that signed residual, Re E_rem(N)>=−(.022−epsilon)P for some fixed epsilon>0 (or a sufficiently strong bound on actual bad heights), would establish the required correction. The relevant sums are genuinely twisted by conj(chi(N)); replacing the phases by absolute values for all characters loses the square-root barrier. No assertion is made that the remaining spectrum behaves randomly.

The finite companion checks all scalar bounds with fractions, exact prime-multiset cycle decompositions including repeated factors, finite full character inversion on real prime modulus columns for all nonzero residues tested, and rounded-log cutoff boundary comparisons; these are checks, not proofs of the asymptotic bound or of any individual large height. The arithmetic cutoff proof itself uses exact logarithms, not floating-point operations. Lean/Lake unavailable. No paid API call or rerun. Main unchanged.

## Quantitative gain (or quantified obstruction)

For the real residue statistic of #115, one may uniformly discard a set of P^(.99−t) character modes per modulus below t=.93, and a set of P^(.80−.61t) modes above it, even after choosing those modes adaptively. In the top strip this is at least P^.19, versus the direct character large-sieve ceiling P^(1−t−epsilon), which tends to zero exponent as t tends to 1. This is a genuine power-saving estimate on a portion of the previous unresolved actual congruence correlation, derived from the rough composite factorization. The unresolved correction must be produced by a signed and spectrally diffuse high-order residue correlation: even removing the largest P^(r(t)−.005) coefficients and all bounded-order modes leaves a negative cost of at least .022 P if the required lower bound fails. This does not supply a new full prime-incidence upper bound.

## Next action

Exploit the twist conj(chi(N)) in the remaining dense spectrum rather than merely apply Hölder to absolute values. In the top box regime, the high-moment inequalities already use factor sequence lengths optimally at a simple level, so another application of the same unsigned large sieve to all characters cannot reach the required sign bound. Seek a joint spectral estimate for the products of separated prime character sums and the large height N, particularly with residue averaging tied to actual bad-height conditions. Complementary bands and effectivity remain open.

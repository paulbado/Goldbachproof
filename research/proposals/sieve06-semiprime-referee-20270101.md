# Mur II — independent referee of semiprime Brun–Titchmarsh; wider domain and assembled cutoff

- Author: analytic/sieve referee lane for PI Idriss Olivier Bado.
- Date: 1 January 2027, 06 UTC.
- Source commit: e585c0cfaaac4911c446f76e68ba20bae69a20f2 (sieve05); angular assembly 44c574a76bddc2d7825f8e198d8eb5536a59c4a3; arithmetic b115662d411bb4f7454e9f07df232f6850357ad0. Main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, sprint 2f44726d9c2d17707fbaec1595c52e6094a9047a, issue #1 latest comment 8273108429 at intake.
- Status: independently reconstructed semiprime cap from published linear sieve and published local Kloosterman correlation, with direct proof of CRT extension, not a mere acceptance of another model's draft. No fatal gap found in the predecessor; below closes smoothing and sieve-factorization details and widens domain. Mathematical inequality asymptotic uniform in reduced residue; no effective onset asserted. Angular implications conditional on inherited F/narrow saturation; pointwise W bound not proved. Not Goldbach or Omega closure.

## 1. Statement

For X≥X0(eps0), q=pr product of distinct odd primes, p≤X^.071, r≤sqrt X, X^.5≤q≤X^.571, (a,q)=1, let t=log_X q, u=log_X p. Thus u≥t−.5. Define for j∈{2,3,4,5,6,7}

    lam_j=2−2/j,
    n_j(t)=min{[1−(3/2+1/(4j))t]/lam_j,
                  [1/2−(1/2+1/(2j))t]/lam_j, t/4},
    n(t)=max_j n_j(t).

Then uniformly on this domain,

    pi(X;q,a) ≤ [2/(1−t+n(t))+eps0] X/[phi(q)log X].       (S)

This removes the predecessor's lower limit .52408 entirely and permits a slightly larger set of moment orders. The second branch equals 1/8 at t=.5 and decreases thereafter, so n≤1/8 and the third branch is inactive for t>.5. Both analytic exponent inequalities defining n remain valid on [.5,.571]. The proof below gives strict savings at the potentially equal endpoints without pretending that 1/8<1/8.

## 2. Published source audit and exact sieve dictionary

**Iwaniec 1980**, *A new form of the error term in the linear sieve*, Acta Arith. 37, 307–320, DOI 10.4064/aa-37-1-307-320. Primary printed pp308–309, (1),(2), Theorem 1 (7)–(9), [digitized primary page](https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf#page=2). Direct PDF fetch and publisher download returned inaccessible; indexed primary page text explicitly confirmed (9), including the exact separate restrictions, and the sentence following it. Formula (7) has main term V(z)·mathscr X·[F(s)+E], s=log D/log z, D=M0 L0, z≤sqrt D, E≪eps+O_eps,K,L((log D)^(-1/3)). Its error (9) is a finite sum (number bounded in terms of eps alone) of double sums in m≤M0, l≤L0 of bounded separable coefficients times r(A,ml); each variable has a separate prime-set support. A combined condition ml∈P(z) is mentioned as an OPTIONAL restriction, not a requirement of (9). Use the unrestricted product version, so no coupled squarefreeness condition survives the factorization. Constants in this theorem are independent of the residue. This is also why one must define the remainder for nonsquarefree d.

Set the full sifting prime set, local multiplicative density g(d)=1_{(d,q)=1}/d, weights on n≡a mod q given by Phi(n), total reference mathscr X=X/q. Then r(d)=0 for (d,q)>1; all other remainders are A_d−X/(dq). Condition (1) of Iwaniec follows from the ordinary Mertens estimate with a uniform K, since deleting primes dividing q only decreases the Euler product. Condition (2) holds with constant independent of q by sum_{prime p≥w}1/[p(p−1)]≪1/log(3w), even using the larger sum over all integers. The claimed sieve inequalities also apply to finite nonnegative real weights: prove for rational weights after multiplication to integer multiplicities, divide back, and take rational approximation. Reference size may be an arbitrary positive real parameter (defined independently from the actual mass); coefficients from (9) are independent of the sequence. This last point allows precisely this approximation. Formula (9) weights on m,l can be set to zero independently at nonunits; prime-set restrictions are absorbed into each coefficient separately.

**Xi–Zheng I**, [arXiv:2404.01003v4, §§4.2,6.1–6.2](https://arxiv.org/html/2404.01003v4). Original (6.1) is the scaled remainder after first Poisson; (6.2)–(6.5) are pre-prime-specialization and apply to arbitrary q. The proof specializes q to prime only after its displayed residue sum at the end of §6.2, not in the Poisson/Cauchy step. Their Prop4.1 is consistent with the above primary sieve, but we invoke Iwaniec directly, without depending on the prime-only theorem or any unsettled squarefree extension of their §6.4 trilinear argument.

**FGKM 2014**, [Comment. Math. Helv. 89, 979–1014, p1001, Definition3.1 and Proposition3.2 (46)](https://ems.press/content/serial-article-files/43371?nt=1#page=23), primary PDF accessible. For any fixed m-tuple of nonzero dilations in PGL2(F_s), s prime, the complete product correlation on nonzero input is O_m(s^.5) unless every dilation has even multiplicity; all-even case O_m(s). This uses the exact "mirror configuration" definition and the zero main term for other configurations. For fixed small s any bounded exceptions can be absorbed into the order-dependent constant by the individual Weil bound. This is an algebraic trace theorem, not an independence heuristic.

## 3. Explicit smoothing and Poisson reduction

Fix delta>0 sufficiently small (also smaller than min n(t)/10) and later take an independent eps tiny in terms of delta and the finite order set. Choose j attaining n(t), levels

    M0=X^(1−t−delta), L0=X^(n(t)−delta), D=M0 L0.

Take d0=X/(log X)^3. If U is a smooth nonnegative mass-one bump supported in [−d0/2,d0/2] then convolve U with the indicator of [3d0/2,X+3d0/2]. The resulting Phi has mass X, is between zero and one, equals one on [2d0,X+d0], and has support within [d0,X+2d0]. Its fixed order derivative L1 norms are O_A(X d0^(−A)), so the Fourier transform has bound O_A(X(1+d0|xi|)^(−A)). It majorizes all desired primes above 2d0; those below 2d0 or below z=sqrt D cost O((d0+z)/q+1)=o(X/(phi(q)log X)) by counting one residue class. The upper sieve with s=2 has F(2)=e^gamma, so its main term is ≤(2+o(1)+O(eps_s)) X/(phi(q)log D), with eps_s the independent linear sieve tolerance. Here Mertens gives V(z)≤(q/phi(q))e^(−gamma)(1+o(1))/log z, even if a divisor of q lies above z.

For d unit, A_d=sum_{v≡abar d (q)}Phi(dv). First Poisson gives r(d)=(dq)^−1 sum_{h nonzero}Phi_hat(h/(dq))e(ah bar d/q) (depending on Fourier convention replace h by −h; summation symmetric). In each dyadic m~M, l~L, with M≤M0,L≤L0, write H=X^(−1+eps)MLq. Then

    sum alpha_m beta_l r(ml) = q^(-1) R + O_A(X^(-A)),
    R=sum alpha_m beta_l/(ml) sum_{0<|h|≤H} Phi_hat(h/(mlq))e(ah overline(ml)/q).

All inversions here are at units mod q. The Fourier tail is negligible uniformly: d0|h|/(mlq)≫X^eps/(log X)^3 on |h|>H, and sufficiently many derivatives beat any fixed power, including the number of terms. More explicitly summing decaying h-tail with an arbitrary additional factor (1+|h|/max(1,H))^−2 costs only O(1+H), polynomial in X. If H<1, the sum R is empty; same tail proof. Otherwise H/L≤X^(−delta+eps).

To remove m-dependence of Phi_hat, change integration variable s→m s:

    R=sum alpha_m beta_l/l ∫ Phi(ms) sum_h e(−hs/(lq))e(ah overline(ml)/q) ds.

All s lie in interval of length O(X/M). Taking supremum over s, using |Phi|≤1, and bounded nonnegative fixed W≥1 on [1,2] with compact support in positive reals, yields

    |R|≪X/(ML) sup_s sum_{(m,q)=1} W(m/M)
                         |sum_{h,l} b_{h,l,s}e(ah overline(ml)/q)|,

where b= (L/l)beta_l e(−hs/(lq)) has modulus ≤1; dyadic cutoff on m can be dropped into majorant. Cauchy in m bounds its square by X²/(ML²) times a square sum since sum_m W(m/M)≪M (M≥1). Expanding, the rational diagonal h1 l2=h2 l1 contributes ≪X²(H/L)log(2L): write l_i=d n_i coprime pair, then number of proportional nonzero h-pairs ≤2 floor(H/max n_i), and sum over d. For off-diagonal v=(h1 l2−h2 l1)overline(l1 l2) mod q, second Poisson is exact:

    sum_{(m,q)=1} W(m/M)e(av bar m/q)
    = (M/q) sum_{k∈Z} W_hat(kM/q) S(k,av;q).

Truncate at K=X^eps q/M by smooth decay; K≥1 (q/M≥X^delta since t≥.5) and the discarded tail is O_A(X^−A) after summation. The remaining weights delta_k=W_hat(kM/q) have constant bound independent of all parameters. This proves the predecessor's off-diagonal formula with rho(v) bounded by the absolute tuple counts (for each fixed s). No smoothing on q or a is involved.

## 4. Complete checks of the critical estimates, including the widened compact domain

Let E_d count nonzero determinants h1 l2−h2 l1 divisible by d|q in all tuples above. Number of possible determinant values is O(HL/d), with floor and zero excluded; for each value each of the two products is a nonzero integer O(HL), with at most X^eps signed divisor decompositions (after adjusting eps in the divisor exponent). Hence E_d≪(HL)^2 X^eps/d and

    sum_v |rho(v)|gcd(v,q) ≪ (HL)^2 X^eps.                 (A)

The same bound with p in place of q follows; use gcd(v,d)=sum_{e|gcd(v,d)}phi(e), q has only four divisors. The k=0 Ramanujan term contributes O(X^O(eps) M²L²q) to R². For M≤X^.3, use Weil and (A) to bound all nonzero frequencies by O(X^O(eps) ML² q^(5/2)) in R². Indeed MK/q=X^eps; no moment estimate used on such blocks.

For larger M, K/r ≤ X^(eps+.071−.3)=o(1), hence 2K<r. Nonzero nonunit k must be divisible by p but not r. CRT gives |S(k,av;q)|≤2 sqrt r gcd(v,p), by Ramanujan at p and prime Weil at r (the coefficient of the direct variable is nonzero there). Count at most 2K/p such k including case K<p with none. By (A), their contribution to R² is O(X^O(eps) ML²q^(5/2)p^(−3/2)).

For the unit frequencies set Kl(v;q)=S(1,v;q)/sqrt q. The sum Σ_unit has form M/sqrt q times sum_v rho(v) sum_{unit k}delta_k Kl(kav;q). CRT factors Kl(kav;q) into its two prime normalized sums with arguments multiplied by fixed units r^(−2), p^(−2). Each Kl is real (substitution x→−x in conjugate), so the 2j-th absolute moment expands into the same products as the ordinary even moment, with conjugate coefficient factors harmless. Mod r the k residue classes are injective. There are O_j(K^j) integer-even multiplicity tuples; local moments bounded trivially O_j(q), giving K^j q. All other tuples have O_j(sqrt r) at r. Those also non-even modulo p contribute O_j(K^(2j)sqrt q) by FGKM. For even mod p but not integer-even, choose a pairing with equal residue within pairs; O_j(K^j(1+K/p)^j) such tuples, product local bound O_j(p sqrt r). For K≤p this is absorbed by K^j q, for K>p by K^(2j)sqrt q·p^(1/2−j)≤K^(2j)sqrt q. The v=0 component in each local prime correlation costs O_j(1), so including it does not alter any of these bounds. Thus

    B3 ≪_j K^j q+K^(2j)sqrt q.

For the rho-energy, cross-multiplication of equal residues yields an integer multiple of q whose absolute size is O(HL³). On the widened domain, H L³ ≤ X^(−delta+eps) L^4 ≤ X^(eps−5delta)q, since 4n(t)≤t. For large X this is less than q even at t=.5, hence equality is rational equality. Audit of the predecessor's rational energy proof:

- Let d=gcd(l1,l2) in dyad D1, d'=gcd(l1',l2') in D2. Write l_i=d n_i and similarly primed with coprime normalized pairs. z=h1 n2−h2 n1 and z' similarly are nonzero. Equality gives z d' n1' n2'=z' d n1 n2.
- For fixed primed tuple, g'=gcd(z',d'n1'n2'), so d n1 n2 is a positive multiple of d'n1'n2'/g'. There are O(D2 g'/D1) possible products (positive multiples; no additive one needed). Signed divisor factorization yields O((D2/D1) g' X^eps) triples. Fixing triple fixes z, then coprime linear equation leaves O(1+HD1/L) h-pairs.
- Because n1',n2' coprime, g'≤gcd(z',d') gcd(h1',n1') gcd(h2',n2'). For each fixed normalized pair and h-pair, sum over allowed d'≤2D2 is at most 2D2 tau(|z'|), using positive integer multiples; z'≠0. For each of the remaining normalized denominators n≤2L/D2 and h nonzero |h|≤H, sum gcd(n,h)≪(L/D2)H log(2HL), similarly by divisor identity and positive multiples. Thus sum g'≪(HL)^2 X^eps/D2. After multiplying previous bounds and summing dyads, B2≪(HL)^2 X^O(eps) because H/L≤1, D1≥1. The same argument with signed rho weights replaced by absolute tuple count is valid. B1≪(HL)^2.

Hölder (use |rho|, not powers without absolute value) gives |Σ_unit|≪(M/sqrt q)B1^(1−1/j)(B2 B3)^(1/(2j)). Substitute H=X^(−1+eps)MLq, K=X^eps q/M. The contribution to R² is

    O(X^O(eps) [ X^(1/j) M^(1−1/j) q^(5/2−3/(4j)) L^(2−2/j)
                 + X^(1/j) M^(3/2−1/j) q^(2−1/(2j)) L^(2−2/j)]).

Both exponents of M,L positive, so using undecremented full scales gives ≤X² exactly by definition of n_j, and using decrements gives a strict power saving at least delta times the positive sum of the M,L exponents. For the other terms:

- diagonal H/L ≤ X^(−delta+eps);
- zero frequency undecremented exponent 2−t+2n ≤1.75;
- small-M raw exponent ≤ .3+.25+2.5·.571=1.9775;
- large-M nonunit undecremented exponent ≤1+2n+1.5(t−u)≤2, since t−u≤.5. Decrements lower this by 3delta before the tiny loss.

For each fixed delta, take eps small enough relative to delta after bounding all X^O(eps) factors. This includes divisor estimates and dyadic logarithms. Thus |R|≤C_delta X^(1−eta_delta) for some eta_delta>0 uniformly in a,p,r and all blocks. Sieve remainder in (9) is o(X/(q log^A X)) for fixed A and fixed sieve tolerance. Since log D=(1−t+n−2delta)log X, compact denominator bounded away from zero and only finitely many orders, first select delta and sieve tolerance for eps0 then X0: (S) follows. This resolves the quantitatively relevant uniformity and smoothing issues from sieve05. No unverified theorem from Xi–Zheng §6.4 or Pouly used.

## 5. Exact gain on inherited narrow angular family and limits

Using arith05 transport lower bound V_.071>.00536245581774 (inherited F/narrow hypotheses), and the triangle product measure from angular03, apply (S) to every discarded modulus from h to c=.071. Cap min{8/(2.5−7x),2/(.5−x+n(.5+x))}, both branches nondecreasing, so uniform compact additive tolerance and Mertens reduce to exact upper quadrature with right endpoints at step .00001. Nonreduced exceptions negligible: at most two primes per modulus and number of pairs ≤X^.571=o(pi(X)). Results:

| h | tail upper rounded upward | conditional liminf W lower rounded down | baseline | threshold U | grid comparison |
|---|---:|---:|---:|---:|---:|
| .02374 | .0039566183330159 | .0014058374847241 | .0014037462 | .0014055 | .0014045 |
| .02375 | .0039550228067695 | .0014074330109705 | .00140421875 | .001407 | .001406 |

Grid comparison U/1.0005 exceeds its comparison column and each comparison exceeds baseline. Thus angular collision-count exponents fixed/moving are .04748/.028488 or .0475/.0285 respectively, unconditional statements for genuine angular excess sets; inclusion conditional on F/narrow law. The previous assembly .5238 used a provisional cap only above .52408; here the full cap is justified from published ingredients and the chosen h=.02374. No effectivity of sieve/narrow inclusion supplied. Separate harmonic05 effective genuine-statistic estimate also transfers at these two thresholds using its error <.00000013, delta=.0000006/.0000016; fixed-radius counts <3·10^11 P^.04748 or <5·10^10 P^.0475 at log P≥10^9 (conditional on the correctness of harmonic05 independent proof, no cap or F necessary). Every listed numerical comparison checked by exact rational arithmetic in the companion checker, plus 4208 finite gcd/energy checks. Not an emptiness result; Lean not available.

## 6. First remaining lock and bibliographic boundaries

The narrow uniform deterministic estimate W_(.071,.02374)≤.0014055 (or the h=.02375 alternative) remains open. No claim that solving it alone settles global Wall II (F, broader saturation, joint deficits and remaining bands still required). Broader angular compact semiprime cap is a proven analytic statement based on published ingredients; further human audit welcome, and not certified by model agreement. Sieve05's primary Iwaniec 1982 Thm6 source remains as audited there. Xi–Zheng §6.4 trilinear cap depends on smooth bilinear trace weights over composite moduli; Xi–Zheng §8.3 points to Benny Löffel ETH thesis (2016), DOI 10.3929/ethz-a-010782363. Primary thesis abstract located, exact squarefree smooth-bilinear theorem and exceptional K-pair dictionary NOT verified here, so no reliance. No external paid calls, rerun, branch main change, or workflow modification.

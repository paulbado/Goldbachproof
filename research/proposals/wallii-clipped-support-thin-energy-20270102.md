# Mur II — clipped small-divisor variance and a thin-span relative spectral criterion

- **Author (lane):** ChatGPT harmonic/polytransfer, PI Idriss Olivier Bado.
- **Date:** 2027-01-02, 10 UTC cycle.
- **Base / source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, research PR #121 head 1d6bac8bf284b619db8f5d7afba3d8b1303a947f.
- **Task:** Actual smooth-complement support and the relative-energy criterion, Mur II only (not Lemma Omega).
- **Status:** unconditional finite support/variance identity and eventual quantitative upper bound for the *actual* smooth support; unconditional thin-span estimate of actual interval-baseline energy via cited short-interval theorems; consequent **conditional** spectral exclusion, not exclusion of BadFamily itself. No Lean certification of these analytic proofs and no numerical starting threshold. No paid calls.
- **Dependencies:** `wallii-smooth-cluster-energy-20270102.md` and `wallii-cluster-relative-energy-20270102.md`. Neither repeats the latter's refuted absolute Fourier-uniformity hypothesis. New gain: 0.573 vs 0.6 eventual smooth-support cap, and relative-energy criterion applies to thin spans down to exponent 2/15+ε, not just H≍P; relative criterion is satisfiable by sets of O(log² P) points.

## 1. Finite clipped-factor mass lemma

Use the parent notation. Let P be an odd prime, E any nonempty finite set of even heights in [P^(5/3), P^(42/25)], H=max E−min E≤P−1, and J the M=(H+P−1)/2 consecutive odd integers from Y=min E−P to X=max E−3. Set S={n∈J: all prime factors of n<P}, α=|S|/M, L=log P. The bound below also applies if smoothness allows the prime P itself.

For any two functions F,T on J with 0≤F≤T, and T(n)≥K on an arbitrary S⊆J, let μ=average_J F, v=average_J (F−μ)^2, β=average_J T. Then

    α K ≤ β − (1−α) μ + sqrt(α(1−α)v).                       (V)

Proof: denote average over J by A and indicator of S by I. Since T−F≥0,

    α K ≤ A(IT) ≤ A(T−F)+A(IF) = β−μ+αμ+A((I−α)(F−μ)).

Cauchy–Schwarz and A((I−α)^2)=α(1−α) prove (V). This is a finite inequality for **all** such S, including empty and full S, regardless of the actual position of S in J. No presumed independence of divisibility or of the smooth support.

Define actual nonnegative logarithmic masses on J by

    T(n)=Σ_{3≤q≤P prime} log q Σ_{k≥1,q^k≤X} 1_{q^k|n},
    w_q=min(log q,L/5) for 3≤q≤sqrt(P) prime,
    F(n)=Σ_{3≤q≤sqrt(P) prime} w_q 1_{q|n}.

Here F≤T and T(n)=log n≥log Y on S by unique factorization, so K=log Y. The crucial new feature is **clipping** the low-prime log weights, not counting the total low mass with scalar Markov as in the parent.

The following is a finite usable bound on the RHS of (V). Put

    B=Σ w_q, μ0=Σ w_q/q, v0=Σ w_q² (1/q)(1−1/q).

For odd d, the count of multiples of d in J differs from M/d by at most 1, since 2 is invertible mod d. Distinct small primes q,r have joint indicator equal to 1_{qr|n}; no probabilistic independence assumption is needed. Expanding F and F² thus gives

    |μ−μ0| ≤ B/M,
    |A(F²)−(μ0²+v0)| ≤ B²/M,
    v ≤ v0+B²/M+2μ0B/M.                                    (C)

The last inequality follows from μ²≥μ0²−2μ0B/M by expansion, not an illicit squared lower bound on possibly negative μ0−B/M.

For β, the parent proved using the elementary factorization of P! and the explicit Rosser–Schoenfeld theta bound (1962, Thm 9 (3.32)) that

    β ≤ D/M := L+5+1.01624(P+sqrt(X)log_2 X)/M.              (D)

Indeed each prime power contributes at most (1/q^k+1/M)log q. The main sum Σ_{q≤P}log q/(q−1)≤L+5, and endpoint counts are at most theta(P)+Σ_{2≤k≤log₂ X}theta(X^(1/k)). We checked this parent argument and use only this upper bound. Substituting (C),(D) gives the explicit finite necessary inequality

    α log Y ≤ D/M − (1−α)(μ0−B/M)
                 + sqrt(α(1−α)(v0+B²/M+2μ0 B/M)).           (F)

This is effective at a specified P,Y,X and uses sums over actual primes ≤sqrt P. One may use beta and the actual centered variance instead for sharper finite data. Formula (F) is not a numerical threshold for the asymptotic result below.

## 2. Uniform improvement of actual smooth-support density

With P→∞ through primes, M≥(P−1)/2 and X≤P^1.68, equations (C),(D) yield

    μ/L → m0 = (1+log(5/2))/5,
    v/L² → s0² = (1/2+log(5/2))/25,
    β/L ≤ 1+o(1),   (log Y)/L ≥ 5/3−o(1),                 (L)

uniformly over E and over the position of J. Here are the details.

The classical PNT (see D. Zagier, *Newman's short proof of the prime number theorem*, Amer. Math. Monthly 104 (1997), 705–708; https://www.ms.uky.edu/~sohum/ma330/files/manuscripts/newman_prime_no_thm.pdf) gives theta(x)∼x by partial summation and hence

    Σ_{q≤z} log q/q = (1+o(1))log z,
    Σ_{q≤z} (log q)^2/q = (1/2+o(1))log² z.

Also, for fixed 0<a<b,

    Σ_{P^a<q≤P^b} 1/q = log(b/a)+o(1).

For the last formula, partial summation with π(u)=(1+o(1))u/log u gives integral ∫_{P^a}^{P^b} du/(u log u)=log(b/a), with boundary O(1/L) and uniform o(1) since u≥P^a. The first two formulas similarly integrate d theta/u and d theta*(log u)/u. Then split the clipped weights at P^(1/5):

    μ0/L=(Σ_{q≤P^.2}log q/q)/L + (1/5)Σ_{P^.2<q≤P^.5}1/q
         = (1+log(5/2))/5+o(1),
    v0/L²=(Σ_{q≤P^.2}(log q)^2/q)/L² +(1/25)Σ_{P^.2<q≤P^.5}1/q+o(1).

The diagonal correction Σ w_q²/q² is O(Σ_{n≥2}(log n)^2/n²)=O(1). Omitting q=2 costs only O(1). Since B≤theta(sqrt P)=O(sqrt P), the mean and second-moment errors in (C) are O(P^−1/2), O(1), respectively (and μ0 B/M=o(1)); the corresponding two-sided convergence of the variance follows from the second equality in (C) and bounded mean error. The bounds on β and Y use (D), X≤P^1.68, and Y≥P^(5/3)−P. This proves (L).

Take (V), divide by L, and use (L). A necessary limiting condition is

    (5/3)α ≤ 1 − (1−α)m0 + sqrt(α(1−α)) s0 + o(1).          (A)

The error is uniform because 0≤α≤1. The optimum of this particular fixed-weight scalar inequality is the root α≈0.5723033529 (informational, not needed for proof). For a rational strict margin, ln(5/2) is between .916 and .917, by the first six positive terms of
  log(5/2)=2Σ_{k≥0}(3/7)^(2k+1)/(2k+1)
and tail bounded by 2(3/7)^13/[13(1−(3/7)^2)]. Thus m0>.3832 and s0²<.05668. At a=573/1000,

    d=(5/3)a−1+(1−a)(3832/10000) = 148283/1250000 >0,
    d² − (5668/100000)a(1−a) = 638345303/3125000000000 >0.

This strictly violates (A) at a, with uniform margin. For α≥a, the LHS minus RHS of the limiting inequality is increasing: (5/3−m0)α is increasing and sqrt(α(1−α)) is decreasing for α≥1/2. Therefore

    |S|/M < .573       eventually, uniformly over the stated sector.       (S)
    κ_new = 1000/573 >1.745                                         (K)

The old asymptotic Markov cap |S|/M≤3/5+o(1), κ≥5/3−o(1), is thereby sharpened by a positive constant. This is a bound on the actual ambient smooth support, **not** on the proportion of prime-labeled rows at one isolated height. No PNT in short intervals is used for (S).

Why clip? In the continuous asymptotic weight model w/L=min(t,c), t=log q/L, with 0<c≤1/2, one gets m(c)=c(1+ln(1/(2c))), s(c)^2=c²(1/2+ln(1/(2c))). For a fixed α>1/2 the variance-corrected missing mass (1−α)m(c)−sqrt(α(1−α))s(c) is maximized at c=(1/2)exp(1/2−α/(1−α)); this follows by differentiating (for c<1/2). c=1/5 is chosen for the simple rational strict certificate. The unclipped choice c=1/2 yields only α≈.578228 upper root. No optimality assertion beyond this one-parameter family.

## 3. Thin-span baseline via published short-interval theorems

The preceding relative Fourier note chose the **actual** uniform span U={min t,...,max t} on the odd slot scale t=N/2. Let A=|U|=H/2+1, m=#odd primes≤P, B=(P−1)/2 and M=A+B−1. Label primes by u_i=(i−1)/2 and transform on Z/MZ. Write h=|E|, with no relation assumed between h and H; denote the Fourier transforms of actual indicator sets E_t, U, I by hats. Use the prior exact relative statistic

    rho = max_{a≠0} |Ehat(a)/h − Uhat(a)/A|,
    B0 = M/(A²m²) Σ_{b∈Z/MZ} r0(b)^2,
    r0 = U * reflected I (actual primes).

Since each cyclic difference has one representative over its full span, there is no aliasing; r0 is exactly the overlap prime count on consecutive intervals. The new thin-span bound is, for fixed ε>0 sufficiently small (say ε<1/100),

    B0 − 1 ≪_ε H/P + (loglog P/log P)^2                       (B)

uniformly when P^(2/15+ε) ≤ H ≤ P/4. In particular B0=1+o(1) whenever H=o(P) in this range. This replaces the broad-span PNT comparison, which fails to be uniform as H/P→0.

### Published inputs, proof locations, and scope

1. Guth–Maynard, *New large value estimates for Dirichlet polynomials*, Annals of Mathematics 203 (2026), 623–675, DOI 10.4007/annals.2026.203.2.6 (publisher confirms online publication 1 March 2026: https://annals.math.princeton.edu/2026/203-2/p06), arXiv:2405.20552 (author full-text PDF https://arxiv.org/pdf/2405.20552), Corollary 1.4 printed p.3, proof §13.2 printed pp.50–52. For every fixed ε>0 and Y^({2/15}+ε)≤w≤Y^.99, for integers x∈[Y,2Y] outside a set of size O_ε(Y exp(−(log Y)^(1/4))), one has
       π(x+w)−π(x) = w/log x + O_ε(w exp(−(log x)^(1/4))).
   Constants uniform in w in that range; not a pointwise assertion and not invoked below for arbitrary translations of the actual smooth support. I read the stated corollary and §13.2 argument: reduce via partial summation to Λ, split long intervals using Cauchy, choose δ=Y^(−13/15+ε/2), apply explicit formula with T=δ^(−1)exp(4(log Y)^(1/4)), expand the mean square (13.4), use one-unit zero counts and the zero-density exponent 30/13 with Vinogradov–Korobov zero-free bound. No independent reproof of the major Dirichlet-polynomial theorem 1.1 underlying this input. The published-proof transfer is fully given below (not a reliance on a new unreviewed preprint's claimed theorem for mobile target N).
2. Zaccagnini, *Primes in almost all short intervals*, Acta Arith. 84 (1998), 225–244, Theorem p.225, https://bibliotekanauki.pl/articles/1390756.pdf . With ε(x)=0 in the theorem, uniformly for x^(1/6)≤w≤x,
       ∫_x^{2x}|π(t)−π(t−w)−w/log t|² dt
          ≪ x w²/log² x · (loglog x/log x)².
   This is used only when H>P^.98. The proof's Lemma 1 p.226 reduces to proportional intervals; Lemma 5 p.230 separates common main term and remainder; §5 pp.236–237 completes using θ0=exp(−100(log x)^(2/9)) plus mean/large-value bounds, some detailed estimates referred to Heath-Brown and not independently re-derived here. It is the definite full theorem, not just an almost-all lower bound.
3. Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973),119–134, Theorem 2 eq. (1.12), p.121 (https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), π(x+w)−π(x)≤2w/log w for x>0,w>1. Only this modulus-one case is needed for the small set of exceptional label intervals and endpoints. The bound for x=0 or clipped windows follows by extension to x=1 and length w+1, or via PNT.

### Exact transfer, including discrete endpoints

Translate the t coordinates of U to [0,A−1]. The integer difference b ranges from −B to A−2 inclusive; set x=2(A−1−b)+1=2A−1−2b. Thus x runs over the M odd integers 3,5,...,P+H and with w=2A=H+2,

    r0(b)=#{i odd prime≤P: x−w<i≤x}.

This formula is exact, including both endpoints and x possibly outside [w,P]. On x∈[w+2,P] it is exactly π(x)−π(x−w) because 2 is excluded. By MV (1.12) and the clipped-window convention, r0(b)≪w/log w≪_ε w/L over *all* b (w≥P^(2/15+ε)). Let q0=max(4w/P,L^(−2)). If q0≥1/2 then the trivial bound B0=O_ε(1) from r0≪w/L and m∼P/L already implies (B), adjusting the implied constant: H/P is bounded below eventually. Otherwise discard all x<q0 P and x>P; these account for O(q0 P+H+1) slots, hence give an error in Σ(r0−w/L)^2 bounded by O_ε(P w²/L²·(H/P+L^−2)).

On remaining x∈[q0 P,P], use dyadic blocks [V,2V] (V=P/2^j, the last extends at most a factor 2 below q0P), covering integer points x or x−w as appropriate. All relevant V≥q0P/4≥P/(4L²), and w≤V for large P by the choice q0≥4w/P and, if necessary, using blocks of [x−w] for GM separately or [x] for Zaccagnini. Hence log V≈L and |log V−L|=O(log L); sums over the V cost O(P), not a loss proportional to the number of blocks. More explicitly:
- When H≤P^.98, apply GM Cor.1.4 to s=x−w, where s≥(3/4)q0P and s≤P. Cover by dyads [V,2V], V≥(3/8)q0P, V≤P. Here w≥P^(2/15+ε)≥V^(2/15+ε); w≤P^.98+2≤V^.99 eventually because V≥P/(4L²). Thus on all but O_ε(P exp(−cL^(1/4))) integer s the count differs from w/L by O_ε(w log L/L² +w exp(−cL^(1/4))) (replacement of log s by L). The exceptional contribution is bounded by MV at O_ε(w²/L²) per slot. Summing gives O_ε(P w²/L²·(log L/L)^2) for the interior. The odd x restriction is merely discarding nonnegative squared errors, not assuming equidistribution of exceptions among parities.
- When H>P^.98, use Zaccagnini on x∈[V,2V], V≥q0P/2≥2w and V≤P. Both h-range hypotheses hold. Since w is an integer, π(t)−π(t−w) is constant on each [j,j+1), j integer (endpoint measure zero). Hence the squared difference from w/L at integer j equals its integral over that unit interval; bound this by twice the Zaccagnini error plus twice the integral of |w/log t−w/L|². A cover of [q0P,P+1] by such dyads (add a block at V=P to include the endpoint) costs O(P) and ℓ≥P/(4L²) as above. This gives the same bound after summation. Again restriction to odd slots costs no larger error.

Consequently

    Σ_b (r0(b)−w/L)^2 ≪_ε (P w²/L²)[H/P+(log L/L)^2].

Finally Σ r0=A m, so the exact variance identity is

    B0−1 = M/(A²m²) Σ_b (r0(b)−A m/M)^2
         ≤ M/(A²m²) Σ_b (r0(b)−w/L)^2.

Use M≤P, w=2A and m∼P/L. This proves (B) uniformly. Notice the mean minimization avoids any need for a sharp rate in the ordinary PNT. This is a new actual-prime energy estimate near short spans, not imposing a synthetic reference measure.

## 4. Consequences for the genuine smooth-pair fraction

For any cluster E, let f be the fraction of pairs (N,i) with N in E and i odd prime≤P whose complement N−i is P-smooth (strict cutoff). The prior exact support-energy and relative inequality, by finite Cauchy, Fourier Parseval and a weighted l² triangle inequality, state

    sqrt(max(0, κ f²−1)) ≤ sqrt(B0−1) + rho sqrt(M/m−1)

whenever κ|S|≤M. Use new κ=1000/573 eventually from (S).

Fix ε>0 as above. For every sequence of E in the sector with P^(2/15+ε)≤H=o(P), B0=1+o(1), and M/m=(1/2+o(1))L by PNT. Thus under the *relative* spectral hypothesis

    rho ≤ 1/(10 sqrt L),

we obtain

    f² ≤ (573/1000)(1+1/200+o(1)) < .76²
    f ≤ .76 eventually.

In other words at least 24% of the actual prime-label pairs are nonsmooth under this relative hypothesis. For all-smooth E, instead one must have

    rho sqrt(M/m−1) ≥ sqrt(1000/573−1) − o(1),
    rho ≥ (sqrt(2(1000/573−1))−o(1))/sqrt L,
    sqrt(2(1000/573−1)) >1.22.

This is nontrivial structural concentration relative to the exact span of E, not vacuous absolute concentration. In the prior broad-span regime H≥cP with c>0 fixed and H≤P−1, B0≤4/3+o(1) and M/m≤(1+o(1))L by the parent PNT proof. The same relative hypothesis now gives
    f≤sqrt(.573[1+(sqrt(1/3)+.1)^2])+o(1) < .915
eventually (compare the previous conservative 4% excluded fraction; the sharper consequence now gives at least 8.5% nonsmooth pairs).

### Nonvacuity even for sparse sets

For a span U with A≥P^(2/15+ε)/2, there exist endpoint-containing subsets E_t of cardinality k+2=O(log²P), not just U itself, satisfying rho≤1/(10sqrt L). To see this, choose k=ceil(10000L²) independent uniform samples in U. For each a, their complex phases have mean Uhat(a)/A. The standard exponential-moment bound for independent bounded real summands in [-1,1] gives P(|sample Fourier mean−population mean|>δ)≤4exp(−kδ²/4), by testing real and imaginary parts at δ/sqrt 2. (This is Hoeffding's inequality, see original W. Hoeffding, JASA 58 (1963),13–30, Thm.2; its elementary proof bounds E exp(t(X−EX))≤exp(t²/2) by convexity of exp and optimizing t.) With δ=1/(20sqrt L) and M≤P, the failure union bound is 4P^-5.25. Probability of a repeated sample or either endpoint hit is at most k(k−1)/(2A)+2k/A=o(1). Therefore for all sufficiently large P some sample set is distinct, misses endpoints, and has all Fourier discrepancies≤δ. Adjoining both endpoints changes each averaged coefficient by at most 4/(k+2)≤δ and fixes the exact span. This is a nonvacuity argument about test sets only, **not** evidence that actual exceptional heights are uniform.

## 5. Verification, exact limits, first remaining lock

Companion `wallii-clipped-support-thin-energy-20270102-check.py` uses actual primes, odd complements in the balanced sector, and no fabricated pseudo-rows. It independently checked clipped-factor moments, floor/CRT counts, exact rational constant certificate, smooth factorization, actual prime interval count formula, baseline variance identity/DFT and relative inequality for 30 intervals up to P=500009: 1,356 low-divisor counts, 960 independent pair CRT checks, 120 actual-cluster energy checks, all passed. Finite observed smooth support fraction up to .42822315. The exact mean/variance upper cap sometimes gains nothing at these scales but in these tests gains up to .012959248 over exact mean-only Markov; this does not establish (S), whose proof is the uniform asymptotic estimate. Finite small-P B0 values likewise cannot certify the thin-span limit. No executable Lean here; the abstract inequality (V) and residue-moment algebra (C) are amenable to formalization independently of PNT/GM/Zaccagnini, but we have not kernel-checked the proof.

**First remaining lock:** Actual exceptional heights may be isolated, or extremely sparse and relatively spectrally biased. We have not proved the relative statistic bound for them. Lowering the span from order P to P^(2/15+ε) and improving the ambient density barrier are independent quantitative gains, but neither excludes a singleton. For H below that scale only exact variance and exact baseline remain; no unproved prime-distribution statement was silently extrapolated. M2/M3 remain open, no claim about Lemma Ω. No paid API calls or reruns, no changes to workflow or main.

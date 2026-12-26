# Mur II: unequal-level sieve comparison and adaptive layer-scale deficit threshold

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Mur II / Lemma Ω / deterministic actual composite deficits
- **Status:** proposal; derivation and exact scalar certificates complete, independent review pending. The actual signed deficit cap is open. No resolution of Mur II or Goldbach.
- **Assumptions:** PNT, Mertens (prime harmonic sums and product), Montgomery–Vaughan Brun–Titchmarsh, classical Bombieri–Vinogradov, Jurkat–Richert dimension-one linear sieve (Ford, [Sieve methods notes VII, Theorem LS and (7.3)](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf)). For switched top strip, base Theorem S using Halberstam–Richert, *Sieve Methods*, Theorem 5.7 and its verified singular-series average. No F/FA, AP2/AP3, H++, EH or additional conjectural distribution hypothesis.
- **Dependencies:** [#123](https://github.com/paulbado/Goldbachproof/pull/123) §§1–3 (actual rough counts and bad-family saturation); [#126](https://github.com/paulbado/Goldbachproof/pull/126) §§1–4 (exact simplex symmetry and one-sided tail reduction); [base switched-sieve.md](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/switched-sieve.md), [distribution-profile.md](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/distribution-profile.md). Refines rather than adds to the previous estimates.

## Statement

Let P grow through primes, L=log P, and N even with P^(5/3)<=N<=P^1.667, K=log N/L. BadFamily means every prime factor of every N-ell, ell odd prime<=P, is <=P.

Take retained full dyads (Q,2Q] contained in [P^.5001,P^(1-tau)], t=log Q/L, lambda=1-t-10^(-6), w_Q=sum_(q in dyad prime) log q/q. A rational finite algorithm below defines s(lambda) in {2,2.5,...,9}, and optionally a variable largest factor count J(lambda) in {2,...,20}; all choices are independent of N and P. For u=lambda/s, let B_j(Q) be odd labels ell<=P with exactly j prime factors counted with multiplicity and least prime factor >P^u. Set

    d_j(Q,N)=w_Q |B_j(Q)| -
               sum_(q in dyad prime) log q sum_(ell in B_j(Q)) 1_(q|N-ell).

The new **adaptive layer-scale criterion** uses tau=.0002 and a rational profile selecting J as well as s. On every hypothetical BadFamily for sufficiently large P there exists an active (Q,j) (2<=j<=J(lambda)) such that

    d_j(Q,N) > .20 P w_Q/L.                                  (A)

Only the specified active pairs need be controlled. The sum A_exposure=integral (J(lambda)-1) dlambda is exactly 2.714193192375, hence the mean number of active layers per dyad is <5.44, despite a maximum J of 20. The total active deficit on a BadFamily is >= (.20 A_exposure + .023797480047 - o(1))P > .566P eventually. Thus the local cap d_j(Q,N)<=.20 P w_Q/L uniformly over all even N and active pairs would exclude BadFamily in this band, or a uniform aggregate cap of .566P suffices. The local threshold is about .1386 P/L for a full dyad. It is NOT interchangeable with the per-layer aggregate cap of #126, since the profiles and normalizations differ.

For comparison, the same construction with fixed J gives:

| tau | J | certified necessary coefficient (before o(1)) | strict necessary D_J/P |
|---:|---:|---:|---:|
| .0035 | 10 | >.1872720 | >.187 |
| .0035 | 11 | >.3035509 | >.303 |
| .002 | 12 | >.4232844 | >.423 |
| .001 | 13 | >.4921435 | >.492 |
| .001 | 14 | >.5444499 | >.544 |
| .0005 | 15 | >.5780994 | >.578 |
| .0005 | 16 | >.6047238 | >.604 |
| .0002 | 20 | >.6470827 | >.647 |

Each row defines its own profile. For example a uniform aggregate single-layer cap .041P for all 13 layers j=2..14 on the J=14 profile suffices (13*.041=.533<.544). Nine factor-count layers already suffice for a positive target .187P, in contrast to the 10 layers and .079P of #126, with a different cutoff. The main improvement is (A): lower average layer count with a stronger local threshold, not a claim that the required estimate is now known.

## Proof or derivation

### 1. Compare two DIFFERENT valid sieve levels

For q in a dyad, odd squarefree d composed of primes below z=P^u and d<=D=P^lambda, the actual count in [1,P] with ell odd, d|ell and q|N-ell is P/(2qd)+O(1) by CRT since d<q, uniformly including q|N. The comparison interval of all odd labels in [1,P] has count P/(2d)+O(1), but NO q progression: we may apply its lower sieve at a substantially larger level. For any s' with s'u<=.999 choose D'=P^(s'u). Error sums on actual dyads are O(D Q polylog P)=O(P^(1-10^(-6)) polylog P); on comparison intervals, after weighting w_Q, O(P^.999 polylog P). Both summed over O(L) dyads are o(P), indeed power saving. The upper sieve ratio for actual counts is s and the lower for comparison is s', with uniform Mertens for all cutoffs in a compact positive u interval. Use the upper main term from F(s) and lower from f(s'), with V(z)~2e^(-gamma)/(u L). The lower comparison is valid independently of N, so the **one-sided** discrepancy between actual all-rough counts A_Q and reference M_Q=w_Q times all rough odd labels (including 1) satisfies

    A_Q-M_Q <= (P w_Q/L) [ (2g(s)-2s h(s')/s')/lambda + o(1)],
    g(v)=v F(v)/(2e^gamma), h(v)=v f(v)/(2e^gamma).            (1)

Uniformity is over the finite set of s,s' and fixed positive lambda lower endpoint. The new feature is that the comparison interval can use a larger sieve level even though the actual progression cannot. #123 and #126 used the same two-sided width 2rho(s-1)/lambda; (1) is generally tighter for the signed upper bound we need. There is no claim of a new actual distribution level.

The standard linear-sieve delay equations give g=1 on [1,3], h=0 on [1,2], h'(v)=g(v-1)/(v-1) for v>2, and g'(v)=h(v-1)/(v-1) for v>3. Both g,h are nonnegative and nondecreasing by induction on unit intervals. A completely rational enclosure follows on mesh 1/n: for m>2n the increment of h lies between g((m-n-1)/n)/(m-n) and g((m-n)/n)/(m-n-1). Likewise g for m>3n with h instead. In the companion take n=20000 and recursively upper/lower round to multiples of 10^(-12). This gives rational G_s>=2g(s) and H_k<=2h(k)/k for integer k=2..20. No numerical special-function evaluation is needed.

### 2. Positive convolution bound retaining the simplex constraint

The PNT coefficient b_j(u) for |B_j(Q)|=(b_j(u)+o(1))P/L is the ordered simplex in #126 §1; recall the exact symmetry:

    b_j(u) = 1/(j-1)! integral_(v_i>=u, sum_(i<j) v_i<=1-u)
                                  product_(i<j) dv_i/v_i.   (2)

It follows by averaging all j equivalent eliminated-coordinate integrals using sum v_i=1 and the Jacobian 1 for exchanging the eliminated coordinate. PNT for the last prime, bounded harmonic sums for the others, and vanishing-volume boundary cells give uniform asymptotics for u in a compact positive interval. The prime lower endpoint and repeated primes are negligible as explicitly in #126. The largest possible j is a fixed finite number <=9/(tau-10^(-6)), so no growing-order PNT is required.

Here replace the exponential tilt relaxation by an upper convolution on a linear grid with M=300. Partition each coordinate into [u+k/M,u+(k+1)/M) for k=0,...,M-1. Its harmonic measure is w_k=log((u+(k+1)/M)/(u+k/M)). For n=j-1, any admissible vector in (2) satisfies the necessary floor constraint

    sum_(i=1)^n k_i <= floor(M(1-(n+1)u))=:c_n.

Thus b_(n+1) <= sum_(k<=c_n) [X^k](sum_k w_k X^k)^n/n!. If c_n<0 this coefficient is zero. The upper bound is monotone in decreasing u because the true simplex expands; for all u>=u0 one may simply use the certified upper bound evaluated at u0. No monotonicity of the mesh approximation itself is required.

Compute nonnegative coefficient majorants by convolution divided by n, truncating after c_n at each step: since c_n decreases and all indices are nonnegative, discarded terms cannot reappear in later retained coefficients. Round each coefficient up to a multiple of 10^(-6). Likewise round weights up: for k>=1, with z=(b-a)/(b+a)<=1/3 for a=u+k/M, b=a+1/M, log(b/a)<=2(z+z^3/3+z^5/[5(1-z²)]). For k=0 use range reduction and 20 terms of the atanh series with a geometric remainder. Compute up to n=36. For n>=37 use A=sum of all upper weights and the geometric factorial bound A^37/(37!(1-A/38)) (or zero if 38u>=1). This is a one-sided upper reference tail T_J(u) for sum_(j>=J+1) b_j(u). It is not a pointwise bound on actual tail congruences. NumPy int64 convolutions are exact integer operations: before every multiplication, the product of the two nonnegative total integer coefficient weights is checked <2^62, which bounds all convolution coefficients and their sum and leaves room for upward division. All thresholds are rational comparisons; floating point used for printed values only.

### 3. Finite adaptive optimization of actual deficit

Partition lambda in [tau-10^(-6),.499899] into rational cells [x,y) with y=min(.499899,floor(10^12*1.02*x)/10^12). For each candidate s, set s'=min(20,floor(.999*s/y)); this ensures s' u<=.999 throughout cell. Define the certified positive bound at its left endpoint

    R_s(x,y,J)=max(0,(G_s-s H_(s'))/x) + T_J(x/s).

Each term is a valid upper bound throughout the cell by 1/lambda monotonicity and simplex inclusion. Round the sum up to 10^(-12). For fixed J choose s minimizing R_s (lexicographic tie break as in code). For variable J choose the pair s,J minimizing R_s+.20(J-1), with the fixed deterministic tie break of the companion. At endpoints take the right cell except at the last endpoint. This profile merely chooses which actual deficits to use; it makes no hypothesis about those deficits.

Partition A_Q and M_Q into 1, primes, and composite labels. The label 1 and all omitted primes <=max z cost o(P) over all dyads, because z<=P^(.499899/2) and each label has genuine total log weight <=log N and comparison weight O(L). For the omitted composite tail, reference <=(P w_Q/L)(T_J+o(1)), whereas actual counts are nonnegative. Therefore if Sigma_R denotes the genuine prime-label mass on retained dyads,

    Sigma_R <= M_pi + sum_Q sum_(2<=j<=J(lambda)) d_j(Q,N)
                       + (P/L) sum_Q w_Q R_s(x,y,J) + o(P),
    M_pi=(.5-.0001-tau+o(1))P.                               (3)

The finite piecewise constant choices of s,s',J imply valid Riemann summation with w_Q=log 2+o(1) uniformly and mesh log 2/L. Thus the error term is at most P times the integral of the selected rational upper function (plus o(P)). The algorithm integrates rectangle areas with upward rounding; it does NOT take a continuum infimum over label counts or use N-specific optimization.

For fixed J the certified integrals of R_s are respectively .227407701703, .111128788639, .099921878862, .102861591020, .050555170717, .052640856302, .026016465334, .005046341668 (in the table's order; upper-rounded certificates). For adaptive tau=.0002, c=.20, the exact integral of J-1 is 2.714193192375 and the certified margin after integrating R_s+c(J-1) and adding the endpoint and prime reference budgets is >.023797480047. No cost is charged for inactive (Q,j); they enter only through the one-sided reference tail.

### 4. Uniform saturation and endpoint loss

By #123 §3, for every BadFamily the total weighted distinct-prime large incidence is Sigma_large=(K-.5+o(1))P: saturation of log(N-ell), BV and BT for small primes, and higher prime powers o(P) uniformly since K<2. In detail small powers are controlled by BT and convergence of sum_(q,a>=2) log q/phi(q^a); large powers by P/q^a+1, with rounding O(P^(K/2)L²). Primes dividing N are harmless (only label q for such q). The two omitted strips cost <=[2 log(.5/.4999)+8 tau/(.333(.333-tau))+o(1)]P by BT and base switched Theorem S, and incomplete boundary dyads cost o(P) via BT. These are unconditional upper costs.

Combining (3) with saturation and K>=5/3 gives the necessary deficit per P at least

    7/6 - (.5-.0001-tau) - 2 log(.5/.4999)
        - 8 tau/(.333(.333-tau)) - integral R_s - o(1).      (4)

The rational certificates verify the fixed J table. If each active d_j(Q,N)<=c P w_Q/L, their total is at most (c A_exposure+o(1))P. The adaptive margin proves the contradiction, and alternatively (4) directly gives the asserted aggregate .566P. In fact .20*2.714193192375+.023797480047=.566636118522. All strict bounds leave room for the asymptotic errors.

## First unsupported estimate / gaps

The active deficits on the actual congruences q|N-ell have not been bounded by .20 P w_Q/L, nor their total by .566P. A local upper bound must control signed multiplicative label correlations with the common translated height, not merely the total number of labels or the two-sided sieve width. There is no implication from the local cap to global closure outside this narrow K band. Previous #116/#117 non-arithmetic transport obstructions remain relevant; this proposal changes the reference estimate and the list of necessary local checks, not the arithmetic incidence constraints. No effective P threshold, Lean/Lake unavailable, independent analytic proof review pending. The companion tests 7,020 exact floor-containment instances (not asymptotic theorem verification); all scalar inequalities certified with rational and checked integer arithmetic. No paid API call or rerun; main untouched.

## Quantitative gain (or quantified obstruction)

Use different sieve levels for real congruences and the comparison interval, and preserve the simplex constraint via positive convolution instead of a one-parameter exponential envelope. Nine factor-count layers alone now yield >.187P necessary deficit at one profile; 13 layers give >.544P at another. More importantly the adaptive profile yields a uniform necessary **local** defect >.20 P w_Q/L using only 5.44 active layers per dyad on average, and a joint deficit >.566P on the active pairs. This reduces the number of local product shapes that would need a strong pointwise bound, not the actual difficulty of proving any particular estimate.

## Next action

Attack the actual local defects in the active pairs (Q,j) for the adaptive profile, focusing first on the few layers selected in the broad middle band rather than uniformly all 19 factor-count layers. A proof may also use an aggregate cap .566P (weaker than requiring all individual local caps). Use arithmetic estimates involving the genuine q residue, not a repeated marginal-only parity-blind model. The remaining complementary bands and effectivity have not been closed.

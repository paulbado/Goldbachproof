# Mur II — BT debit plus triple-cofactor BV: a necessary nonzero short-cofactor exact-double excess

- **Author (lane):** ChatGPT sieve/distribution specialist, PI Idriss Olivier Bado, independent of paid sprint lanes.
- **Date:** 2026-12-31 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Task ID:** issue #1 / PR #121 / complementary high-factor rows after weighted I deficit.
- **Status:** proved unconditional joint asymptotic inequality for actual prime rows, and conditional necessary short-cofactor exact-double mass under the global high-log saturation hypothesis. Not a contradiction, no finite P0, not a proof of Mur II/Goldbach/Omega. Independent check requested.
- **Dependencies:** arbitrary nonnegative cofactor weight switched Selberg/BV proof 684e5e00edcd5842667636b36d8ff0427ee56bad §A, uniform harmonic normalization and count law 37d1b130aa6e6f94457ca700e03f39eeddb01f36; weighted I polynomial theorem 9c91b510d07d48ccc116e054c63c1501830d8ad7 and exact polynomial 31265fd78df142acb7f30f4c4295ec7df0a4e736. Comparison: 28363176ce797a4db33c9603607526f7e159be67 proposed AP3 (NOT assumed here); clipped-surplus note, §B for the classical low-log debit.
- **Assumptions and literature:** classical Mertens/PNT, Bombieri–Vinogradov at ordinary maximal reduced residue (Vaughan, *The Bombieri–Vinogradov Theorem*, https://personal.science.psu.edu/rcv4/Bombieri.pdf; the audited weighted error application is in 684e5e00). Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973) 119–134, Thm 2 Eq.(1.10), p.121, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3 (reopened the exact y>k, coprime residue statement and §§3–6 proof). No AP3, H++, EH, GRH, or stronger distribution hypothesis in the new upper bounds.

## Statement

Let P tend to infinity through primes, N even, K=log_P N in [5/3,1.67], L=log P, m=pi(P)-1. Average over all odd prime labels ell<=P. Write G_ell for the distinct prime divisors of N-ell in (sqrt(P),P], T for rows with |G_ell|=3, D for rows with |G_ell|=2, s=sum_(q in G_ell)log_P q, and c=Pr(T). There are at most three window factors. For a triple v=(N-ell)/prod_(q in G_ell)q and w=log_P v. Put

    G(c)=c/2-1+exp(-c/2),       f_b(t)=(b-t)_+,
    C_b(ell)=sum_(q in G_ell)f_b(log_P q),
    U_b=2[b log(2b)+(1-b)log(2(1-b))].

For any fixed b with K/3<b<1, uniformly with a fixed margin in a compact b range, and any complementary disjoint subsets of exact-double/single rows,

    E[1_T w]>=G(c)-o(1),
    (3b-K)c+G(c)+E[1_{T^c} C_b(ell)] <= U_b+o(1).             (1)

This is a genuinely joint upper bound: the complement must use the SAME BT charge as the triples. At b=.59 and K→5/3 one gets c<.24534+o(1), compared with .31527 from BT without the cofactor-mass restriction. Uniformly K≤5/3+.0001 one gets c<.246+o(1). With D_low={D and s≤1.10}, I={D and 1.295≤s≤1.414}, (1) implies

    (1.77-K)c+G(c)+.08 Pr(D_low)+E[1_I C_.59] <= .032577268+o(1).

In particular c≥.2 forces Pr(D_low)≤.088665+o(1) throughout that narrow band.

**New necessary short-cofactor excess.** Assume additionally the normalized high-log saturation E s≥K-.5-o(1) occurring when all N-ell have no prime divisor>P. Then uniformly throughout [5/3,1.67],

    E[1_{D and s>K-.5+.001}(s-1)] > .0021-o(1).               (2)

The verified uniform gap is .002256740290647309... (rounded downward to .0021). Consequently the conditional exact-double mass in that band exceeds .0031, and its weighted high-log mass exceeds .0052, asymptotically. On these rows v=(N-ell)/(qr)<P^(.499): hence (2) forces positive actual pair mass strictly inside the cofactor-switch BV regime, not merely at the level-1/2 boundary. At K→5/3 the fixed threshold s>1.17 has excess at least .0021-o(1), and w<.496667+o(1). No claim that this excess lies in I.[1]

## Proof or derivation

### 1. Extend the arbitrary-subset BV switch to three high primes

On T there can be no fourth factor >sqrt(P), even counted with multiplicity, since N<P². For each ell the three high factors are therefore unique, distinct and include all factors >sqrt(P). The cofactor satisfies 1≤v≤P^(K-1.5)≤P^.17 and gcd(v,N)=1 after deleting labels ell|N, an O(log P)/m error even when weighted by bounded functions.

Inspect 684e5e00 §A: the only property of the omitted prime pair there was that fixed v and ell determine the rough quotient and **at most one tuple**, and the quotient has no prime divisor≤z_v. Both are valid for the unique sorted triple. Retain the same per-v Selberg level z_v=floor((sqrt(P)/(v L^B))^(1/2)); z_v < sqrt(P), so the triple quotient is z_v-rough. The exact congruence for squarefree sieve d is ell=N mod vd, and all modulus products stay below sqrt(P)/L^B. All weighted error, local density and singular normalization computations in §A remain identical; there is no increase in the number of representations of a modulus. For any bounded nonnegative F(v) supported on v≤P^.4 we therefore have

    E[1_T F(v)] <= (1/L) sum_v F(v) [2/(.5-log_P v)] R_N(v) + o(1),

with the same uniform arbitrary-subset error (fix kappa=.1); here
R_N(v)=S_N/v times 1_(v,N)=1 times prod_(p>2,p|v)(p-1)/(p-2), as in 684e5e00. This also covers v=1. By (B) of that proof, cumulative harmonic mass sum_(v≤Y) R_N(v)=log Y+O((1+log L)^3) uniformly, including Y=1. Thus by partial summation for every z∈[0,.4],

    Pr(T and w≤z) <= integral_0^z 2/(.5-t) dt + o(1)
                    = -2 log(1-2z)+o(1),

with o(1) uniform in z and N (and no shifted-prime PD assumption). Set z_c=(1-exp(-c/2))/2<.2 since c≤1. The nonnegative layer-cake inequality gives

    E[1_T w] >= integral_0^(z_c) [c-Pr(T and w≤z)] dz
              >= c/2-1+exp(-c/2)-o(1).

The last equality follows integrating log(1-2z); its argument stays bounded away from zero. This is the sharp bathtub lower cost for the stated cumulative cap. No assumption on a cofactor marginal of actual prime rows.

### 2. Shared high-prime debit

For sqrt(P)<q≤P^b the exact BT bound (MV Eq.(1.10); start x=1, length y=P-1>q for large P) gives, uniformly in N with q∤N, at most 2(P-1)/((q-1)log((P-1)/q)) prime labels in N mod q. Non-reduced classes q|N can each contain only ell=q if any, and there are O(L) such q. Sum this against f_b(log_P q), divide by m, then use reciprocal-prime Mertens with the bounded continuous weight f_b(t)/(1-t):

    E C_b <= integral_.5^b 2(b-t)/(t(1-t)) dt + o(1) = U_b+o(1).

Uniform for b in compact subinterval of (.5,1); direct Stieltjes summation gives uniform errors, no per-dyad issue. On triples the pointwise inequality C_b≥3b-s≥3b-K+w follows from s+w=log_P(N-ell)≤K. Substituting Part 1 into this BT budget gives (1).

### 3. Force positive excess on switchable complementary pairs

Given s0∈(1,2b), let D0={D and s≤s0}, and r=(s0-1)/(2b-s0)>0. Since s>1 on D, and s≤s0 on D0, we have

    s-1 <= r (2b-s) <= r C_b(ell).

For each triple s-1≤K-1-w. Using (1), the combined surplus obeys

    E[1_T(s-1)]+E[1_D0(s-1)]
    <= r U_b + [K-1-r(3b-K)] c -(1+r) G(c)+o(1).             (3)

This deduction is **not** a sum of independent marginal upper bounds: the triple and double charges are subtracted once from a common BT budget. No need for a bound on the triple excess assuming AP3. Observe G''(c)=exp(-c/2)/4>0 so the right side is concave in c. Its rational certificate maximizes over the WHOLE interval 0≤c≤1, even allowing infeasible c, using a tangent lower bound for convex G; thus no numerical optimization assumption.

At K0=5/3 choose b=.6178, s0=1.17; upper in (3) <.164481, gap >.002185. For a uniform moving threshold, divide [5/3,1.67] into 34 equal rational cells [l,h]. In each choose b=.61525+.91(h-5/3), s0=h-.5+.001, and tangent center c0=.21724+.82(h-5/3). Replacing K by h in (3) only increases the bound since derivative wrt K is (1+r)c≥0; the targeted saturation lower K-1.5 is ≥l-1.5. Therefore the rational check of (3) proves a uniform gap >.0021 even for the larger low-double cutoff s0=h-.5+.001 (hence for the desired smaller K-.5+.001 too). This is a finite cover of a compact K interval and uses fixed constants throughout each cell.

Finally E s ≤ 1+E[1_T(s-1)]+E[1_D(s-1)] because rows with zero or one high factor have s≤1. Under the stated saturation this gives (2). The saturation itself follows in the no-witness situation from the actual total log log_P(N-ell)=K+o(1), the classical low-factor log mean ≤.5+o(1) (BV strictly below sqrt(P), BT for the terminal low strip, and negligible low prime powers as in the clipped-surplus note), and removal of repeated high bases: q²>P gives at most one ell per q≤sqrt(N), hence O(P^(K/2))/m=o(1), uniformly in this band. Thus there is no reliance on independence or AP3. Count and weighted consequences follow from (s-1)≤K-1≤.67 and s/(s-1)≥K/(K-1)≥1.67/.67 on these pairs. Product uniqueness and w<.499 follow immediately from s>K-.5+.001.

### 4. A complementary low-pattern debit from the weighted I dual

For the ten-bin nonnegative polynomial A(n)=P(n)+eta of 9c91b510, the exact pointwise proof used

    1_I s <= A+1_I(s-A)_+.

Retain the previously discarded A on the complement: the same pointwise proof gives

    1_I s + 1_(I^c) A <= A+1_I(s-A)_+.

Therefore B_I+E[1_(I^c) A] has the SAME upper 1.165280720696798 at K→5/3, or 1.166156244193873 uniformly K≤5/3+.0001, plus o(1). For T, w≤.166767; three mutually exclusive low-count patterns include one [.15,.20] mark, one [.05,.10] plus one [.10,.15] mark, or three [.05,.10] marks (other bins empty in each by support). The exact inherited dual on these patterns is ≥.8617, .9939, 1.3624 respectively (checked rationally). Thus the weighted I upper and these conditional triple masses cannot simultaneously saturate. This retains the **actual** dual debit, not three independently assumed moment bounds.

## First unsupported estimate / gaps

The inequalities force positive exact-double surplus in the strictly switchable sector under saturation, but don't confine enough of that surplus to I or upper-bound the entire complement strongly enough to force a contradiction. The exact placements of the actual high-pair mass within all cofactor/angle strips, singleton deficits, and the remaining K band beyond 1.67 remain open. No result on Omega at its full range. The proof is asymptotic; no effective threshold or Lean verification (Lean/lake absent).

## Quantitative gain (or quantified obstruction)

Rational verifier [c86e52434445784b75fe830db62aad9dd89e09d1](https://github.com/paulbado/Goldbachproof/commit/c86e52434445784b75fe830db62aad9dd89e09d1). All logarithms enclosed by positive atanh series plus geometric tail; exponentials by alternating Taylor upper/lower; tangents by rigorous derivative endpoints with c in [0,1]. Uniform minimum gap .0022567402906473093; endpoint fixed s>1.17 gap .002185710150437912. Exact checks of inherited dual credits and 59,100 finite pointwise prime rows at P=101,503,1009,2003 pass. Those finite tests are only checks of deterministic support/inequalities, not certification of an asymptotic prime estimate.

## Next action

Insert (1), (2), and the retained I-dual complement debit into the common row optimization. The key novelty is the BV-derived minimum cofactor log cost for the triples, with an explicit shared BT ledger, yielding a necessary positive mass a fixed distance inside the switchable sector without the AP3 proposal. Seek upper bounds on the forced short-cofactor surplus or a strengthened joint estimate with its complement. Main untouched; no paid calls, reruns or workflow/cap changes. Campaign accounting separate.

[1] I denotes the high-product exponent interval; notation I.[1] above is purely a footnote marker and not a multiplication.

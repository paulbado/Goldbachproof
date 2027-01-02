# Mur II — adaptive owner reciprocal budget and large-cofactor genuine wedges

- **PI:** Idriss Olivier Bado. Arithmetic/combinatorial lane, 2027-01-02, 11 UTC cycle.
- **Source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 8b6fbfab4c169676d80ce0e7b0bade13ce5fc36a.
- **Status:** new unconditional finite inequalities; necessary pointwise asymptotic consequences of an actual BadFamily in the stated sector. The analytic estimates are paper proofs using the audited inputs below, not Lean-certified here. No contradiction, no proof of the conjecture and no effective universal starting threshold. Separate from the ordinary-height wedge obstructions and Lemma Ω.
- **Dependencies:** `wallii-actual-robust-multiplicity-20270102.md` §§2–4 (near-total polylog deletion robustness and uniform two-root Selberg cap); `wallii-shared-terminal-local-deficits-20270101.md` §3 (low prime-power log mass); PNT, Mertens first/second theorems. For independent source cross-check, T. Tao, *254A Notes 1*, Theorems 13,15 and Exercise 16, https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/ (log-weighted and reciprocal-prime sums); *254A Notes 4* §2, Lemma 29, Theorem 30, (35)–(36), https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/ (optimal square sieve, bounded weights and interval remainder). Both source pages, exact statements and proof route checked. The uniform moving-singular-factor lower denominator is specifically the prior in-repository derivation; the fixed-local-data interval theorem alone would not justify that uniformity.

## 1. Pointwise statement

Let P tend to infinity through primes, N even, P^(5/3) ≤ N ≤ P^(42/25), K=log(N)/log(P), L=log(P), I the odd prime labels ≤ P, m=|I|~P/L, Q=sqrt(P/2). Let BadFamily mean every N−i (i∈I) is composite with all prime factors < P. Let R=floor(L) and a row be R-robust if every prime power t|N−i has ≥R other labels j∈I with t|N−j.

For β≥0 define W_β(P,N) to count ordered triples of pairwise distinct labels (i,j,k) in I such that i is R-robust and for some two primes Q<q<r<P,

    qr | N−i,  q | N−j,  r | N−k,
    (N−i)/(qr) ≥ P^β.

(For β>0 our lower bounds actually use strict >.) Then for every sufficiently large actual BadFamily, uniformly in N:
    
    W_0 ≥ (1/(16 log²2)−o(1)) m P²/(N L²),              (A)
    W_(27/5000) ≥ 10^(-6) m P^(2.0054)/(N L²),          (B)
    W_(11/2000) ≥ 5·10^(-10) m P^(2.0055)/(N L²).        (C)

In particular at K=42/25 the latter exponents relative to m are .3254 and .3255 (up to L^-2), compared with the previous .006 bound. The small coefficient of (C) is deliberate. Neither (A) nor (B)/(C) claims a global vertex-disjoint triple packing or imposes robustness on the two witnesses. Ordinary wedge abundance is not ruled out; the improved exponent and residual localization are the new targets.

## 2. Exact finite reciprocal owner inequality

For any I of odd labels in [3,P] (primality not needed here), put n_q=|{i∈I:q|N−i}|, c_q=n_q−1. Take a set C of h>0 centers, select two distinct primes q_i<r_i with q_i r_i>P/2 at each center, both dividing N−i, and assume c_(q_i),c_(r_i)≥R≥1. Let H be the set of all selected prime bases. Every selected (i,q) uses a member of that prime's owner fiber; the two selections per center are distinct, so at most n_q selections use q. Put

    x_i = (L/P) q_i c_(q_i),  y_i = (L/P) r_i c_(r_i),  s_i=1/x_i+1/y_i.

Then the exact finite reciprocal budget is

    S:=sum_(i∈C) s_i
      ≤ (P/L) sum_(q∈H) n_q/(q c_q)
      ≤ (1+1/R)(P/L) sum_(q∈H) 1/q.                     (1)

This charges the full owner fiber once, not one reciprocal budget for each chosen center. The identity xy(1/x+1/y)^2 = 4+(x−y)^2/(xy) proves xy≥4/s². Two ordinary Cauchy–Schwarz applications give sum 1/s²≥(sum 1/s)^2/h≥h³/S². Hence

    sum_(i∈C) x_i y_i ≥ 4 h³/S².                         (2)

This algebraic core is independent of any analytic input. Lean-friendly form: 4(card C)^3 ≤ (sum x_i y_i)(sum (1/x_i+1/y_i))², all x_i,y_i>0.

For each i, sets of OTHER (q_i)-owners and (r_i)-owners are disjoint: an overlapping j would satisfy q_i r_i|(i−j), and since this difference is nonzero and even, |i−j|≥2 q_i r_i>P, impossible. Distinct centers and ordered pairs therefore give distinct triples (choose exactly one deterministic q,r pair per center). If q_i r_i≤N/P^β, then count for this center is exactly c_(q_i)c_(r_i) ≥ (P^(2+β)/(N L²))x_i y_i. Combining (1),(2):

    W_β ≥ [P^(2+β)/(N L²)] · 4 h³ /
                        [(1+1/R)(P/L) sum_(q∈H)1/q]^2.    (3)

For actual I and H⊂(Q,P), reciprocal Mertens gives uniformly sum_H1/q ≤ log 2+o(1). No lower prime progression estimate, independent witnesses, or uniform F is required for this transfer.

### The supply of centers in BadFamily

From the previous cycle (A), with B=1, all but o(m) rows are R-robust, uniformly in this compact sector. For a robust row any prime power t has ≥R+1 odd labels in its congruence class and therefore 2Rt≤P−3. If it has ≤1 high prime q>Q, its entire high log mass is at most log P; thus low-prime-power log mass ≥log(N−P)−log P=(K−1−o(1))L. Uniform total low-prime-power log mass ≤(1/2+o(1))P by the cited BV/BT bound (the previous cycle re-derived the ordinary maximal-residue input, so no moving-large-modulus hypothesis). Consequently the number of R-robust double-high centers is at least

    (A(K)−o(1))m,  A(K)=1−1/[2(K−1)] ≥1/4.               (4)

Using β=0, h≥(1/4−o)m in (3) gives (A). The exact coefficient 1/(16 log²2) exceeds .13.

## 3. Tiny residual divisor bound, uniform in the even height

For fixed 0<β<4/25 (far wider than the actual constants used), let E_β(P,N) count labels i∈I for which some distinct primes Q<q<r<P divide N−i and b=(N−i)/(qr)≤P^β. Unlike (4), the following upper bound holds at EVERY even N in the stated balanced sector, no BadFamily hypothesis:

    E_β/m ≤ B_β(K)+o(1),
    B_β(K)=8 integral_(t=0)^β integral_(a=1/2)^((K−t)/2)
                  [1/(a(1−t−a)^2)] da dt.               (5)

The integral is positive throughout the domain and the o(1) is uniform in K∈[5/3,42/25]. This is an upper bound on distinct center labels, by a count of possible representations, not an asserted semiprime asymptotic or pairwise independence.

### 3.1 Two-root square bound with the small denominator marked

Discard i≤P^(1/4) and i|N, at cost O(P^(1/4)+L)=o(m) labels, **not representations**. For every retained representation fix b (1≤b≤P^β) and the lesser prime q (Q<q≤sqrt(N/b)). Then gcd(bq,N)=1, since any common prime would divide the prime i and imply i|N. Also b<q for large P. Count r in the interval with i=N−bqr∈[3,P], r≥q, with both r and i prime and i>P^(1/4). This interval has length ≤X=P/(bq). Write t=log b/L, a=log q/L. Then

    log X=(1−t−a)L,   1−t−a≥ (2−K−β)/2>0,
    X≤sqrt(2P).

Use z=sqrt(X)/L^5. Both prime forms r and N−bqr exceed z. For the square sieve of these forms, local number of roots is 1 when p|Nbq, 2 otherwise; p=2 divides N, and gcd(bq,N)=1 prevents an identically vanishing form. For even M define

    c_M = product_(p|M)(1−1/p)
          product_(p∤M)(p−1)^2/[p(p−2)].

Prior cycle uniform lower on inverse square-sieve quadratic denominator:

    G_M(z)≥ c_M[(log z)^2/2 − O(1+log z)].

Its proof compares product-Bernoulli prime inclusion with M=2 (means g(p)=ν(p)/p, decreasing from 2/p to 1/p) and uses the fixed M=2 convolution against τ(n)/n, with finite absolute second log moment. This yields the uniform c_M factor even with rapidly varying prime divisors of Nbq; the generic fixed-pattern theorem alone would not suffice. With optimized square weights of size ≤1 and CRT error at most ν(d) per squarefree d, remainder is O(z²(1+log z)²) = O(X/L^8). These were proved in prior note §2 and checked against the square-sieve proof of Tao cited above. Applying them here, (b,q) contributes at most

    [8/(1−t−a)^2+o(1)] P/(b q c_(Nbq) L²) + O(P/(bq L^8)),       (6)

uniformly on all these variables. There is no large-modulus prime AP theorem in (6); one sifts the SHORT integer interval in r directly.

### 3.2 Full short harmonic normalization for b down to 1

The previous terminal-band harmonic formula was for lower endpoint A0≫P^(2/3). It cannot simply be invoked here with A0=1. We now extend it uniformly to every real X≥1. Use the squarefree-supported multiplicative function d↦a_N(d), a_N(p)=−1 if p|N and 1/(p−2) if p∤N (p=2 divides N). The old exact identities remain

    1_(gcd(b,N)=1)/(b c_(Nb)) = (1/(b c_N)) sum_(d|b) a_N(d),
    sum_(d≥1) a_N(d)/d = c_N.

The second follows by Euler products: each local factor is 1−1/p if p|N and 1+1/[p(p−2)] if p∤N, the latter equal to (p−1)^2/[p(p−2)]. For clarity, the new absolute estimates are

    c_N^-1 ≪ log L,
    sum |a_N(d)|/d ≪ log L,
    sum |a_N(d)| log d/d ≪ (log L)^2.                    (7)

Indeed primes p|N with p≤L have sum 1/p=loglog L+O(1), sum log p/p=O(log L). For the larger p|N use sum log p≤log N≤(42/25)L, so sum log p/p=O(1) and sum 1/p=O(1/log L). Outside p|N, product local absolute factors 1+1/[p(p−2)] and corresponding logarithmic derivative converge absolutely. The first estimate in (7) follows directly from the local factors of c_N, the second from the absolute Euler product, and the third from differentiating the absolutely convergent Dirichlet series (or expanding log d=sum_{p|d}log p for these squarefree d). Thus no estimates uniform over an unbounded number of exceptional prime factors are being silently assumed.

Writing H_n=sum_{k≤n}1/k, sum the first identity over b≤X and use H_floor(X/d)=log X−log d+O(1) for d≤X. Complete the main log X times sum a_N(d)/d; the tail is bounded in absolute value by sum |a_N(d)|log d/d since log X ≤log d there. The resulting uniform formula is

    sum_(b≤X,gcd(b,N)=1) 1/(b c_(Nb))
       = log X + O((log L)^3)                        (8)

for X≥1. This includes X=1 (the main term is zero but the given error permits the endpoint atom). For X=P^t, t∈[0,β], weighted measure in t, divided by L, therefore converges uniformly on initial intervals to Lebesgue measure. Partial summation yields transfer against any uniformly bounded C^1 function, error O((log L)^3/L).

### 3.3 Weighted prime sum, and assembly

In (6), c_(Nbq)^−1=(1+1/(q−2))c_(Nb)^−1 since q does not divide Nb. The ratio is 1+O(P^−1/2). Dropping q|N exclusions then only increases the positive upper bound. Reciprocal Mertens with partial summation implies, uniformly t∈[0,β], K in the band,

    sum_(Q<q≤sqrt(N/b), q prime) 1/[q(1−t−log q/L)^2]
       = integral_(.5)^((K−t)/2) da/[a(1−t−a)^2] + O(1/L).

The lower endpoint log Q/L=.5−log(2)/(2L) changes integral by O(1/L). All derivatives bounded on the compact domain with positive denominator. This uses the classical second Mertens theorem with remainder O(1/log x); its finite positive interval formula follows by subtracting two initial sums and Abel partial summation. The integral as a function of t has uniformly bounded derivative as well (endpoints vary linearly). Apply (8) to this function to get its integral against dt over [0,β]. Summing main terms in (6) and using m~P/L gives (5). Aggregate remainder O(P/L^7) because sum_{b≤P^β}1/b=O(L), sum_q1/q=O(1). The o(1) in (6) is uniformly multiplied by a normalized O(1) from (8). The discarded small/divisor labels are already o(m). Thus (5) is for a SINGLE height N, not an averaged exceptional-set result.

## 4. Rational constants and localized multiplicity

Take β₁=27/5000=.0054 and β₂=11/2000=.0055. The derivative of B_β(K) in K is the integral of the upper endpoint contribution:
    
    B'_β(K) = 4 integral_0^β 1/[a(1−t−a)^2] dt, a=(K−t)/2,
    B'_β(K) ≤ 16β/[((5/3−β)/2)(2−42/25−β)^2].

This last expression is <1.0712 for β₂ and smaller for β₁; A'(K)=1/[2(K−1)^2]≥1/[2(17/25)^2]>1.0813. These are exact rational comparisons. Hence A−B_β is increasing in K, and its minimum is at K=5/3. We certify B_β(5/3) by exact rational upper quadrature, not a numerical assumption.

Partition t into 128 equal subintervals [t_j,t_(j+1)]. On each use c=1−t_(j+1), b=(5/3−t_j)/2 and fixed a=1/2. The integrand 1/[a'(1−t−a')²] increases with t for every fixed a', and the upper endpoint decreases; consequently the t-bin is bounded by its width times

    G(c,b) = c^(-2) log[b(c−a)/(a(c−b))]
               + c^(-1)[1/(c−b) − 1/(c−a)].

For Rratio=b(c−a)/(a(c−b))>1 set z=(Rratio−1)/(Rratio+1)∈(0,1). The exact bound on log Rratio uses

    log Rratio = 2 sum_(k≥0) z^(2k+1)/(2k+1)
      ≤ 2 sum_(k=0)^15 z^(2k+1)/(2k+1)
             + 2 z^33/[33(1−z²)].

Round each rational upper G upward at 10^(-12), sum the bins and multiply 8β/128. Companion script gives the exact upper caps:

    β₁: 19595208021992541/80000000000000000 < .24495;
    β₂: 7984829387534791/32000000000000000 < .24953.

Thus by (4),(5), uniformly for sufficiently large actual BadFamily, h≥.005m (β₁) and h≥.0004m (β₂) robust double-high centers have NO pair with residual b≤P^β, so any deterministic selected pair has qr<N/P^β. In (3) we have log2+o(1)<=.6932 for sufficiently large P, and P/(mL)→1, so there is room for coefficients 10^(-6) and 5·10^(-10) respectively. The strict margins are certified rationally by log2<.6932 (Taylor polynomial of e^.6932 through degree 10 already exceeds 2):

    4(.005)^3/(.6932)^2 > 10^(-6),
    4(.0004)^3/(.6932)^2 > 5·10^(-10).

This proves (B),(C) with the stated uniform quantifiers.

## 5. Referee limitations and next lock

- The exact finite reciprocal budget improves the earlier uniform R² count without requiring every center to have a large fixed multiplicity. The new parameter is its base-dependent owner load. A finite polynomial check cannot certify the analytic pieces.
- The new small-residual count (5) is purpose-built for the genuine same-center product q r, in contrast to earlier semiprime-modulus BT results for a different angular tail. The full b harmonic range and its c_M cancellation are essential; naive log X averaging with the prior long-interval error would be unjustified.
- These lower bounds on W_β are **not contradictions**. In particular the known ordinary-height internal wedge obstructions already rule out a generic unweighted sparsity argument. A useful next target is a pointwise upper bound on the **large-cofactor weighted wedge mass** or a joint moment/cut constraint coupling (5) to all-row rank coverage. No such bound is obtained here; generic spacing/one-prime upper bounds are insufficient. No implication to Lemma Ω.
- Lean exact core amenable to independent kernel formalization; analytic BV, robustness and square-sieve/harmonic integrals not formally certified here. Local executable not available. No paid calls, workflow changes or main changes.

### Finite diagnostics

Companion `wallii-adaptive-reciprocal-wedges-20270102-check.py` reproduced all exact rational constants, including 128-bin upper certificates and the monotonic derivative margin; additionally tested 2,700 exact local singular-factor identities (ratio of c_N and c_Nb for composite b, with the gcd filter). For 150 sampled even heights at six prime radii P=101,...,4001 in the exact balanced band, tested actual owner fibers and prime-power robustness with R=1,2,3. Across 939 nonempty tested center cohorts: 11,160 center selections (7,440 localized), 181,779 ordered distinct witness pairs. All exact reciprocal/Cauchy inequalities, parity-based disjointness, and integer-power localized count transfers passed. The test uses ordinary genuine rows and does NOT assume or assert an actual BadFamily or test asymptotic constants at such small P.

## 6. Separate counter-obstruction: ordinary heights already have far more localized genuine robust triples

The raw count W_β, even with robustness and a positive polynomial residual cutoff, is still too permissive to serve as a uniform upper target over all N. Here is a new quantitative obstruction, not relying on the conjectural family or its mean.

Let X=P^(5/3) and average over even heights N∈[X,2X]. For sufficiently large P this lies within the required compact K-sector. Use narrower band J={q prime:P^.51≤q≤P^.55}. For each prime label i let k_i be the number of distinct J-primes dividing N−i. For large P we have k_i≤3 since four such primes have product ≥P^2.04>2X. All products of s≤3 such primes are ≤P^1.65<X. For s=2,3, each product d of distinct J-primes divides N−i at fraction 1/d+O(1/X) of the even heights (d odd, CRT exact). Total floor errors divided by m bounded by O(P^(0.55 s)/X)=o(1); repeated-index corrections in the reciprocal-product expansion are o(1) since sum_{q∈J}1/q²=o(1). By Mertens,

    alpha=sum_{q∈J}1/q = log(55/51)+o(1),
    average sum_i binom(k_i,s) = [log(55/51)^s/s!+o(1)]m.

The identity 1_{k_i≥2}=binom(k_i,2)−2 binom(k_i,3) (k_i≤3) gives an average fraction >.0026 for all large P: with u=4/51, u−u²/2<log(55/51)<u, so .075<log(55/51)<.08 and .075²/2−.08³/3>.0026, exact rational inequalities.

Delete centers having any repeated J-prime power q²; average lost labels ≤m sum_{q∈J}(1/q²+O(1/X))=o(m). Any remaining double-high center has N−i=q r b for chosen q,r∈J, q,r distinct, b≤2P^(5/3−1.02)<P^.66, and neither q nor r repeats. Every maximal prime power is thus ≤P^.66, all factors <P, and the row genuinely smooth composite. Its chance of failing robustness with R=floor(L) is not assumed random: at EACH height, by nested owner-set counting from the previous cycle, at most Rπ(P^.66)=o(m) rows can have a power of some base ≤P^.66 and fewer than R other owners. Remove them. Denote the remaining set G_N; every member is a true smooth composite R-robust row (with respect to all I).

We only require witnesses inside G_N. Define Rw=floor(P^.4). For each q∈J, the centers in G_N belonging to a q-fiber of size ≤Rw number ≤Rw. The union of all such centers is bounded by Rwπ(P^.55)=o(m) pointwise. Remove these from the center list, retaining original G_N as the candidate witnesses. Then each surviving center has two distinct q,r∈J with at least Rw OTHER G_N-owners each, disjoint by parity since q r>P/2. The residual obeys
    
    b=(N−i)/(qr) ≥ (P^(5/3)−P)/P^1.1 > P^.55

for sufficiently large P. Thus any β≤.55 qualifies, in particular β₁ and β₂. Center and both witnesses are genuine smooth R-robust rows, and ≥Rw² distinct ordered witness pairs arise per center. Mean surviving center count ≥(.0026−o(1))m, bounded above by m at each height. Therefore for all sufficiently large P, at least a .001 fraction of these even heights has ≥.001m surviving centers (from averaging a variable in [0,m], eventually mean≥.0025m). At each such height

    W_β ≥ .0005 m P^.8  (β≤.55),                        (9)

counting only triples with ALL three rows genuine smooth robust. No BadFamily existence is inferred. Constants are deliberately weak.

This strengthens the older local-wedge count obstruction in a different direction: a uniform unweighted W_β upper of order m P^.3255/L² at K≈5/3, or even m P^(2−K+.0055)/L², fails already on a fixed positive density of ordinary heights. A prospective contradiction must exploit global BadFamily, or use stronger *weighted* joint mass/rank information, not the localized count alone. This does not refute a weighted reciprocal-budget upper at the necessary coefficient nor solve the analytic M2/M3 lock.

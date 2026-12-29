# Wall II: 16 or 32 aggregated pair counts suffice for a uniform Omega saving

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 UTC
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main)
- **Source research commit:** 923a208660b9b4df59e4ac72da8b053470a98207 (PR #121, necessary fine-box quadratic dispersion > .39)
- **Task ID:** issue #1 / Wall II / Lemma Omega / fixed-height coarse pair dispersion
- **Status:** unconditional implication from explicitly weakened *hypothetical* uniform quadratic upper bounds to Lemma Omega in the indicated band, with a certified .0001P saving; unconditional necessary dispersion lower bounds at a bad family. The upper bounds are not established. No claim of closing Wall II or Goldbach.
- **Assumptions:** PNT, reciprocal-prime Mertens; classical Bombieri–Vinogradov and Brun–Titchmarsh for the bad-family implication (as in source 923a208 §1); elementary Selberg upper-bound sieve from the complete finite derivation in source §3; the project's audited H++ in [docs/hooley-large-residue.md §9](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/hooley-large-residue.md), paper Theorem thm:hpp. The use of H++ is explicitly concentrated in the clipped high-factor debit on K<=7/4. No H++ is needed for the upper part of the band; no AP2, AP3, EH, GRH, or unproved moment estimate is invoked in the implication. The new sufficient pointwise upper bound itself is expressly hypothetical.
- **Dependencies:** [923a208, §§1–4](https://github.com/paulbado/Goldbachproof/blob/923a208660b9b4df59e4ac72da8b053470a98207/research/proposals/chatgpt-2026-12-29-wall-II-quadratic-threshold.md), in particular the small-multiplier pair bound uniform in N and delta; [f4a32a0](https://github.com/paulbado/Goldbachproof/blob/f4a32a00016478c5f37c564178c35f21c7425f0e/research/proposals/chatgpt-2026-12-29-wall-II-clipped-surplus.md) for the single-row clipping idea (that note paid an AP3 triple debit; here it is eliminated). [Claude #152](https://github.com/paulbado/Goldbachproof/pull/152), head 8b0f8879f48bed6c44c8d8c172ddee5b610e0067, on the distinct progression-mean route; [API run 52471891072](https://github.com/paulbado/Goldbachproof/actions/runs/52471891072), cycle 16 audit, which proposed a fine-box quadratic benchmark .004m. The new target is on finitely many aggregates rather than O(log^2 P) fine-box discrepancies.

## Statement

Fix 0<epsilon<=1/3. Let P tend to infinity through primes, L=log P, N even, K=log_P N in [5/3,2-epsilon], I={odd primes l<=P}, m=|I|. Write G_l={prime q: sqrt(P)<q<=P, q|N-l}. For all N, not just bad families, define

    T_l = sum_(q in G_l) log_P q,
    Sigma_large(N) = L sum_l T_l.

Use exactly the ordered dyadic pair incidences, reciprocal-prime model, and core of 923a208:

    B_i=(Q_i,2Q_i] intersect (sqrt(P),P], Q_i=2^i sqrt(P),
    A_i=sum_(q in B_i prime) 1/q, H_ij=m A_i A_j,
    J_ij=sum_(l in I) sum_(q in B_i,r in B_j,distinct primes) 1_(qr|N-l),
    C_delta={ij: Q_i Q_j<=N P^(-delta)}.

The model includes diagonal reciprocal products, even though actual pairs are distinct. For the clipped lower band choose h=93/100 when K<=7/4, and otherwise h=1. On the triangle .5<=t,u<=1, t+u<=K use

    W(K,h;t,u) = min(t,h)+min(u,h)-h
                    + (2h/3-(t+u)/2)_+ 1_(t+u<=K-1/2).         (1)

For each box let t_- = log_P Q_i, t_+=min(1,log_P(2Q_i)), and u_-,u_+ similarly. Define the explicit weight envelope

    w_ij=min(1, min(t_+,h)+min(u_+,h)-h
                   + (2h/3-(t_-+u_-)/2)_+ 1_(t_-+u_-<=K-1/2)).

Only nonempty boxes in C_delta enter the statistic. The envelope is nonnegative and dominates the actual kernel there. Use the same envelopes in grouping and in the model integration. For B=16 or 32 assign box ij to group g=ceil(B w_ij), 0<=g<=B; a possible zero-weight group can be dropped. Let H_g,J_g be the sums of H_ij,J_ij over that group. Set

    V_B^+(N)= (1/m) sum_(g=1..B,H_g>0) (J_g-H_g)_+^2/H_g.
    V_0^+(N)= (1/m) sum_(core,H_ij>0) (J_ij-H_ij)_+^2/H_ij.

The last is the fine-box statistic of 923a208. The subscript 0 means no grouping, not a group of weight zero.

**Theorem (uniform implication).** There is delta_0(epsilon)>0 such that, for any fixed 0<delta<=delta_0(epsilon), all sufficiently large P and every such even N, EACH of the following three inequalities alone suffices:

    V_0^+(N)<=.60,     V_16^+(N)<=.48,     V_32^+(N)<=.54.        (2)

The conclusion is the quantitative, pointwise Lemma Omega inequality

    Sigma_large(N) <= (K-1/2-.0001) P.                           (3)

In particular, an actual bad family in this band has V_0^+>.60, V_16^+>.48, and V_32^+>.54 for large P. Unlike an average over heights, (2) is a *single-height* sufficient condition for (3). It is not proved that (2) holds uniformly in N. The theorem is stronger than merely disproving bad families conditional on (2): (3) applies to every N satisfying (2), with no assumption on the prime factors >P.

Grouping is a genuine relaxation:

    V_B^+ <= V_0^+,   and V_16^+ <= V_32^+                       (4)

(the 32 groups refine the 16 groups). Compared with the preceding .39 fine-box target, .48 on only 16 nonzero aggregates or .54 on only 32 nonzero aggregates is sufficient; the full fine-box target also rises to .60. No new pointwise upper bound is asserted.

## Proof or derivation

### 1. Clipped pair insurance with no triple term

Every row has at most three distinct primes in G_l because N<P^2. Set U_l=sum_(q in G_l) min(log_P q,h) and D_l=T_l-U_l. If r=|G_l|<=1, U_l<=h. If r=2, the sum of the base part of (1) over its sole pair equals U_l-h. If r=3, write the exponents t1,t2,t3. Every pair sum <=K-.5, because the third factor is >sqrt(P). Furthermore each t_i<K-1, and in the clipped band h=.93>=K-1, so none of the three t_i is clipped; this also holds for h=1 in the rest of the band. For a triple, the insured weight of each pair is at least (t_i+t_j)/2-h/3, because max(a,a+b) >= a+b for any real b. Summed over three pairs this is U_l-h. Hence, for EVERY N in the band, with or without >P witnesses,

    T_l <= h + D_l + sum_(q<r in G_l) W(K,h;log_P q,log_P r).    (5)

There is no AP3 input. The kernel is between 0 and 1: the base is nonnegative since t,u>=.5 and h<=1, and at an activated pair t,u<=K-1<=h so the alternative value is (t+u)/2-h/3; both base and alternative are <=1. This verifies the claimed envelope, using constant one as an additional upper bound. The model integral below uses the exact kernel (1), not an unproved equality of a triple model and an actual triple count.

### 2. Uniform high-factor clipping debit

For K<=7/4 the audited H++ profile on any compact subinterval [.93,1-xi] (fixed xi>0) states

    sum_(Q<q<=2Q prime) log q n_N(q)
        <= (12/(5-K-2t)+o(1)) P log 2/L,     Q=P^t.

Use a fixed small slack below its allowable level (5-K-2t)/6 and then let the slack decrease; the exponents are uniformly separated from zero for this compact interval and K in [5/3,7/4]. The proof of §9 H++ uses only such uniform power margins on compact ranges. Partial summation, equivalently dyadic Riemann sums, with the factor (t-h)/t converting the log q mass to the normalized excess D_l gives

    (1/m) sum_l sum_(P^h<q<=P^(1-xi),q|N-l) (log_P q-h)
      <= integral_h^(1-xi) 12(t-h)/(t(5-K-2t)) dt + o(1).

The constants in the little-o can depend on the fixed xi. One must NOT simply integrate H++ up to t=1 with an error uniform there: its diagonal power margin degenerates. We supply a direct endpoint bound next, using only the already derived finite Selberg weights of 923a208 §3. This also bypasses any need for the exact coefficient of the switched-sieve Theorem S.

For q>P^(1-xi), set v=(N-l)/q, so (N-P)/P<=v<=N/P^(1-xi). Take 0<xi<=1/32 and z=P^(1/32). Discard l<=z or l|N, costing O(z+L) incidences (at most three per row). For the rest gcd(v,N)=1. Fix v. The possible q belong to an interval of length P/v on which both q and N-vq must be primes exceeding z. Over odd primes s<=z there are two excluded roots except s|vN when there is one; no identically zero form since gcd(v,N)=1. The finite Selberg argument of 923a208 §3, with f(d)=prod rho(s)/s, g(d)=prod rho(s)/(s-rho(s)), and optimal denominator G=sum_(d<=z odd squarefree)g(d), gives exactly the same estimate as its equation (5) with no r-factor:

    #q << P/(v L^2) (N/phi(N))(v/phi(v)) + O(z^2(1+L)^10).

For clarity, the denominator for all-two roots has order at least log^2 z; replacing roots at primes dividing vN loses at most C(N/phi(N))(v/phi(v)), since the local comparison is 1+2/(s(s-2)) after multiplying by 1-1/s. The weights are bounded by 3^omega(d), giving the stated error. All constants here are absolute because the sifting exponent is fixed. Summed error is O(P^(K-1+xi+2/32)(1+L)^10)=o(m) uniformly in K<=7/4. Let A=(N-P)/P-1 and B'=N/P^(1-xi). Then A>=P^(2/3)/2 for P large and log(B'/A)=xi L+o(1). We need, with c_N=phi(N)/N,

    sum_(A<v<=B',(v,N)=1) 1/phi(v) << c_N (xi L+o(1)) + O(P^(-c))

for some fixed c>0 (or equivalently with o(c_N) absorbed). Here is a direct uniform justification rather than using a long harmonic sum that loses loglog N. By inclusion-exclusion, counting n<=x coprime to N gives c_N x+O(2^omega(N)); partial summation gives

    sum_(a<n<=b,(n,N)=1) 1/n = c_N log(b/a)+O(2^omega(N)/a),
    b>=a>=1.

Expand v/phi(v)=sum_(d|v)mu^2(d)/phi(d). For d<=sqrt(A), apply this identity with a=A/d,b=B'/d, and sum with weight mu^2(d)/(d phi(d)); the main factor c_N log(B'/A) is multiplied by an absolutely convergent series. Its error is at most 2^omega(N)/A times sum_(d<=sqrt(A))1/phi(d), even bounding the latter by sqrt(A) yields P^(-1/3+o(1)). For d>sqrt(A) use the unrestricted harmonic bound 1+log B' and sum 1/(d phi(d))=O(A^(-1/2+o(1))) on that tail. All estimates are uniform: 2^omega(N)=P^o(1) and c_N>=2^(-omega(N))=P^(-o(1)). This proves the desired endpoint cancellation of N/phi(N). Thus the endpoint count divided by m is O(xi)+o(1), uniformly in N, and its excess log weight is <=1. Let xi down to zero after P tends to infinity; we obtain, uniformly in K<=7/4,

    (1/m) sum_l D_l <= U(K,h)+o(1),
    U(K,h)=integral_h^1 12(t-h)/(t(5-K-2t)) dt.                 (6)

For the rest of the band h=1 gives D_l=0 identically and define U=0. This endpoint proof is independent of the previous theorem S clipping audit. As in 923a208, little-o statements are asymptotic and not explicit thresholds.

### 3. Compression of the one-sided dispersion

The actual number of unordered pairs outside C_delta is at most the number with qr>N P^(-delta). The proof of 923a208 §3 applies to EVERY N: at most three high distinct factors per row always holds, and its switch to v=(N-l)/(qr), coprime harmonic cancellation and finite upper sieve never assume that no factors >P exist. Consequently, for 0<delta<=epsilon/8,

    (1/m) sum_l # {unordered high pairs in noncore boxes}
          <= C_epsilon delta+o_epsilon(1),                    (7)

with a constant independent of N,delta, for fixed epsilon, as P tends to infinity. The kernel is <=1 so this also controls the discarded weighted score.

For B>0, set a_g=g/B for each group g>0; the zero-weight group contributes nothing. Define M_j=(1/(2m)) sum_g H_g a_g^j, j=1,2. For B=0 set M_j=(1/(2m))sum_core H_ij w_ij^j directly. By (5), (6), (7), ordered-to-unordered factor 1/2, and Cauchy–Schwarz with nonnegative weights,

    (1/m) sum_l T_l <= h+U+M_1+sqrt((V_B^+/2) M_2)
                              + C_epsilon delta+o(1).          (8)

Indeed J_g<=H_g+(J_g-H_g)_+, and if H_g=0 then J_g=0. No negative deviation is charged. Moreover, for each group,

    (sum_(ij in group)(J_ij-H_ij))_+^2 / sum_(ij in group)H_ij
       <= sum_(ij in group,H_ij>0) (J_ij-H_ij)_+^2/H_ij,

again by Cauchy–Schwarz after replacing the positive part of the sum by the sum of the positive parts. Summation proves (4), including nested 16/32 groups (ceil(16w)=ceil(ceil(32w)/2)). The grouping is free to vary with P,N; once the kernel is defined it is completely deterministic. No uniformity over arbitrary grouping is being assumed.

Define R_B(x)=ceil(Bx)/B for B>0 and R_0(x)=x. The model upper bound, uniformly for K within either closed band with its designated h, is

    M_j <= I_j(K,h,B)+o(1),
    I_j(K,h,B)=(1/2) integral_(.5<=t,u<=1,t+u<=K)
                    R_B(W(K,h;t,u))^j dt du/(tu).               (9)

To prove this, use reciprocal-prime Mertens: sum_(q high) (1/q) delta_(log_P q) tends weakly on [.5,1] to dt/t. The dyadic boxes have exponent mesh O(1/L). For fixed delta>0 the whole core lies in the displayed triangle eventually (4 P^(-delta)<1), so extending to the full triangle gives an upper bound. The explicit envelopes converge uniformly to W away from a shrinking neighborhood of t+u=K-.5; rounding alters the integrand only near the level lines W=g/B. These are finitely many straight segments on each linear piece, except possibly a constant plateau when both variables are clipped. That plateau is absent on the triangle because 2h>K in the clipped band; in the upper band there is no clipping. The bounded density dt du/(tu) gives arbitrarily small mass to fixed narrow strips around all these lines, uniformly as the lines move with K. More formally partition into a fixed fine exponent mesh, enclose all intersecting strips by cells and apply Mertens on the finite mesh, then shrink the mesh. This proves uniformity including the boundary and the ceiling jumps. The discontinuous choice of h at 7/4 is handled by using the two closed ranges separately (the upper-band calculation is valid there with h=1, although the final choice at 7/4 uses .93). The diagonal model terms affect no limit: the line t=u has measure zero, as do the endpoint and clipping lines.

### 4. Rigorous numerical gap on the full band

Let D(K,h,B)=K-.5-h-U-I_1. We certify

    D(K,h,B)^2 - (c_B/2) I_2(K,h,B) > .00018,  D>0,          (10)
    c_0=.60, c_16=.48, c_32=.54,

uniformly in both bands. The following numbers at the two lower endpoints are rational enclosures (margins rounded down for presentation). The upper bounds for I_j and U are computed without unproved quadrature assumptions.

| K | h | B | I1 upper | I2 upper | U upper | D lower | margin lower |
|---|---|---|---|---|---|---|---|
| 5/3 | .93 | 0 | .094051243 | .047411267 | .021829053 | .120786371 | .00036596 |
| 5/3 | .93 | 16 | .100549417 | .053634160 | .021829053 | .114288197 | .00018959 |
| 5/3 | .93 | 32 | .097240667 | .050414146 | .021829053 | .117596947 | .00021722 |
| 7/4 | 1 | 0 | .094968739 | .045667514 | 0 | .155031261 | .01033443 |
| 7/4 | 1 | 16 | .101998466 | .051890003 | 0 | .148001534 | .00945085 |
| 7/4 | 1 | 32 | .098441140 | .048694215 | 0 | .151558860 | .00982265 |

See the companion for exact arithmetic. Its square grid has n=2400 intervals per coordinate, lower edge (n+i)/(2n), upper edge (n+i+1)/(2n). Include all cells whose lower sum <=K; bound the base at upper edges and the insurance correction at the lower sum (only if it is <=K-.5). Bound density by its lower-coordinate reciprocal product. For unrounded weights use the resulting rational upper envelope; otherwise round it UP to the indicated group mesh. Every cell contribution is rounded upward to 10^(-16), with the factor 1/2 handled by symmetry. The use of cells crossing the triangle or jump only enlarges the integral. U is bounded by rational interval rectangles with the numerator at the right endpoint and positive denominator lower bounds.

For completeness uniformity beyond the two checked endpoints follows from explicit Lipschitz bounds in K, not from sampling K. Integrating along a line t+u=s in the ordered half-square has density

    rho(s)=log R(s)/s,  R(s)=2s-1 for 1<=s<=3/2,
                                  R(s)=1/(s-1) for 3/2<=s<=2.

For any change in K within the lower band, measure change is in the moving upper strip near s=K, and the insurance change in the strip near s=K-.5. The strips are disjoint over the whole lower band. Write alpha<=1/16 for the maximum rounding error (alpha=0 for B=0). On s in [5/3,7/4] the rounded base weight is <=.82+1/16, density <=.41/(5/3) since log(3/2)<.41. On the insurance strip s in [7/6,5/4], the rounded jump is <=2h/3-7/12+1/16, both values <=.32+1/16, density <=.41/(7/6). Thus (almost everywhere, or as difference quotients),

    0<=I_1'<.28,  0<=I_2'<.25,
    0<=U'<=12(1-h)^2/[2h(5-7/4-2)^2]<.021.

Here the bound on the difference of squares is the jump times twice the maximum value. Therefore D'>=.699 and D>.11 in this band. For the upper band start at K=7/4, h=1. The top strip has rounded weight <=1 and density <=.41/(7/4); the insurance strip has a nonzero difference only for 5/4<=s<=4/3 and its rounded jump is <=1/24+1/16, density <=.52/(5/4) (log(5/3)<.52). Consequently

    0<=I_1'<.29, 0<=I_2'<.33, D'>=.71, D>.12.

All these inequalities are checked rationally by the companion, including log majorants by the atanh series. They imply in the lower band that the derivative of D^2-(c_B/2)I_2 is at least 2*.11*.699-.30*.25>0; in the upper band it is at least 2*.12*.71-.30*.33>0. Absolute continuity in each band follows from the strip difference bounds. This proves (10) uniformly, allowing for the jump in h by separate endpoint tests.

Since 0<D<=.5 and I_2<.25 (kernel after rounding <=1 and total model half-square mass (log 2)^2/2<.25), we have D+sqrt(c_B I_2/2)<1. Dividing (10) by this denominator gives

    K-.5-h-U-I_1-sqrt(c_B I_2/2) > .00018                     (11)

for all K. In (8) suppose any one condition (2). Choose delta_0(epsilon)<=epsilon/8 so C_epsilon delta_0<.00003; for each fixed delta in this range take P large so the remaining uniform o(1) in (8),(9) is <.00003. Using (11),

    (1/m) sum_l T_l <= K-.5-.00012.

Multiplying by mL=P(1+o(1)) and retaining .00002 for normalization gives (3). Finally, a bad family has mean high distinct-prime mass >=K-.5-o(1) by 923a208 §1, which contradicts (3). This last implication is the only place where small-prime BV/BT mass and the bad-family hypothesis are used. The proof of (3) itself does not require them.

## First unsupported estimate / gaps

Prove one of the inequalities (2) uniformly at fixed N on the actual prime labels, for some sufficiently small fixed delta>0. In the 16-group version, only 16 nonnegative aggregated discrepancies are charged. In the 32-group version a uniform cap J_g<=2.05 H_g for all positive-weight groups already suffices, since (1.05)^2 sum H_g/m <= (1.05)^2(log 2+o(1))^2 < .54. This is a cap for aggregated weights, NOT for every original dyadic box. A large discrepancy in one original box can be canceled by deficits in other boxes in the same group, so simultaneous individual estimates are no longer required. Even these aggregated pointwise estimates are not known from the existing progression means or separate box capacities. One-sided quadratic contraction (4) has the direction shown: it cannot transfer an upper bound for coarse groups into an upper bound for fine boxes; such a transfer is unnecessary here.

The sufficient thresholds are asymptotic, with an unspecified delta_0 and P_0. Numerical failures of the bound at small P do not refute it for sufficiently large P. One still needs all other height bands, effectivity, rank-reduction checks and the wall-to-Goldbach dependencies. No statement is made that finite numerical confirmation, CI or another model confirms the open uniform estimate.

## Quantitative gain (or quantified obstruction)

- The fine-box sufficient budget rises .39 -> .60 (about 54%); the 16-group budget .48 and 32-group budget .54 are separately sufficient. The latter are also substantially weaker structurally: O(L^2) fine discrepancies become at most 16 or 32 aggregate discrepancies, and Jensen/Cauchy contraction gives an unconditional comparison in the useful direction.
- Conditional on any such upper bound the result is directly Lemma Omega with uniform saving .0001P for every height in the band, rather than only a bad-family contradiction. Actual unconditional marked-sieve cost records are not changed.
- The key gain over the previous clipped argument is keeping its H++ debit but insuring triple rows within the pair kernel, hence no AP3 is paid. The new compression is exact for the quadratic statistic, with a certified rounding allowance. The endpoint switch justifies the debit without treating the H++ diagonal error as uniform as t approaches 1.
- Certificate: exact integer/rational grid bounds, 42,609 exact rowwise grid tests, 500 exact random grouping-contraction tests. In exploratory actual arithmetic checks, 512 deterministic even heights for each P=101,503,1009,5003,10007,20011 (3072 total), near K=5/3,12/7,7/4,1.85, used delta=.01 (not certified <=delta_0). No bad family found in those samples. Maxima of the finite 16/32-group statistics were respectively 2.019/2.019, 1.908/2.031, .540/.675, .645/.649, .516/.517, .329/.329 (rounded upward to .001). In particular the upper targets can fail at finite P even on nonbad heights; at P=20011 they held on all sampled heights. Selection is neither exhaustive nor a probabilistic proof; the finite P grids use the same envelope and ordered pair convention. The key grid bounds and row/group algebra do not rely on floating-point calculations.
- Lean/lake were absent locally; no Lean verification is claimed. Source 923a208's GitHub Build & verify run [52490247923](https://github.com/paulbado/Goldbachproof/actions/runs/52490247923) completed successfully. This is not verification of the analytic inequalities in this note.

## Next action

Use the coarse groups for a genuine fixed-height **signed** dispersion analysis. In each group the dyadic pair counts are interchangeable in the aggregate: do not take absolute values on individual boxes before combining them. A concrete test is to bound the 32 grouped signed remainders on the whole core by the weighted positive-square budget, or the simple sufficient aggregate multiplier condition just stated, while keeping the true prime labels. Exploit the group shape (linear restrictions on clipped log-exponents) when switching to the larger prime and cofactor. In doing so distinguish any height-average conclusion from a bound uniform at a potential exceptional height. If only a subrange of grouped remainders is controlled, charge the rest quantitatively to the new budget.

Repository audit in this cycle: main 6ecb2d8; #121 source 923a208; latest issue #1 (96 comments, last 2026-12-29 08:16:31 UTC) and #152 audit read; no later Claude head. Latest bounded API workflow [52471891072](https://github.com/paulbado/Goldbachproof/actions/runs/52471891072) succeeded, accessible proposal and audit JSON both completed, estimated aggregate $1.640718, no new paid work or rerun. No observed abnormal consumption in the accessible reports; no live organization billing balance inferred. No modification or merge of main.

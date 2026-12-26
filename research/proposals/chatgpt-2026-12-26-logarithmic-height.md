# Mur II: a logarithmic-height switching estimate and a signed near-full-level criterion

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / complementary band K approaching 1 / uniform deterministic discrepancy
- **Status:** proposed proof of unconditional necessary quantitative bounds for BadFamily, and conditional exclusion on a new logarithmic-height band. No pointwise upper bound for the remaining signed discrepancy, no Wall II closure.
- **Assumptions:** PNT, prime Mertens including sum_{p<=x} log(p)/p=log x+O(1), Montgomery–Vaughan Brun–Titchmarsh, elementary Selberg square (derived below), and Halberstam–Richert, *Sieve Methods*, Th. 5.7, as reproduced precisely in Myers, [A generalised Kummer's conjecture, Lemma 5.4, p. 466](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B5F33B0C0018EE73E9BEC558DB5732CC/S0017089510000340a.pdf/a-generalised-kummers-conjecture.pdf#page=14), checked 2026-12-26. Optional removal of low prime moduli uses ordinary BV strictly below level 1/2. No conjectural input in the necessary bound; the new near-full signed inequality is an OPEN additional hypothesis for exclusion.
- **Dependencies:** [Theorem S, docs/switched-sieve.md §1](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/switched-sieve.md) (switching and exact singular series); [WilliamsonMurII.lean](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/Goldbach/WilliamsonMurII.lean) (BadFamily); [cycle 11 audit](https://github.com/paulbado/Goldbachproof/actions/runs/51984517752), artifact 17927016308, §4 (fixed compact bands, explicitly leaves K-1→0 uncovered). Here we replace the polynomial cofactor lower bound and the exponential-in-omega(N) error of Theorem S. We do not infer this result from ordinary fixed-level EH.

## Statement

Let P grow through primes, L=log P, m=pi(P)-1, and N>P even. Write H=N/P. Fix constants A>0, C>70/27, 0<gamma<1. Work uniformly in

    P L^C <= N <= P^(1+gamma),     D=P/L^A,
    kappa_C = 27 C/(27 C-70).

For each prime q put n_N(q)=#{odd primes ell<=P: q|N-ell}. The following top estimate is unconditional, without a restricted-support hypothesis:

    sum_(D<q<=P prime) log(q)n_N(q)
      <= [8 A kappa_C/(1-gamma)^2+o(1)] m log L.              (1)

It is a log-scale estimate valid even when K=log_P N tends to 1. Define the actual signed discrepancy

    E_D(N)=sum_(q<=D prime, q not dividing N)
                 log(q)[n_N(q)-m/(q-1)].

Every BadFamily in the band necessarily satisfies

    E_D(N)/m >= log H -
         [8 kappa_C/(1-gamma)^2 - 1] A log L - o(log L).    (2)

The estimate holds at every such height, not almost all. For gamma=.01 the exact rational comparisons below give the following sufficient additional *pointwise* inequalities for exclusion. Each row uses its own A,C and requires E_D <= eta m log L for all surviving heights.

| A (cutoff P/L^A) | C (lower height P L^C) | certified lower bound for E_D/(m log L) on BadFamily | sufficient eta |
|---:|---:|---:|---:|
| 1 | 14 | 4.98-o(1) | 4 |
| 2 | 22 | 5.49-o(1) | 5 |
| 5 | 45 | 6.69-o(1) | 6 |
| 10 | 80 | 5.64-o(1) | 5 |
| 20 | 155 | 8.97-o(1) | 8 |

All five rows therefore admit a fixed positive asymptotic margin. For example an upper bound of only 5 m log L at D=P/L^10 suffices on [P L^80,P^1.01]. This reaches K=1+80 log log P/log P, outside every fixed positive gap K-1 used in cycle 11.

There is also an obstruction to naively asserting S_N(x)~x (the switched singular-series mean) for arbitrary sublogarithmic cofactor scales: for any fixed c>0 there exist prime ranks P and even heights N with H asymptotic to (log log P)^c/4 such that

    (1/H) sum_(H<b<=2H, (b,2N)=1) S_N(b) → infinity,

where S_N(b) here denotes the two-linear-form singular factor defined in §1, not the cumulative sum. This is an obstruction to a uniform singular-series averaging *method*, not a counterexample to an arithmetic prime-pair upper bound.

## Proof or derivation

### 1. Switch to integer cofactors, retaining the actual common height

For each prime q in (D,P] with q|N-ell, write N-ell=bq. Then b is odd in [H-1,H L^A]. Rows with ell|N can be deleted at O(L) logarithmic cost per row, and there are O(L) such rows. In particular all remaining b are coprime to 2N. For fixed b bound the set of q for which q and N-bq are both positive primes and 3<=N-bq<=P. The interval can be enlarged to (N/b-P/b,N/b], of length Y=P/b, with upper endpoint >=Y since N>P. The forms have determinant product -bN≠0. Their two roots coincide at primes dividing N; if a prime divides b, but not N, there is just the root q=0. At p=2 there is just one root as N is even and b odd. All local root counts are <p. Thus the singular factor is

    S_N(b)=2 C_2 h(N) sum_(d|b) g(d),    for (b,2N)=1,
    C_2=product_(p>2)(1-1/(p-1)^2),
    h(N)=product_(2<p|N)(p-1)/(p-2),
    g(d)=mu(d)^2 product_(p|d) 1/(p-2) for d odd, zero otherwise.

Theorem 5.7 as reproduced in Myers Lemma 5.4 has coefficient 2^2·2!=8 and relative error O((log log(3Y)+log log(3bN))/log Y). It permits these integer coefficients, including the negative coefficient -b, and this interval. We have Y>=P^(1-gamma)/L^A and bN<=P^(1+2gamma)L^A, so the error is O_(A,gamma)(log L/L)=o(1), uniformly, including when H is only polylogarithmic. Weighting by log q<=L gives

    T <= (8+o(1)) LP sum_(H-1<=b<=H L^A, (b,2N)=1)
                                  S_N(b)/(b log²(P/b)) + O(L²).

We must average S_N(b) over actual b on a potentially short scale while controlling N-dependent factors.

### 2. New uniform cofactor singular-series upper estimate at polylogarithmic scale

Put W=L^(21/20), R=product_(p|2N, p<=W) p, V_R=product_(p|R)(1-1/p), V_N=phi(2N)/(2N). Since log N<= (1+gamma)L,

    sum_(p|2N,p>W) 1/p << L/W=o(1),   V_R=(1+o(1))V_N.

Also h(N)<<log L by the prime Mertens product through W, the convergent ratio of (p-1)/(p-2) to (1-1/p)^(-1), and this same tail estimate. Uniformly let x>=L^C/2, x<=P^(2+gamma) (only polynomial x is needed). For real Y>=x^.9 put z=Y^(9/20). Sifting the integers up to Y by primes dividing R gives, with G(z)=sum_(a<z,a|R) 1/phi(a),

    #{n<=Y:(n,2N)=1} <= #{n<=Y:(n,R)=1}
        <= Y/G(z) + O(z²(log log(3z))²).                     (3)

For completeness choose real coefficients lambda_a on a<z, a|R with lambda_1=1; the nonnegative square of sum_(a|n) lambda_a majorizes the indicator. Its main quadratic form is sum_(a,b) lambda_a lambda_b/[a,b] = sum_j phi(j)(sum_(j|a)lambda_a/a)^2. Setting the inner sums equal to mu(j)/(phi(j)G(z)) attains 1/G(z), by inversion. This yields |lambda_a|<=a/phi(a), since sum_(a|j,j<z,j|R) 1/phi(j)<=G(z)/phi(a). The integer interval errors are at most (sum|lambda_a|)^2, bounded as displayed by the elementary Mertens estimate a/phi(a)<<log log(3a). Thus (3) requires no distribution input.

The full sum over a|R equals 1/V_R. Under its normalized weights 1/phi(a), each prime factor p is present with probability 1/p. The expected log a is at most sum_(p<=W) log p/p = (21/20) log L + O(1). Markov's inequality therefore gives

    G(z) >= V_R^(-1) [1 - ((21/20) log L+O(1))/log z].

Since z=Y^.45, Y>=x^.9, log x>=C log L-O(1), the bracket is >=1-70/(27 C)-o(1), positive by assumption. The error in (3) is o(Y V_N) uniformly: V_N is bounded below by a constant/log L for these N, and Y>= (L^C/2)^.9, so Y^(-.1)(log log(3Y))² log L tends to zero uniformly for such Y. Consequently

    #{n<=Y:(n,2N)=1} <= (kappa_C+o(1)) Y V_N,              (4)

on the stated range. The bound is **one-sided** and is not an asymptotic for all coprime integers at polylogarithmic lengths.

Define the cumulative sum S(x)=sum_(b<=x,(b,2N)=1) S_N(b). By the exact formula in §1,

    S(x)=2 C_2 h(N) sum_(d<=x,(d,2N)=1) 
                        g(d) #{n<=x/d:(n,2N)=1}.

For d<=x^.1 use (4). For larger d use the trivial <=x/d. For squarefree odd d, g(d)<<d^(-3/4) (each large prime p satisfies 1/(p-2)<=p^(-3/4), and finitely many smaller primes are absorbed in a constant). Hence the contribution of large d is O(x h(N) x^(-3/40))=o(x), uniformly in x>=L^C/2. The remaining Euler product cancels **exactly**:

    2 C_2 h(N) V_N sum_((d,2N)=1) g(d)/d = 1.

Indeed the p>2 local product (1-1/(p-1)^2)(1+1/(p(p-2))) is 1 for p not dividing N; for p|N the factors from C_2, h(N) and V_N also give 1. The 2 from S_N(b) cancels the 1/2 from V_N. Therefore

    S(x) <= (kappa_C+o(1)) x                             (5)

uniformly above x=L^C/2. This is the key new estimate. In contrast to the direct inclusion–exclusion in Theorem S, it has no O(2^omega(N)) remainder.

Partial summation on [H-1,H L^A] (including possible endpoints, using left limits for the nonnegative lower-bound term) gives

    sum S_N(b)/b <= (kappa_C+o(1))(1+log(H L^A/(H-1)))
                  = (A kappa_C+o(1)) log L.

Combine with log(P/b)>=(1-gamma-o(1)) L and m~P/L. The claimed (1) follows. The error is at the scale m log L, not merely o(P), which would be too weak in this band.

### 3. Exact prime-power bookkeeping and signed discrepancy

On BadFamily every prime divisor of N-ell is <P. In the total log mass over all rows, deleting all powers exceeding P costs O(sqrt(N) log N): each affected base q<=sqrt(N) has a least power exceeding P, which divides at most one row (all label differences have absolute value <P). Each such base costs at most log N, including its higher powers. The bound is o(m) uniformly for N<=P^(1+gamma), gamma<1. Thus

    sum_(q^a<=P) log(q) n_N(q^a)
      >= m log(N-P)-o(m) = m(log P + log H)-o(m).

There is also a uniform O(m) upper bound for all nonprime powers q^a<=P, a>=2. If q^a<=sqrt P and q does not divide N, BT gives <=4P/(phi(q^a)L) for the row count. The series sum_(q,a>=2) log q/phi(q^a) converges. If q|N the contribution of these powers is O(L²), because the only possible label is ell=q. For q^a>sqrt P, use integer count P/q^a+1. The contribution of the reciprocal tail from q>=P^(1/8) is O(P^(7/8)L); for smaller q the geometric tail for each q is O(P^(-1/2)), giving O(P^(5/8)L). The rounding error is O(sqrt P L²), by counting all bases for a=2 and a>=3. All are o(m). This calculation concerns genuine divisibilities and avoids any assumption that higher powers cannot appear.

For first powers q<=D, q|N contributes at most log N, and for other q the definition of E_D and weighted Mertens give an upper bound

    m sum_(q<=D) log q/(q-1) + E_D + O(L)
      <= m(log P - A log L + O(1)) + E_D.

Combine with (1), the O(m) nonprime-power bound and the preceding mass lower bound. This proves (2), with a uniform o(log L). The table follows by substituting gamma=1/100 and rational A,C, since log H>=C log L. If desired, ordinary BV strictly below P^.49 deletes the prime q<=P^.49 part of E_D at o(m) cost (the change from pi(P) to m and the single removed label 2 cost o(m)); we do not silently delete the whole range up to sqrt P with a possibly relevant logarithmic cutoff loss.

### 4. Obstruction to averaging at much shorter cofactor scales

For y→infinity, write x_y=(log y)^c and choose the actual even integer

    N_y = 2 product_(x_y<p<=y) p.

PNT gives log N_y~y. Use PNT to pick a prime P_y~4N_y/x_y; then log P_y~y, H_y=N_y/P_y~x_y/4 and 2H_y<x_y for large y. Every odd b in (H_y,2H_y] is coprime to N_y. Moreover the ratio of the singular factor h(N_y) to the ordinary Mertens product over x_y<p<=y tends to 1 by convergence of the local O(p^(-2)) correction; hence h(N_y)~log y/log x_y→infinity.

Since g(1)=1 and g(d)>=0, each such b has S_(N_y)(b)>=2 C_2 h(N_y), and there are H_y/2+O(1) of them. Their mean divided by H_y is at least (C_2+o(1))h(N_y)→infinity, as claimed. This is an actual sequence of heights and ranks, not a hypothetical assignment of residues, although no BadFamily or actual large prime incidence lower bound is asserted. It shows why the uniform singular-series mean cannot simply be extended to all H→infinity without imposing further arithmetic structure on N or changing the estimate.

### 5. Verification and provenance

The companion script verifies all five exact rational table rows, 896 finite Selberg-square checks with exact rational weights (and the normalized inclusion probability for every prime in the divisor weight), 2,048 exact local cancellation products, 1,000 actual-height mass identities, and 1,034 omitted-base checks. It also tests the avoidance of primes p>x on the shorter cofactor scale. These are tests of identities and estimates, not verification of the asymptotic exclusion or of the conjectural E_D bound. Lean/lake were unavailable in the present cloud environment.

Main unchanged at the stated commit; latest issue #1 comment still the Claude audit of 23 December (PR #98); PR #124 is the latest research branch before this work. No new bounded API workflow since cycle 11, run 51984517752, whose proposal and audit reports were already reviewed and were re-read for the gap in §4. Combined reported cost estimate $1.513876 (upper check $3.049638); no additional paid calls or reruns were made.

## First unsupported estimate / gaps

The new signed near-full-level inequality in each row remains OPEN. Ordinary EH at every *fixed* theta<1 does not furnish an error bound at moving D=P/L^A or a margin of order m log L. This result must not be advertised as exclusion under ordinary EH in this near-linear band. No explicit effective P0 or finite-rank certificate is obtained, though the new sieve bound itself uses effective classical inputs. For N/P below the displayed polylogarithmic lower endpoints there is no closure and the counter-obstruction explains a limitation of the singular-series switching average. The band above P^(1+.01) is addressed only by existing separate results, not removed here.

## Quantitative gain (or quantified obstruction)

The proof gives an unconditional necessary signed excess at actual bad heights of order m log log P, with constants 4.98 to 8.97 in the five displayed regimes. It extends the switching reduction to K-1 as small as 14 log log P/log P at the more demanding cutoff P/L, or 80 log log P/log P at the cutoff P/L^10, rather than a fixed positive constant. The new polylogarithmic cofactor estimate (5) is the mathematical input; merely substituting a moving cutoff in the fixed-gap proof would not justify its errors. The short-cofactor obstruction in §4 is complementary.

## Next action

Seek a pointwise signed estimate for E_D on the actual restricted-support heights at one of the displayed moving cutoffs, or an entirely different arithmetic argument for H below any usable polylogarithmic threshold. The conditional result does not improve the central K=5/3 budget and must not be combined with it as if it were a saving there. No main edit or merge.

# Mur II. Exact double rows at one height with simultaneous prime and cofactor degrees

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, joint deficits, exact doubles after AP3
- **Status:** proposed consequence for audit, conditional on the analytic estimates specified below. No effective threshold and no exclusion of the second alternative.
- **Assumptions:** PNT, reciprocal-prime Mertens, [Akbary–Hambrook, Corollary 1.4 (1.3)](https://arxiv.org/pdf/1309.2730), [main H++ §9](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/hooley-large-residue.md) on compact intervals. The top strip and the reduction to the large log mass use [#77 §1](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md).
- **Dependencies:** [#87](https://github.com/paulbado/Goldbachproof/blob/954a0567bbbff48240d7add18974d7a9acacfc64/research/proposals/chatgpt-2026-12-23-triple-sieve.md) (1)–(2) and §§1–6. A restricted high-high version of #75 is proved using these same steps below. The mixed case of #75 and the newer profiles of #80–81 are not needed. Compare the earlier core proposal at 319a314b544d785b9ede1ad126a3ee1b144d7f12.

## Statement

Let P tend to infinity through primes, L=log P, and N be any even height with K=log(N)/L tending to 5/3 from above. Rows are N-l for odd prime labels l<=P. Normalize row counts by L/P. Let V count, in these units, rows with a prime divisor >P. If V<=.005, then for sufficiently large P:

1. More than .3012 normalized rows have exactly two distinct prime divisors in (sqrt(P),P]. More than .3000 normalized rows of this type are deficient, meaning no prime power divides just that row among the given rows.
2. There is a common collection of more than .070 normalized deficient rows

       N-l = q r m,   sqrt(P)<q<r<=P^.9986,   q<=P^.81,
       P^.001<=m<=P^(K-1),    (m,N)=1,

   with q,r prime, neither dividing m, and all prime divisors of m at most sqrt(P). In this same collection **every** represented prime p in either endpoint role and **every** represented cofactor m have degrees at least

       deg(p) >= .15 P/(p L),     deg(m) >= .15 (N/phi(N)) P/(m L²).

   Degree counts distinct labels. In particular each such m occurs with at least P^(.333-o(1)) distinct prime pairs. There are no repeated pairs.

This is a deterministic alternative to many witnesses, not an average over heights or ranks. It does not require all rows to be deficient. The cofactor degree is imposed simultaneously with both endpoint degrees.

## Proof or derivation

### 1. Available upper measures

Let k0=5/3 and let t,u be the ordered log exponents of two window primes in a row. Besides the triple bound (2) of #87 we need only the pair upper measure

    12 dt du/(t u) on .667<=t<=u<=1,  t+u<=k0.                       (1)

Here and below bounds on limiting measures mean upper sums for fixed nonnegative continuous tests and fixed polygons, with the normalization L/P. Here is the shorter proof for this range. Repeat #87 §§1–5 with two prime variables with their original restricted weights. In the interior beta=K-t-u>=d0 the normalized prime lengths both exceed T by a fixed power as d0<=.001, for K sufficiently near k0. For small f the two ordinary mean squares and the centered cofactor supremum suffice on the full interval. For larger f take the smaller prime against the remaining product. Their exponents are t and K-t>=K/2, so the hybrid estimate of #87 §3 saves a power. There is no need to split Lambda. The Selberg calculation gives the same 12 in the limit.

On the short-cofactor strip fix m<=P^d0 as in #87 §6. With two smooth integer variables the larger scale is at least P^.83 for large P, since their product is comparable to N/m. In a prescribed residue class modulo a<=P^.002 the larger factor decays faster than any inverse power for P^.01<=|y|<=P^.67 by Poisson, as its scale divided by a exceeds P^.67 by a power. The low-frequency integral comparison holds as before. Sieve the two variables and the label. The surviving local proportion is now (1-1/p)^2 times 1 if p divides Nm and times 1-1/(p-1) otherwise, by counting products modulo p. The same harmonic argument gives denominator >>L³ phi(Nm)/(Nm), and there are O(L) possible cells for fixed m. This again costs O(d0)+o(1). Passing to the limits gives (1). Cell endpoints can be enlarged by O(1/L) since .667>2/3 strictly.

We also use the marginal bound on the number of window primes per row with exponent t>=.907, averaged over labels:

    12 dt / ( t (10/3-2t) ).                                        (2)

On [ .907,1-tau ] it follows from H++ with any fixed K upper bound slightly above 5/3 by dividing the log weight by t and letting the upper bound decrease. At the top apply #77 §1 with b=1-tau. Its switched-sieve bound on first powers is 8(1/(2-tau-K)-1/(2-K))+o(1) in log units, hence O(tau)+o(1) also in counts for fixed small tau. This removes any endpoint atom. In particular the density in (2) is at most 9 there since t(10/3-2t)>=4/3.

The total normalized log mass of distinct primes above sqrt(P), now including primes above P, is >=7/6-o(1). Indeed the product over all labels has log (K+o(1))P. As in #77 §1, Akbary–Hambrook at x=P, Q1=L^10, Q=sqrt(P)/L^10, with the least-prime condition on prime moduli above Q1, gives total unweighted maximal errors o(P/L). The missing small and near-square-root strips cost o(P) in log weight by the elementary reduced-class sieve and partial summation. Bases dividing N contribute only on l=p. Higher powers are negligible using the same sieve through sqrt(P), then P/p^j+1 and sqrt(N)L²=o(P). Thus the removed mass is at most (.5+o(1))P.

### 2. Charge a large prime only once across singles and doubles

Write a=.907 and b=1.574. Let p2,p3 be the normalized counts of rows with exactly two, respectively three, distinct window bases. Neither can have a prime above P since N<P². On each row allocate a, and in addition charge (t-a)_+ for each window prime. This already bounds the large log mass in units of L on a nonwitness singleton or empty row. On a witness add K-a. On a triple add 1-a and its actual excess over 1. On an exact double add b-a and

    J(t,u)=(min(t,a)+min(u,a)-b)_+.

This follows by truncating each coordinate at a. In particular J is supported on t>=b-a=.667. This explains the choice of constants and why the mixed-pair estimate is dispensable.

Summing and applying #87 (2) gives

    7/6 <= a + H + (b-a) p2 + C + (1-a) .009905 + 1/162
                + (k0-a) V + o(1),

where

    H = integral_(a to 1) 12(t-a)/(t(10/3-2t)) dt,
    C = integral_(.667<=t<=u<=1, t+u<=k0) 12 J(t,u)/(tu) dt du.

The companion uses integer upper sums giving H<.038412 and C<.009343. In the two-dimensional sum, the numerator is taken at the upper corner, the denominator at the lower corner, and all cells touching a slanted boundary are retained if they can contribute positive area. On this domain t<=5/6<a. With V<=.005 this yields p2>.3012 for large P, allowing slack for o(1). In particular even a witness count (.005+o(1)) gives the same conclusion.

For the deficiency assertion first remove rows with an endpoint of exponent above .9999. This costs at most .0009+o(1) by (2). At most one row can have a private power of each base since it must have strictly largest valuation. There are only o(P/L) possible bases below P^.9999. Thus the remaining normalized deficient count exceeds .3000. We use a different cutoff next.

### 3. A single collection with three degree conditions

Return to all exact doubles. Discard the following rows, using upper bounds up to o(1).

* An endpoint exponent >.9986 costs at most 9(.0014) by (2).
* The cofactor m<P^.001 costs, after this removal, at most 12(.0011)(1/6)/((2/3)(.83)). Indeed t+u>=5/3-.001-o(1) and u<=.9986 imply t>.667 for large P. Also u>.83. In (1) the strip has width <=.0011 in u and t spans at most 1/6 in the limit.
* A smaller endpoint exponent >.81 costs at most 3(k0-1.62)²/.81² from the area of the ordered triangle in (1).
* Deleting labels dividing N, private-power rows and rows with a repeated window prime costs o(1). For repetition there is at most one label per prime q with q²>P dividing N-l, and q<=sqrt(N)=o(P/L). Coprimality follows since any prime common to m and N must divide l.

What remains has normalized size above .2746. The cofactor has no prime above sqrt(P) after the deletions. Two labels cannot share q,r since qr>P exceeds their difference.

Prune the collection repeatedly whenever a currently used prime or cofactor falls below its stated degree, removing the incident rows. Count a prime only once even if it occurs in different roles. The normalized prime cost is at most .15 log 2+o(1) by Mertens. For the cofactor cost use

    sum_(P^.001<=m<=P^(K-1), (m,N)=1) 1/m <= (phi(N)/N)(K-1)L + O(P^(-.001+o(1))).

Indeed count by inclusion-exclusion with error at most the divisor count of N and use partial summation above P^.001. Multiplication by N/phi(N)=P^o(1) is harmless. The normalized loss from cofactors is therefore at most .15(2/3)+o(1). Since log 2<.694, more than .070 remains. This proves both degree conditions at once.

## First unsupported estimate / gaps

This relies on the proposed AP3 estimate and the listed marginal inputs. The resulting joint core is necessary when there are few witnesses. No incompatibility between all these degrees and prime labels at an individual height has been established. The numbers do not supply an effective threshold.

## Quantitative gain (or quantified obstruction)

The earlier .22 core counted pairs that could also lie on triples and gave only a prime degree requirement .015 P/(p L). Here the initial count of deficient exact doubles exceeds .3000. Retaining a smaller final collection permits a tenfold endpoint threshold and a simultaneous cofactor threshold. The geometric cutoffs differ. This does not claim pointwise containment in the earlier core.

## Next action

For each retained m study the products q r in [(N-P)/m,N/m] giving prime labels and meeting both endpoint degree tests. A global upper bound excluding the joint core would force witnesses. The companion also checks the allocation on 2,518 finite nonwitness rows. These tests do not prove the analytic bounds.

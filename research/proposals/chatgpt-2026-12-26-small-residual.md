# Mur II. A small residual forced by the last failed placement

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, deterministic bound for deficient anchors under witness scarcity
- **Status:** proposal for independent review. The first column avoids all hybrid triple estimates.
- **Assumptions:** [Akbary–Hambrook Corollary 1.4 (1.3)](https://arxiv.org/pdf/1309.2730#page=3), PNT, partial summation, Mertens, elementary divisor estimates and the Selberg square. The other two columns separately assume the indicated triple estimates.
- **Dependencies:** [#106](https://github.com/paulbado/Goldbachproof/blob/79be482cb5d6bf8a0d4345a5ad0b15ec67d04112/research/proposals/chatgpt-2026-12-26-triple-packing.md) §§1,2,5 for the basic setup and grid transfer, [#89 (2)](https://github.com/paulbado/Goldbachproof/blob/28363176ce797a4db33c9603607526f7e159be67/research/proposals/chatgpt-2026-12-23-wide-triple.md) for column two only, #106 §§3–4 for column three only.

## Statement

Keep the definitions in #106, including the axis exponent h=.999999 and the unmarked anchor count A. For every even N with 5/3<=K=log_P N<=B and at most .005 P/log P witnesses, the following strict lower bounds for A log(P)/P are proposed for sufficiently large P.

| B | direct | using #89 only for triples above sqrt(P) | using the new extension in #106 |
|---|---:|---:|---:|
| 1.667 | .422 | .657 | .953 |
| 1.670 | .411 | .650 | .949 |
| 1.690 | .333 | .597 | .884 |
| 1.710 | .253 | .541 | .754 |
| 12/7 | .235 | .528 | .724 |
| 1.730 | .169 | .479 | .612 |

In all three columns one may add .005 minus the actual normalized witness count to the stated threshold. No exceptional set of N is allowed. There is no effective numerical lower cutoff on P in this argument.

## Proof or derivation

### 1. The smallest large factor controls the whole small part

Set L=log P, r=2h-B, a=B-4/3+.00001. Consider an unpackable row with every prime exponent (log base P of the prime) at most h, using multiplicity. Sort in decreasing order and put each item on the lighter side. At the first failure with item s both loads exceed h-s. Consequently the sum of all later items is strictly less than

    B-2(h-s)-s = s-r.

In particular s>r. There cannot be another item >r after it. Otherwise s>2r, and since failure occurs no earlier than the third item the total exceeds 7r>B. Thus the **entire** product of factors of size <=r is below P^(s-r). For any prime q of size t>r on this row the same product is below P^(t-r), since t>=s.

### 2. A conditional sieve in the low part of the failed row

For r<t<.5 define

    F(t) = min(1, 2 log((.5-t)/(.5-2t+r)))     when 2t-r<.5,
           1                                     otherwise.

Uniformly in the height, failed rows contribute to the normalized incidence measure on (r,.5) at most F(t) dt/t in the sense of upper bounds on fixed intervals, up to o(1). Only the case t<r+.28(.5-r) is used for the saving. The bound 1 follows from (1.3) below .5 with the terminal strip handled by the one-form sieve in #106. We derive the other bound on any compact interval with 2t-r<.5.

Delete labels dividing N, costing o(1) even with incidences because there are boundedly many large factors per row. Set y=L^1000. For a failed incidence take m the product of the **distinct** prime divisors of N-l in (y,P^r]. Then m<=P^(t-r), and all further primes in this range outside m are absent. Work on fixed rectangles

    t in (t0,t1],   log_P m in [b0,b1],   t1+b1<.5.

Use disjoint bin conventions including m=1 in the initial bin. For each q,m count prime labels satisfying qm | N-l and sift out primes in (y,D] not dividing mN, with

    D=P^z,   z=(.5-t1-b1-epsilon)/2>0.

Here z<r, (qm,N)=1 and q>D. The main term for a squarefree additional divisor d built from the sifting primes is pi(P)/(phi(qm) phi(d)). Thus its local densities are 1/(p-1). The Selberg square on indices <=D has main term pi(P)/(phi(qm) G), with

    G = sum_{d<=D supported, squarefree} product_{p|d} 1/(p-2).

Indeed with g(p)=1/(p-2) diagonalize the square via y_j=sum_{j|i} lambda_i/phi(i) and set y_j=mu(j)g(j)/G. Inversion gives lambda_1=1 and |lambda_i|<=product_{p|i}(1+g(p))<=tau(i). The progression counts here concern actual primes from the outset. There is no need to sieve their primality again.

The total absolute remainder in normalized units is o(1). For each modulus n=qm[i,j] the total coefficient magnitude is <=16^omega(n): each prime is assigned to q, m, i alone, j alone or both indices, with respective weight bounds 1,1,2,2,4. All n are squarefree, n<=P^(.5-epsilon) and have least prime >y. Write E(n) for the maximum error in (1.3), taken with x=P. Then sum E(n) << P L^(-995) for fixed epsilon and sufficiently large P. Also E(n) << P/n on this support since n/phi(n)=1+o(1). As sum 256^omega(n)/n on squarefree n<=P is O(L^256) by Euler product, Cauchy gives the stated o(1) even after multiplying by L/P. This argument bounds multiplicities over q and m as well as over the two square indices.

Write W=product_{p<=y}(1-1/p). Uniformly,

    G >= (1-o(1)) z L W.

Replace 1/(p-2) by 1/(p-1) and sum 1/n over n<=D with allowed prime support, grouping by radical. The harmonic sum restricted to integers coprime to the excluded primes is at least log D times their product of (1-1/p), by separating off all excluded factors from the unrestricted harmonic sum. Excluded primes above y dividing mN change this product by 1+o(1).

For fixed b>=0 the sum of 1/phi(m) over squarefree m<=P^b with least prime >y (including 1) is

    (b+o(1)) L W.

Indeed 1/phi(m)=(1+o(1))/m here. For the lower bound start with the same harmonic inequality, removing nonsquarefree terms at cost O(L/y). For the upper bound multiply the rough harmonic sum by the reciprocal sum of integers composed of primes <=y up to exp(sqrt(L)). The product is at most b L+sqrt(L)+O(1) by unique decomposition. The multiplier is (1-o(1))/W, since for the unrestricted smooth reciprocal weights normalized to a probability the mean logarithm is sum_{p<=y} log p/(p-1)=O(log y)=o(sqrt(L)). This also shows why the small initial bin causes no atom at zero.

After summing q and m, the normalized upper bound on the rectangle is

    (log(t1/t0) (b1-b0))/z + o(1).

One can drop coprimality with N in this positive main term. Take rectangles meeting 0<=b<=t-r, pass first to the large-P limit, then refine the mesh and send epsilon to zero. This yields the density multiplier

    integral_0^(t-r) 2 db/(.5-t-b) = 2 log((.5-t)/(.5-2t+r)).

Use the better of the two estimates on each interval, or discard the saving outside the range specified above. All estimates are pointwise in N.

### 3. Putting the savings into three different bounds

Put

    G(x) = integral_r^min(x,r+.28(.5-r)) (1-F(t)) dt/t,
    U = log(.5/r)-G(.5),
    R = 1-.005-.000541-8/h (1/(1+h-B)-1/(2-B)).

For the direct column the lower bound up to o(1) is

    R - (U + 2 log((B-h)/(1+h-B)))/3,

by counting at least three factors on each failure, omitting repeated large primes at cost o(1) as in #106. For column two, any failed row with no prime size in (r,.5] has three primes above sqrt(P). By the original #89 (2), with s=B-1.5, the lower bound is

    R - U - (log(1+2s)-2s+2s²)/(3(2-B)).

The triple count majorant is increasing, by its integral or direct differentiation. For column three discard only **failed** rows containing a prime in (r,a]. The remaining failures obey #106 (1), giving

    R - log(a/r) + G(a) - D(B),

where D(B) is the simplex bound in #106 §3. No assumption that these three caps are independent is needed. Each is a separate proof.

The companion uses 400 right rectangles for G, valid since the integrand decreases, rounded down at scale 10^12. For all logarithms it uses the positive odd series in (x-1)/(x+1) through power 25 and the geometric upper tail. At B=1.667 the resulting three lower certificates exceed .42249, .65805 and .95307.

## First unsupported estimate / gaps

The estimates are necessary consequences of scarcity. At an actual failure the strongest proposed conclusion at B=1.667 is A L/P>.958. The missing inequality would cap A for the same family at that individual height. Neither a prescribed prime-axis decomposition nor an estimate only for one allocation of the factors provides that cap. The last two columns depend on analytic proposals that require independent review.

## Quantitative gain (or quantified obstruction)

The first column increases the direct bound without appealing to any extension of the triple sieve. At B=1.69 the third column increases .789 to .884. For a concrete obstruction to counting only triples above sqrt(P), P=251, N=9990, l=101 gives 9889=11 times 29 times 31. The product of the two smallest exceeds P although 11<sqrt(P). The companion checks the residual test for actual row occurrences over four finite bands with integer capacity P-1, including 516187 failed occurrences at P=2003. The finite counts include repeats of the same integer at different heights.

## Next action

Separate the remaining central triples according to the least large prime. A further saving from the conditional sieve requires an estimate beyond the range where F(t)=1, or another constraint on the cofactor. The analytic certificate here is not formalized in Lean.

## Further consequence. Polynomially many grids through every eligible split

Keep the threshold in any column above. It still holds for the count of rows admitting an eligible split and satisfying the following stronger property **for every eligible split of that row**. A split means N-l=xy with the bounds of #106, each side carrying at least one prime above P^.099 and no such prime common to both. The row must be deficient.

There are floor(P^(.0000009)) grids of the original dimensions through that same split, any two sharing just the anchor label. Across the entire collection no prime above P^.099 divides two different axis entries, counting the reused x and y only once each. The grids may be chosen separately for different anchors and different splits. This assertion does not require a common simultaneous choice across anchors.

Here is a proof. The loss relative to eligible rows is o(P/L). Otherwise on at least c P/L distinct deficient labels for a fixed c>0 choose one offending split apiece. Use the graph with only those edges. Color all primes above P^.099 independently with two colors. Keep a split if all such primes on its first side have the first color and all on the second have the second color. The two sets are disjoint and contain fewer than 18 primes together. Some coloring keeps at least 2^(-18) of the edges. Thus **all** selected vertices on opposite sides have disjoint large primes, even across different grids.

Use the binning in #103 §5 with h=.999999. In one bin the edge density is >=c1/L² for a fixed positive c1. Write n<=m for the side sizes, so n >> P^.000001 and m >> P^.135. Orient the smaller side first, interchanging colors if necessary. On a side of size u each vertex conflicts with O(1+u P^(-.099)) vertices including itself. Put k=floor(.020 L/log L). For vertices y on the larger side retain those of degree d_y>=c1 n/(2 L²) for counting stars. There are at least

    sum_y d_y^k >= m (c1 n/(2 L²))^k = m n^k P^(-.040-o(1))

ordered stars centered at these y. A uniform o(1) fraction of the tuples per y have a same-side conflict by the pair union bound. The stars whose tuple has fewer than m P^(-.041) common neighbors number at most n^k m P^(-.041) globally. Hence for some retained y and some first neighbor x, at least half of the d_y^(k-1) completions are conflict-free with at least that many common neighbors. This follows by averaging the good fraction over (x,y) with weights d_y^(k-1).

Select the grids greedily through this pair. After fewer than P^(.0000009) grids the fraction of all completions lost to previously used small-side vertices other than x, including their conflicts, is at most

    O(k² P^(.0000009) (1+n P^(-.099))/d_y) = o(1).

So another good tuple remains. In its common neighborhood include y and select floor(P^.055)-1 further vertices, avoiding conflicts with y and all other old and newly chosen large-side vertices. Even at the final step the number blocked is

    O(P^(.0550009) (1+m P^(-.099))) = o(m P^(-.041)).

The coloring takes care of all cross-side conflicts. The graph has only one edge per label. Therefore the only repeated label is the one at (x,y). This contradicts the choice of its offending split. All eligibility and deficiency tests refer throughout to the original row family.

This multiplicity does not by itself exclude a bad family. In particular it reuses the same allocation, unlike the different allocations in the supplement to #103. The obstruction sought is now an upper bound on the number of rows for which every eligible allocation has this property.

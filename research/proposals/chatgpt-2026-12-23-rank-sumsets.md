# Mur II. A Fourier norm obstruction to additive structure in exceptional ranks

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, structure of exceptional heights in a prescribed rank
- **Status:** proposed proof for audit. No pointwise exclusion or numerical P0.
- **Assumptions:** PNT and Akbary–Hambrook [Corollary 1.4 (1.3)](https://arxiv.org/pdf/1309.2730) as used in #85, elementary Fourier inversion and Parseval.
- **Dependencies:** [#85](https://github.com/paulbado/Goldbachproof/pull/85) at ef652fb209d67680a944c8cad0ebcb28c47c835c §§1–4, specifically the elementary sampling counts and sieve, not the numerical .658 conclusion.

## Statement

Use the critical block [X,2X], X=P^(5/3), and any even step D>=cP, c>0 fixed. Use any even rank class N=n+iD in the block with n the first representative. Let w_i be any probability weights on its terms. Put L=log P and

    F(x)=sum_i w_i e(i x),    J=integral_0^1 |F(x)| dx.

If J<=P^(-1/3) L^(-2), then, uniformly in all these choices, for sufficiently large P,

    sum_i w_i V(n+iD) >= .013 P/L,                                  (1)

where V is the actual number of odd prime labels ell<=P with a prime divisor of N-ell above P.

In particular, let A,B be any two finite sets of integer indices with all sums in the class index interval. If

    |A| |B| >= P^(2/3) L^4,

at least .003 of the ordered pairs (a,b) have V(n+(a+b)D)>=.006 P/L. This permits arbitrary overlaps and arbitrary repeated sums. Consequently, for any prescribed pattern A, there are fewer than P^(2/3) L^4 / |A| translates b with all the corresponding heights in the block and fewer than .006 P/L witnesses at each of them. This is a restriction on how exceptions can occur together, including sumsets much smaller than P^.658.

## Proof or derivation

### 1. Sampling with the first absolute moment

Take T=ceil(X/D) and assume at least two available indices, since a single weight has J=1. Then T>=1, DT<=2X and T<<P^(2/3). If y_j have multiplicity at most R per arc of length 1/T, then

    sum_j |F(y_j)| << R T J.                                          (2)

Indeed choose a smooth function psi supported in [-2,2] and equal to one on [-1,1]. The reproducing kernel sum_k psi(k/T)e(kx) is bounded by C T/(1+T||x||)^2, where ||x|| denotes distance to an integer. Use the trivial bound and twice difference the coefficients with total second difference O(1/T). The convolution of F with this kernel is F. Sum over samples after taking absolute values and use the convergent squared reciprocal tail. We also need

    sum_(0<=s<T) max_(x in [s/T,(s+1)/T]) |F(x)| << T J,

which follows from (2) by choosing the maxima.

### 2. Averaged mass through P^(5/6)

First powers up to sqrt P cost at most (.5+o(1))P as in #85 §2, pointwise and hence with the weights. Above this omit the O(1) prime divisors of D since D<=X here, at negligible cost. In dyads Q<q<=2Q write x=r/q, 1<=r<q, and A0(x)=sum_(ell in I)e(-ell x) for the prime label set I of size m. As the fractional parts of Dx permute the samples, applying (2) with their Farey spacing gives

    sum_x |F(Dx)| << (T+Q²) J.

For the other factor partition into DT intervals of length 1/(DT) with indices jT+s. In each there are O(1+Q²/(DT)) samples. At fixed s the sum over j of the squared maxima of A0 is O(Dm) by the Parseval sampling argument of #85 (1) with frequency P and multiplicity O(1+D/P). Bound F by its maximum on the s-th interval of length 1/T, then sum over s using §1. Thus

    sum_x |A0(x)|² |F(Dx)| << (DT+Q²) m J.

Weighted Cauchy in the exact centered Fourier formula gives error per dyad

    << (L/Q) sqrt((T+Q²)(DT+Q²)m) J << L P^(5/6) sqrt(m) J

for sqrt P<=Q<=P^(5/6). Summing O(L) dyads costs O(P/sqrt L) by the norm hypothesis and m<<P/L. The centered main term uses sum_i w_i=1. This proves the upper mass (5/6+o(1))P through this cutoff. Crucially T+Q² is O(Q²) here even though DT can be much larger.

### 3. The upper sieve with a weighted height set

For Q>=P^(5/6) the counting bound (5) of #85 applies independently of the weights. For each d<=sqrt P, on a dyad B<=|k|<2B of the signed least residues k of dr modulo q, the multiplicity of Dx modulo one in any 1/T arc is

    << (d+D B/Q)(1+Q²/(DT)).

Indeed x is within 2B/(dQ) of some a/d, and for each a one counts the translates intersecting that arc after multiplication by D. Each translate gives an interval of length 1/(DT) for the original fractions. Apply (2) with this multiplicity and use the geometric label coefficient bounded by min(1/B,P/(dQ)). The discrepancy on the B block costs

    << L min(1/B,P/(dQ)) (d+D B/Q)(1+Q²/(DT)) T J
    << L (DT/Q+Q) J << L Q J.

The second inequality uses D>=cP separately on the two summands. The contribution of k=0 is only a floor error in the zero Fourier mode. Thus the aggregate error per d is O(1+L² Q J). This bound uses the first absolute moment throughout.

Take any fixed small slack s>0 and level Z=P^(4/3-t-s) with t=log Q/L. Since Z<=sqrt P and QZJ<=P^(1-s), the elementary Selberg square at sqrt Z in #85 §4 gives coefficient 2/(4/3-t-s) in the dyadic upper profile. The sum of absolute errors is power-saving. Sum over dyads to P, then send the slack to zero. The total first-power coefficient is at most

    5/6 + 2 log(3/2).

Higher powers are negligible pointwise by the sieve for powers through sqrt P and integer counting above, since sqrt(2X)L²=o(P). Subtract from the total (5/3+o(1))P. The gap 5/6-2 log(3/2) exceeds .0224, by the rational check in the companion. Each witness row costs at most (5/3+o(1)) L. This yields (1).

### 4. From the norm to sumsets

Take w_i to be the number of representations of i as a+b divided by |A| |B|. Its transform is the product of the two normalized polynomials. By Cauchy and Parseval, J<=1/sqrt(|A| |B|). The product condition gives (1), and V<=m<2P/L gives the stated fraction of pairs since .006+2(.003)<.013. Taking B to be the set of offending translations proves the last assertion.

## First unsupported estimate / gaps

A singleton has J=1. The proof gives no control over arbitrary sparse sets at this cardinality without a hypothesis on J. The fraction of pairs is a representation-weighted conclusion, not an assertion that the same fraction of distinct sums are good.

## Quantitative gain (or quantified obstruction)

For example, a proper box A of bounded dimension with at least P^(1/3) L² elements cannot have A+A entirely exceptional (assuming it fits the rank). Its sumset can have only O(|A|) elements when its dimension is fixed, so a count of P^.658 exceptions does not yield this conclusion. These need not be consecutive indices or a single arithmetic progression.

## Next action

Find an arithmetic reason why a hypothesized bad height would force many translates or comparably small Fourier norm. The companion checks finite Fourier and multiplicity identities. No distribution hypothesis on the bad set has been imposed in the proof of (1) apart from the explicit norm condition.

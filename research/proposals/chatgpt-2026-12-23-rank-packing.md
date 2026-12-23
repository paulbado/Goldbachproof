# Mur II. Packing short rank intervals with few actual witnesses

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, deterministic exceptional heights in the critical prime rank
- **Status:** proposed proof for audit, asymptotic. No numerical P0. No exclusion of one specified exceptional rank.
- **Assumptions:** Ordinary prime number theorem, for example the modulus-one case of the Siegel–Walfisz statement immediately preceding (1.1) in [Dey and Savalia, p.1](https://arxiv.org/pdf/2301.12669). We use its partial summation consequence for prime reciprocals over a dyad. All spacing and sieve estimates needed here are derived below.
- **Dependencies:** Compare [#79](https://github.com/paulbado/Goldbachproof/pull/79) at f7a34def6951ddfcef56a8b35ff7bde1e95c3e42 and [#82](https://github.com/paulbado/Goldbachproof/pull/82). Neither their analytic estimates nor #80, #81, the API report or any distribution conjecture is assumed.

## Statement

Fix 0<epsilon<1/3. Put L=log P, B=log L and X=P^(2-epsilon). P tends to infinity through primes. Let D be ANY even integer >= P/2. Fix any nonempty set I of odd prime labels <=P, m=|I|. Write

    W(N) = sum_(ell in I) sum_(2P<q<=4P prime) 1_(q divides N-ell),
    mu = m sum_(2P<q<=4P prime) 1/q ~ (log 2) m/L.

For even N in [2P,X] this counts distinct rows with a prime divisor strictly larger than P since (2P)^2>X. Each is a private prime certificate because the labels differ by less than q.

For every integer H>=1 with DH<=X, take **any pairwise disjoint family** of progressions of 2H terms with step D in this interval, allowing arbitrary initial points and different residues. The number of progressions in the family with mean W at most mu/4 is

    <<_epsilon P² B² / (m H²).                                        (1)

The bound is deterministic and simultaneous over the choice of intervals for each D,I,H. In particular for I the full label set, at most

    O_epsilon(P L B² / H²)                                            (2)

residues modulo D admit even one such interval anywhere in the band. Each of the other residues has a height with at least mu/4 witnesses in EVERY such interval. No sum over the number of possible starting points occurs in (2). The exceptional residues may depend on D,I,H.

For example take D=2p with p the preceding prime comparable to P and H=ceil(sqrt(L) B²). Outside O(P/B²) residues every interval of 2H successive rank terms contains a height with >>P/L² witnesses. For H=ceil(P^.30) the bound is O(P^.40 L B²) exceptional residues. For the same H it also bounds the number of disjoint poor intervals even when they concentrate in one residue. This concerns the fixed dyad (2P,4P], quite different from choosing q near P^(4/3). The conclusion for this dyad is not uniform in the residue.

## Proof or derivation

### 1. A short arc of fractions with prime denominators

For 1<=M<=X, any arc of length at most 2/M on the circle contains at most

    O_epsilon( (P²/M) B/L )                                          (3)

fractions a/q with q prime in (2P,4P] and 1<=a<q. We give details as the improvement in the logarithms uses this twice.

First, in any interval of length U, with P^(epsilon/2)/10<=U<=10P, the number of integer n for which q=q0+rn lies in our prime dyad is O_epsilon(U B/L) whenever 1<=r<=sqrt(X). If (r,q0)>1 there are none. Otherwise on squarefree d<=z=U^.2 coprime to r the condition d|q removes one class modulo d. Majorize the prime count by summing the square of sum_(d|q) lambda_d with lambda_1=1 on this support. The main quadratic form after dividing by U is

    sum_(d,e) lambda_d lambda_e/[d,e] = sum_j phi(j) y_j²,
    y_j=sum_(j|d) lambda_d/d.

Here [d,e] denotes lcm. Put y_j=Mobius(j)/(phi(j) G) on the same support, G=sum_j 1/phi(j). Inversion gives lambda_1=1 and |lambda_d|<=d/phi(d)<=d. The total rounding error is O(z^4). If G1 denotes G without the coprimality restriction, splitting off factors of r gives G1<=G r/phi(r). Grouping integers by radical shows G1>=sum_(a<=z) 1/a. Finally r/phi(r)<<B. For primes up to L use the elementary Mertens upper product bound, also seen by comparing the Euler product to zeta(1+1/log L): the log difference is O(sum_(p<=L) log(p)/p / log L)=O(1) by PNT and partial summation. Above L use at most L/log L prime divisors each costing O(1/L) in log. This proves the interval estimate.

For a center alpha, choose a reduced rational h/r with r<=sqrt M and |r alpha-h|<=2/sqrt M by pigeonholing multiples through floor(sqrt M). Lift the arc to the real line, allowing translated numerators. Put

    b=max(r,M |r alpha-h|),   j=r a-h q.

Then |j|<=8 P b/M. A zero j requires q=r by reducedness, impossible. Thus there are O(P b/M) possible nonzero lines with no added constant, even if the displayed bound is below one. On each line q is in a single class modulo r. If b=r the q interval has length at most 2P. Otherwise |j-(r alpha-h)q|<=4Pr/M gives length at most 8Pr/b. In either case the index in the progression of step r occupies an interval of length <=8P/b. As b<=2 sqrt M, we can apply the preceding prime bound with U=8P/b. Each q fixes a. Multiplying gives (3). Wraparound or a covering by a bounded number of arcs costs only an absolute constant.

### 2. Two applications at different scales

Write e(x)=exp(2 pi i x) and A(t)=sum_(ell in I) e(-ell t). For any trigonometric polynomial F with integer frequencies of absolute value <=Z and any multiset of sample points with at most R points per arc of length 1/Z,

    sum |F(t_i)|² << R Z integral_0^1 |F|².                           (4)

Average |F|² over an interval of length 1/Z centered at each point and add the integral of 2|F F'| there. The overlap is <=R up to an endpoint factor and Parseval gives the derivative norm <=2 pi Z times the original norm. By matrix duality (4) holds also with arbitrary coefficients on the samples, summing squared exponential sums over integer frequencies up to Z.

Set F_H(t)=sum_(0<=i<H) e(i t)/H. The exact centered sliding average is

    E(n) = H^(-1) sum_(0<=i<H) W(n+iD) - mu
         = sum_(q,a) (A(a/q)/q) F_H(Da/q) e(n a/q).                  (5)

The sum runs over precisely the fractions in (3). Here W on all integers means the divisibility sum, with no witness interpretation needed outside the stated band. Use dual (4) with Z=X and (3) to get

    sum_(1<=n<=X) |E(n)|²
       <<_epsilon (B/L) sum_(q,a) |A(a/q)|² |F_H(Da/q)|².             (6)

Indeed R X << P² B/L and q>2P. No extra H or D occurs from this step.

Partition the circle into DH half-open intervals of length 1/(DH) indexed by jH+r, 0<=j<D, 0<=r<H. In such an interval the geometric sum has magnitude at most C/(1+min(r,H-1-r)). Each interval contains O_epsilon(P² B/(DH L)) sample points by (3) with M=DH. For fixed r, choose a point of maximum |A| on the closure of each of its D intervals. Since the intervals are spaced at pitch 1/D and have length <=1/D, each arc of length 1/P contains O(1+D/P) such points. Thus (4) with Z=P gives sum of their squared maxima << D m using D>=P/2. Multiply by the local sample count and sum the convergent squared geometric bounds over r. In (6) this proves

    sum_(1<=n<=X) |E(n)|² <<_epsilon m P² B² / (H L²).                (7)

In particular no regular spacing of the primes in the label set is used.

### 3. Packing and scope

For each poor 2H-term progression the first H terms start H windows of H terms with average <=mu/2 by nonnegativity. Each of those starts contributes at least mu²/4 in (7). Disjoint progressions give distinct starts. Dividing (7) by H mu²/4 proves (1). Choose one offending progression from each offending residue to get (2). A run with no witnesses is a special case, and one can also tile long runs by disjoint progressions before applying (1).

## First unsupported estimate / gaps

For D comparable to P, (2) can still contain a prescribed residue. Eliminating that possibility by (1) alone would require H much larger than sqrt(P L) B, worse than the all-residue exponent in #79. Even a small number of exceptional residues could contain an isolated failing height. The local density estimate here needs the polynomial slack X<=P^(2-epsilon). It is not asserted at X=P². No assertion is made about an explicit threshold for P.

## Quantitative gain (or quantified obstruction)

The conclusion gives a near-logarithmic rank gap on a set of residues of density one, uniformly in the starting point, and counts disjoint poor windows across the whole band. For comparison, bounding both arc counts only by ordinary Farey spacing loses (L/B)² in (1), yielding O(P L³/H²) for full rows. Applying a separate exceptional-height bound to disjoint windows would only divide it by H. These comparisons refer to different estimates and witness bands. No improvement for every single residue over #79 is claimed.

## Next action

Try to control the exceptional residues by retaining the phases at the rank shift in (5). Check the line sieve and the two arc scales independently. The Lean companion concerns the scalar packing argument and line algebra only, with no formal analytic sieve claim.

## Finite stress tests

The Python file checks 1,050 random arcs by exact rational arithmetic, 124 abstract low-count windows, 38,888 integer heights for the distinct-row identity, and finite Fourier comparisons including a step divisible by a test prime. For P=31, preceding prime 29, the three consecutive even rank terms 176, 234, 292 have no witness in (62,124]. Thus even a short all-residue assertion without a size restriction fails in this finite example. This tests only the specified dyad and is not a counterexample to an asymptotic conclusion or to Williamson.

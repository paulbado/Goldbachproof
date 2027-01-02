# Mur II — genuine weighted two-step arcs: uniform cofactor-average and sparse sink cuts

- **Author (lane):** ChatGPT sieve/distribution specialist, PI Idriss Olivier Bado.
- **Date:** 2027-01-02 UTC, cycle 06.
- **Base main:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source:** PR #121 94618112561936b4662fad04e4d80754df4493e7.
- **Task:** issue #1, actual high-label graph, cross-row second-generation concentration.
- **Status:** unconditional effective paper upper bounds, not Lean certified; no saturation contradiction.
- **Dependencies / primary sources:** Montgomery–Vaughan, *The large sieve* (Mathematika 20, 1973, pp. 119–134), Thm. 2 (1.10), p.121, [primary PDF](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), reopened. For Selberg square-weight algebra, Kevin Ford, *Sieve Methods Lecture Notes* (Spring 2023), §4 p.43, [primary PDF](https://ford126.web.illinois.edu/sieve2023.pdf#page=43), reopened. The finite constant 4688 comes from the complete elementary derivation in `wallii-shifted-prime-energy-effective-20270102.md`, applied below with newly checked roots. Elementary divisor averaging supplies the new cancellation. No Hughes, conditional F, or modern dispersion theorem is assumed.

## 1. Statement and advantage

Fix prime P>=64, even P^(5/3)<=N<P², and I the odd primes <=P. For i in I put G(i)={q prime: sqrt(P)<q<=P, q divides N-i}; put c(q)=#{i in I:q divides N-i}. Thus each |G(i)|<=3. For dyadic lower endpoints Q,S>=sqrt(P)/2, and an arbitrary subset B of high prime sinks in [S,2S), define

    W_B(Q,S) = sum_{q in I∩[Q,2Q), q>sqrt(P)} c(q)*|G(q)∩B|.

This is the actual number of paths i→q→s, counting every root i, even when multiple paths lead to the same sink. It measures cross-row traffic, unlike the preceding depth-two within-row injectivity. No independence of the two steps is assumed.

Fix beta,delta>0, 2Q<=P^(1-beta), and write L=log P. Under the effective size conditions below, if

    (I) QS/N >= P^delta                         (product-long rectangle),

then uniformly in N, Q,S,B,


    W_B(Q,S) <= [75008(e+1)/(beta delta²)] P/L³ + 9.    (1)

If instead

    (II) Q/S >= P^delta, P^delta >= 2           (descending separated rectangle),

then

    W_B(Q,S) <= [16/(beta delta)] P/L² * sum_{s in B}1/(s-1)
              <= [256/(beta delta)] P/L³.              (2)

The second bound does not require QS>N. In either rectangle (even without (I),(II)) the uniform sparse-sink estimate

    W_B(Q,S) <= 4P/(beta Q L) * |B|(1+Q/S) + 9         (3)

also holds. The constants are intentionally crude, but the logarithmic power is new here: genuine two-step traffic is O(P/log³P) per dyadic rectangle in the indicated sectors, including ascending rectangles in (I), with *no* factor N/phi(N). Equation (1) follows from actual prime-prime cofactor arcs and arithmetic cancellation, not from the rectangle multiplicative-energy bound. In particular a narrow strip of large equal exponents cannot carry macroscopic path mass (section 5). The first unsupported region includes ascending rectangles with short cofactor windows, and near diagonals below the product-long threshold; the terminal beta→0 boundary is also not covered by (1).

## 2. Two-root prime-pair sieve with exact admissibility factors

Define F(n)=prod_{p|n, p>2}(p-1)/(p-2). For an integer a>=1 coprime to N, count integers s in any interval of length at most X>1 for which both s and N-a*s are positive primes. At each odd prime p the zero set of s*(N-a*s) has one root when p|Na, and two otherwise: s=0 always; if p does not divide a then s=N/a is the other root, coinciding with zero precisely if p|N; if p|a then p does not divide N and the second form has no root. There is no identically-zero form, by gcd(a,N)=1. Exceptional small prime outputs cost at most 2z for z=X^(1/3), since both affine functions are injective.

Consequently the complete elementary Selberg argument of `wallii-shifted-prime-energy-effective-20270102.md` applies with exactly the same root counts and loss factors and no dependence on the coefficients: h(d)=nu(d)/d, k(d)=prod_{p|d}(1/h(p)-1), G=sum_{d<=z}1/k(d) over supported squarefree d, diagonalized optimum 1/G and |lambda_d|<=1. For clarity, the lower bound G>=log²(z)/(512 F(N)F(a)) is obtained by independent inclusion of primes <=z^(1/8), with inclusion probability nu(p)/p and expected log product <=(1/2)log z; half of the total weight remains. The Euler product is at least log²(z^(1/8))/(4F(N)F(a)). CRT discrepancy <=nu([d,e]) yields remainder <=z²(1+log z)²; the previously verified elementary remainder maximum after normalization is <80. Thus

    #s <= 4688 F(N)F(a) X/log²X.                        (4)

The scale X may exceed the actual interval length; shortness of the actual intersection does not invalidate an upper bound. No positive prime density or lower sieve is being invoked.

## 3. Uniform cancellation by averaging the admissible cofactor

We need to sum F(N)F(a) only over gcd(a,N)=1, and the admissibility removes the arithmetic inflation factor. This is the new quantitative transfer.

Put f(d)=mu²(d)*prod_{p|d}1/(p-2) for odd d, zero for even d. Then F(a)=sum_{d|a}f(d). Define A_j=prod_{p>2}(1+(F(p)^j-1)/p). Positive divisor expansion gives sum_{n<=Y}F(n)^j<=A_j Y for Y>=1. In particular A_1<=exp(1/2), A_2<=exp(3/2): use (1+u)^2-1<=3u for u=1/(p-2)<=1 and the telescoping sum over all odd n>=3 of 1/[n(n-2)]=1/2. Also f(d)<=F(d)^2/d: for squarefree odd d this follows locally from p/(p-2)<=((p-1)/(p-2))², and other d have f(d)=0. Partial summation then gives sum_{d<=Y}f(d)<= A_2(1+log Y).

Möbius inversion gives exactly |#{b<=T:gcd(b,N)=1}-T phi(N)/N|<=tau(N) for any real T>=0. Use the divisor expansion and this estimate termwise:

    F(N) sum_{a<=Y, gcd(a,N)=1} F(a)
       <= F(N) (phi(N)/N) A_1 Y
          +F(N) tau(N) A_2(1+log Y)
       <= e Y + F(N)tau(N) exp(3/2)(1+log Y).          (5)

Here F(N)phi(N)/N<=e^(1/2) follows from the same odd Euler product, since (p-1)^2/[p(p-2)]=1+1/[p(p-2)] and the factor p=2 only decreases the product. This is uniform even at highly composite N, with no exceptional modulus. The exact local averaging identity is the same at primes dividing and not dividing N: at p|N retain a≠0 mod p and multiply by F(p), obtaining average F(p)(1-1/p)=1+1/[p(p-2)]; at p∤N average F(p) at a=0 and 1 otherwise. Equation (5) proves uniformity without truncation heuristics.

For an explicit effective sufficient condition in (1), define

    C = prod_{p<2^12}(1-p^(-1/12))^(-2),
    exp(3/2) C² (1+2 log P) <= P^(1/3).                (6)

The elementary divisor bound tau(N)<=C N^(1/12) follows since k+1<=2^k<=p^(k/12) at p>=2^12, and for other primes the factor (k+1)p^(-k/12) is bounded by the geometric derivative sum. F(N)<=tau(N). For Y=N/S (S<=P in any nonempty rectangle), P^(2/3)<=Y<=P²; then (6) ensures the error in (5) is <=Y. Thus the left side of (5) <=(e+1)Y. Condition (6) is eventually true with an explicit, huge effective threshold, independent of N. Without (6) the exact preceding error (5) is available. No Siegel ineffectivity.

## 4. Arc and path counts

For each genuine q→s in the rectangle, write N-q=a*s. As N>=4P and q<=P, we have Y/4<=a<=Y, Y=N/S. If q does not divide N, then gcd(a,N)=1: any prime dividing both a and N must divide the prime q. For fixed a the admissible s interval has length at most X=Q/a. Condition (I) ensures X>=QS/N>=P^delta. Apply (4), then (5) and (6):

    #arcs with q not dividing N
       <= (4688 Q/(delta² L²)) F(N) sum_{Y/4<=a<=Y, gcd(a,N)=1} F(a)/a
       <= (18752(e+1)/delta²) Q/L².                    (7)

For such q, Montgomery–Vaughan Thm.2 applied to y=P,x=1, modulus q, residue N mod q yields

    c(q) <= 2P/[(q-1)log(P/q)] <= 4P/(beta Q L).

Here y>q and coprime residue hold; the interval (1,1+P] only enlarges I. Multiplying (7) gives (1). There are at most three high q dividing N, and each has exactly one possible root i=q and <=3 children. Their total cost <=9, as stated. The bound remains true with B arbitrary.

In region (II), any s dividing N has no predecessor q in the rectangle: q=s would be forced, whereas Q>=2S>s. Apply the same BT Thm.2 with x=1,y=2Q,k=s to count q<=2Q in residue N mod s. Since 2Q/s>=P^delta, count <=4Q/[(s-1)delta L]. Restricting to B and multiplying by the owner cap gives the first inequality (2). If exceptional q|N occurs, note that gcd(s,N) may still be 1; its c(q)=1 is bounded by the same owner cap because 4P/(beta Q L)>=1 whenever 2Q<=P^(1-beta): P^beta>=beta log P and P/Q>=2P^beta. Thus there is no exceptional error needed in (2). Also applying Thm.2 with k=1 gives <=4S/log(2S) primes up to 2S. Their reciprocal sum over [S,2S) is <=8/log(2S)<=16/L. This proves the second inequality (2). Finally, for any s in B all predecessors lie in a single arithmetic progression of difference s, with at most 1+Q/S values in [Q,2Q). Use the owner cap and allow 9 exceptional paths. This proves (3).

## 5. Two applications to concentration, and exact remaining gap

(i) For fixed beta,delta>0 consider all paths with q<=P^(1-beta), q*s>=P^delta N, and logarithmic exponents satisfying |log_P q - log_P s|<=rho. Use dyadic Q,S containing q,s. At sufficiently large P, QS/N>=P^(delta/2), and 2Q<=P^(1-beta/2). For each Q dyad at most 2rho L/log 2+4 S dyads intersect the strip. Number of Q dyads <=1+L/log 2. Equation (1) therefore gives count <= C_{beta,delta} P/L*(rho+1/L)+O(L²). For every fixed beta,delta the normalized two-step traffic near equal exponents in the product-long sector vanishes as rho→0 after P→∞ (or uniformly for rho=o(1)). Similar counting covers any fixed straight line of finite slope. This is quantitative absolute-continuity control of exponent-pair traffic in the specified sector, not a claim about all high-child paths. Region (II) yields the analogous bounded dyadic density for separated descending paths even below the product threshold.

(ii) A separate elementary bound applies to an arbitrary sparse sink set B with s>=P^u and |B|<=P^(u-zeta), where 1/2<=u<=1 and zeta>0 fixed. Restrict also to intermediates q>=P^u. In any dyadic Q band intersecting this range, Q>=P^u/2, the unconditional integer bound c(q)<=1+P/q<=2P/Q applies. Each s in B admits at most 1+Q/P^u predecessors in that band. Hence at most 6P^(1-u)|B| traffic per band, and over all bands at most 6(1+L/log 2)P^(1-zeta)=o(pi(P)). This does not require the product or descending conditions, nor terminal deletion, but does require both q and s above P^u: a small intermediate q could otherwise attract many owners. This explicitly limits one common-core scenario across distinct roots.

**First unsupported analytic step:** for ascending exponent pairs q<s P^(-delta) with QS/N below P^delta, the switch X=Q/a~QS/N may have length <1, so (4) provides no log gain; applying BT to q mod s then also gives no useful log denominator because q-range length <s. Even within covered sectors, (1)–(3) do not force the saturation-dependent *lower* path traffic outside/inside these rectangles and do not imply a nonzero uniform M2/M3 deficit. The cap integrated over O(L²) rectangles is only O(P/L), not o(P/L), and its large constants are not suitable for the critical 7/6 budget. Do not infer a global contradiction from local injectivity or these density bounds. A next viable target is an averaged determinant/reciprocal estimate in ascending short windows, or a lower second-generation log mass law under BadFamily that forces concentration on a shrinking set covered by (i) or (ii).

## 6. Finite diagnostics, Lean, coverage

Companion `goldbach_sieve0607_check.py`: exact residue cases for p<=101 verify both root counts and the local cofactor cancellation (including p|N); actual factorization of N-i on 84 even heights for seven prime P up to 20011 checks cofactor switch identities, gcd(a,N), path counts, and the arbitrary-subset spacing estimate. Output: local residue cases=75968; heights=84; actual arcs=37514; paths=26109; random sink-subset rectangles=2909; zero failures. These tests check discrete algebra and geometry, not asymptotic sieve validity. No Lean executable local, no claim that analytic inequalities are formally verified. No additional paid API calls, workflow modifications, or paid reruns.

Bibliographic coverage: Ford §4 supplies the nonnegative quadratic Selberg proof template and CRT remainder; exact local loss factors and uniform finite constant follow from the repository proof plus checked new root computation. Montgomery–Vaughan Thm.2 applies to both intervals with their own modulus/length and coprime residue, not to reciprocal prime sums in ascending short windows. No new black-box candidate is used.

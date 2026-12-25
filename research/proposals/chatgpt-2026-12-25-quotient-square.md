# Mur II. Pointwise terminal strip by sieving the quotient and the modulus together

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-25
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a via [shared residues](https://github.com/paulbado/Goldbachproof/blob/f38e0eae6e439a796899607d5a597926a114cf3e/research/proposals/chatgpt-2026-12-25-crowded-fibres.md)
- **Task ID:** issue #1, Lemma Ω terminal range and cubic boundary
- **Status:** proposed proof, independent review requested. Pointwise on a short strip only.
- **Assumptions:** PNT, elementary CRT, finite Fourier analysis and divisor estimates. The square and the shifts are detailed below.
- **Dependencies:** [#99 §2 proof of (2)](https://github.com/paulbado/Goldbachproof/blob/e15e1e9b86955099acd7e415c3ea4723cd3f9d3b/research/proposals/chatgpt-2026-12-25-cubic-band.md) for the elementary second derivative estimate. Compare the Selberg square in [#77 §1](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md). The mean corollary uses the small-base argument of shared residues §1. Its adaptive version uses §§3–5 of that note, and only the extension above the cube root needs #99 §§1–6.

## Statement

For real P tending to infinity put L=log P, a=.999992. For **every** even N with P^(5/3)<=N<=P^3.01 we propose

    sum_(odd prime l<=P) sum_(prime P^a<q<=P) ord_q(N-l) log q <= .55 P.  (1)

Consequently on this whole range any set of at least ceil(P^.999988) distinct even heights has mean V_P >= .03 P/L, where V_P counts odd prime labels l<=P with a prime divisor >P of N-l.

With the same buffered failure as in shared residues C, the exceptional set up to X for all 5<=p<=N^(1/3) has size O(X^.333330). Including the upper-band estimate of #99 extends this to **all 5<=p<=sqrt(N)** with size O(X^(1/3-0.00000005)). The last gain is very small and the starting point is not evaluated.

## Proof or derivation

### 1. Equidistribution on two residue coordinates

Take P^a/2<=Q<=P and any subinterval of (Q,2Q]. For d<=P^.016, any two residues b,c modulo d, the count of integers x in this subinterval satisfying

    x=b mod d,   floor(N/x)=c mod d

is its length divided by d², with error O(P^.95). For d=1 this is trivial. Otherwise write x=b+dn. The second event is the arc [c/d,(c+1)/d) for N/(dx) modulo one.

For 1<=r<=P^.1 the exponential sum over these consecutive n with phase f(n)=rN/(d(b+dn)) is O(P^.91), uniformly on subintervals. Put K=log N/L. If K<=2.5 then |f''| is comparable to rNd/Q³, between constant multiples of P^(-4/3) and P^(-.38). The second derivative test bounds the sum by O(P^.81+P^(2/3)).

For 2.5<K<=3.01 difference once with shifts 1<=h<=H=floor(P^.2). The second derivative of f(n+h)-f(n) is comparable in absolute value to rNd²h/Q^4 on the overlap, by integration of the fixed-sign third derivative. This lies between constant multiples of P^(-1.5) and P^(-.65) since .1+3.01+.032+.2-4a<-.65. Each shifted sum is O(P^.75). For the original sum S, extend by zero, average the H translates and use Cauchy on an interval of length O(P). Expanding the square gives

    |S|² << P²/H + P max_(1<=h<=H) |shifted sum| << P^1.8.

For clarity, convolve the enlarged and contracted arcs (move each end by P^(-.05)) with the integral-one Fejér kernel of order floor(P^.1). Outside that distance from zero its integral is O(P^(-.05)) by the squared sine bound. Adding or subtracting this constant gives upper and lower bounds even at endpoints. The change in the constant term is O(P^(-.05)), and nonzero coefficients are O(1/r) by integration of the interval. Thus the discrepancy is O(P^.95 + P^.91 L), as claimed.

### 2. The local factor has no singular correction

Fix an integer h>=0. Sieve the two numbers

    x,     R_h(x)=N-x(floor(N/x)-h).

For each prime s the residues (b,c) with s dividing their product comprise all s pairs with b=0 and exactly one c for each nonzero b. This holds even if s divides N. Therefore for squarefree d<=P^.016 the count on length Z is

    Z g(d) + O(P^.95 product_(s|d) (2s-1)),     g(s)=(2s-1)/s²

with multiplicative g. Take D=P^.008. The Selberg upper square gives at most

    Z/G(D) + O(P^(.982+o(1))),    G(D)=sum_(j<=D squarefree) product_(s|j) g(s)/(1-g(s))

for the number where both numbers are prime and >D. Indeed square the sum of lambda_i over squarefree i<=D dividing the product. With k(j)=product g(s)/(1-g(s)), the main quadratic form is sum y_j²/k(j), y_j=sum_(j|i) lambda_i g(i). Choose y_j=mu(j) k(j)/G(D), where mu is Möbius. Inversion gives lambda_1=1 and |lambda_i|<=product_(s|i)(1-g(s))^(-1)<=4^omega(i) with omega counting distinct primes. There are <=D² lcm pairs, each with at most D² P^o(1) residue pairs. This gives the stated error since .95+4(.008)=.982.

Here G(D)~(log D)²/2. To see this, divide the Dirichlet series of the squarefree coefficients by zeta(1+z)². Its product factors are (1+k(s)s^(-z))(1-s^(-1-z))², absolutely convergent near zero after subtraction of the constant term in each factor since k(s)=2/s+O(1/s²). At zero each factor is exactly 1. Convolving with sum_(m<=U) tau(m)/m ~ (log U)²/2 gives the assertion by dominated convergence, with tau the divisor count. This last asymptotic also follows by summing the harmonic series twice.

### 3. Uniform cost

An incidence q|N-l has the unique representation l=R_h(q) with h=floor(l/q) in [0,P/Q] on the dyad. Labels <=D cost O(D L) over all q by summing log(N-l). For the rest, §2 on length at most Q gives an upper bound 3Q/(.008 L)² per h for sufficiently large P because .982<a. Use at most P/Q+1 choices of h. Sum over at most (1-a)L/log 2+1 dyads with sum Q<=2P, and multiply by L. The first-power cost divided by P is at most

    3(1-a)/(.008² log 2) + o(1) < .542 + o(1).                          (2)

Higher powers cost o(P) pointwise. Only j=2,3 are possible since 4a>3.01. Repeat shared residues §3 with A=N/Q^j. Here A<<P^(3.01-2a)<P^1.02 for large P, so its small-quotient count for A<=P^.4 and its second derivative arc bound otherwise both apply (P/Q^j=o(P^(-.1))). On each dyad there are O(P^.91) possible bases even counting integers. This proves (1).

### 4. Consequences

For M>=P^.999988 use shared residues §1 with w=1, T=4 and low cutoff P^a. Its discrepancy per dyad divided by P is O(L sqrt((1+Q²/P)(1/M+4L/Q))). This still sums to o(1) by 2a<1+.999988, a<1 and Q>=L^10. The higher-power ones cost O(P^a L), also o(P). Thus the mean cost up to P is <=(1.55+o(1))P. Each nonwitness consumes at least (5/3-o(1))L. Since 1-1.55/(5/3)=.07, the stated mean follows by PNT.

Round p to P as in shared residues §5. For p<=N^(1/3), N>=P^(5/3) for large P. Use the mean just obtained through P^3.01 and sum the geometric anchors up to 1.001 X^(1/3). This costs O(X^(.999988/3)). For P^3.01<N<=P^20 use shared residues A with P<X^(1/3.01), and above P^20 use its §4 as in C. Bounded p are handled there as well. All these exponents are strictly below .333330.

For the extension take epsilon=.00003. For p<=N^(1/(3-epsilon)) the same proof costs at most O(X^(.999988/(3-epsilon))) plus the smaller terms. For N^(1/(3-epsilon))<=p<=sqrt(N) use #99 §6, upper band only, costing O_epsilon(X^(.34-.02/(3-epsilon))). Both exponents are strictly below 1/3-0.00000005. This uses a fixed epsilon, with a very large but fixed path length.

## First unsupported estimate / gaps

The proof requires audit of the two-coordinate discrepancy and of the numerical losses in the square. The density constant in (2) before multiplying by 1-a is over 67000. The estimate cannot cover the full middle range. In particular (1) provides no pointwise replacement for the low-base mean. No isolated bad height has been excluded.

## Quantitative gain (or quantified obstruction)

The pointwise strip now includes the cubic endpoint and uses the actual integer quotient. The separate bound O(X^(1/3)/log² X) in shared residues C becomes a fixed power saving. No comparison of effective thresholds is implied.

## Next action

Retain the exact local factor and test how far larger sieve levels can be reached by averaging the error over the admissible residue pairs instead of taking their maximum.

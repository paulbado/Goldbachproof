# Full-composite transfer via a third smoothed divisor weight

27 December 2026 — research note for PR #138. This is a proposed unconditional proof, pending independent review and formalization. It builds on the preceding small-cutoff cancellation and the uniform two-linear-form upper sieve in this branch. It does NOT assert Goldbach or positivity of the remaining large-modulus sum.

## Statement

Let P be a prime tending to infinity, N even with 2P <= N <= 4P, I={odd primes i<=P : gcd(i,N)=1}, and a=N-i. Write L=log P, ell=log L. Let D=floor(sqrt(P)/L^B), for a sufficiently large fixed B in the small-cutoff cancellation result. For x>1 define
    U_x(a)=sum_{d|a,d<=x} mu(d),
    W_{x,j}(a)=sum_{d|a,d<=x} mu(d)(log(x/d)/log x)^j (j>=1).
Take s=200, and K_D=U_D W_{D,1} W_{D,s}.
Then, uniformly in N,
    sum_{i in I, N-i composite} |K_D(N-i)| = O_B(P/L^(5/2)).
In particular, with G(P,N)=#{i in I : N-i prime},
    G(P,N)=sum_{i in I} K_D(N-i)+O_B(P/L^(5/2)).
This replaces the former low-factor-count restriction by an all-composite estimate. It changes the score itself.

### Dependencies

Use the branch's small-cutoff estimate sum_{i in I} U_D(N-i)=O_B(P/L^5). Also use its two-linear-form upper sieve: with R=O(ell), Z=P^(1/(3R)), k odd, gcd(k,N)=1 and k<=4P/Z,
    #{v prime : N-kv in I} << H(N) h(k) R^2 P/(k L^2),
where h(k)=prod_{q>2,q|k}(q-1)/(q-2), H(N)=h(N)<<1+ell. The estimate only needs log(P/k) >= L/(3R)-log 4 and loglog(kN)=O(1+ell), so the fixed constant in R=O(ell) may be increased. The cited upper sieve is Myers, A generalised Kummer's conjecture, Glasgow Math. J. 52 (2010), 453–472, Lemma 5.4 (Halberstam–Richert upper sieve). No lower bound for pairs is assumed. The reciprocal prime sum over any interval contained in [Z,4P] of multiplicative ratio <=exp(V) is <<R(1+V)/L, including an h(u)<=2 factor, by dyadic Chebyshev.

## Proof

Throughout a is odd, P<=a<=4P, gcd(a,N)=1. Write omega(a) for distinct prime count, Omega(a) for prime count with multiplicities, b=rad(a). All three sums use only squarefree divisors of b. Each normalized summand has absolute value at most 1, so |K_D(a)|<=8^omega(a).

1. Complementary-divisor cancellation. For squarefree b>1, sqrt(b) is not a divisor. If omega(b) is even, mu(b/d)=mu(d), hence U_{sqrt(b)}(a)=0 since the complete mu sum vanishes. Define J_x(a)=sum_{d|a}mu(d)(log x-log d)_+. If omega(b) is odd, pairing d and b/d gives
    2J_{sqrt(b)}(a)=sum_{d|b}mu(d)log(sqrt(b)/d)=Lambda(b).
Thus J_{sqrt(b)}=0 for b composite and odd omega(b). The map log x -> J_x(a) is 2^omega(a)-Lipschitz.

2. Very many factors. Set R=floor(30 ell), y=exp(L^(19/20)), y0=exp(L^(1/100)). For odd a with Omega(a)>R, use injectivity i->a and
    sum_{a<=4P, odd, Omega(a)>R}8^omega(a)
    <=2^(-R) sum_{a<=4P,odd}8^omega(a)2^Omega(a)
    << P L^(15-30 log 2).
Indeed f(a)=8^omega(a)2^Omega(a) on odd integers has f=1*g on that multiplicative monoid, with g(q)=15, g(q^e)=8*2^(e-1) for e>=2 and g>=0. Bound the sum by X prod_{3<=q<=X}(1+sum_{e>=1}g(q^e)/q^e) << X(log X)^15, using the local factor 1+15/q+O(q^-2) and Mertens. The resulting exponent is less than -5.7.

3. Many small distinct factors. If a has at least s distinct primes q_j<=y, split its squarefree divisors into the subsets of these s primes and subsets of the remaining primes. In the unnormalized W_{D,s}, the inner alternating sum is an s-fold finite difference of t_+^s with steps log q_j. Its absolute value is at most s! prod_j log q_j, by iterated integration of the bounded a.e. s-th derivative. Therefore
    |W_{D,s}(a)| <= 2^(omega(a)-s) s! prod_{j=1}^s(log q_j/log D)
                  <<_s 2^omega(a) L^(-s/20).
This bounds |K_D(a)| by O_s(8^omega(a)L^-10). The elementary mean bound sum_{a<=X}8^omega(a)<<X(log X)^7 follows from the nonnegative divisor expansion 8^omega(a)=sum_{d|a}mu(d)^2 7^omega(d) and Mertens. The contribution is O(P/L^3).

4. Radical proximity for the remaining rows. Now Omega(a)<=R and there are <s distinct primes <=y. Remove rows divisible by q^2 for any prime q>y0: their weighted contribution is
    << 8^R (P/(y0-1)+sqrt(P)) = o(P/L^A)
for every fixed A, by counting integers divisible by squares. Remove prime powers (O(sqrt(P) log P) integer count, each weight <=8^R), also negligible. All repeated prime factors now have q<=y0. Thus log(a/b)<=R log y0, and, uniformly in a,
    |log D - (1/2)log b| <= C_B T,
    T=1+ell+R L^(1/100).
In particular T=o(L).

5. Restricted harmonic sum. For c=4 or 8,
    sum_{k: all q|k odd and <=4P,
           #{q|k : q<=y}<s} c^omega(k) h(k)/k
    <<_s (1+ell)^(s-1) L^(c/20).
There is no product cutoff in this upper bound. For each included prime q the local positive-exponent weight is c h(q)/(q-1); the elementary symmetric sums for <s small primes are bounded by O_s((1+ell)^(s-1)), by Mertens. For q>y the unrestricted Euler product is O(L^(c/20)), since sum_{y<q<=4P}1/q=(1/20)ell+O(1).

6. Odd omega(a). Since prime powers have been removed, omega(a)>=3. Step 1 gives |K_D(a)|<<_B (T/L)8^omega(a). Choose a largest prime factor v of a; v>=P^(1/R)>Z. Put a=kv, so k<=4P/Z and gcd(k,N)=1. Bound 8^omega(a)<=8*8^omega(k). Drop restrictions on v after applying the two-linear-form sieve, and on k except those of step 5:
    sum 8^omega(a) << H(N)R^2 P L^(-2) (1+ell)^(s-1)L^(8/20).
Thus the odd contribution is
    <<_B H(N) R^2 (1+ell)^(s-1) T P/L^(3-8/20).

7. Even omega(a). Step 1 gives U_{sqrt(b)}(a)=0. Hence |U_D(a)| is at most the number of squarefree divisors d|a in the common window
    D exp(-C_B T) <= d <= D exp(C_B T).
For each such d, both d and a/d are >=P^(1/3) for all sufficiently large P, since T=o(L), D=P^(1/2+o(1)), a>=P. Each has at most R prime factors counted with multiplicity. Choose largest prime u|d and v|a/d; both>=Z. Since Z>y0, these primes are distinct and neither repeats in a. Write d=uc, a/d=vf, so a=ucfv. (The letter c here is a cofactor, unrelated to the numerical parameter in step 5.) Because both normalized W weights are <=2^omega(a) in absolute value, their product is <=4^omega(a)<=16*4^(omega(c)+omega(f)).
For fixed c,f,u, apply the sieve in v with k=ucf. Original tuples have k<=4P/Z and gcd(k,N)=1. Use h(ucf)<=h(u)h(c)h(f). Then sum over u in [Z,4P] intersected with [D exp(-C_B T)/c, D exp(C_B T)/c]. Its h(u)/u sum is <<_B R(1+T)/L. For c,f separately drop product restrictions and apply step 5 with numerical parameter 4: each has fewer than s distinct primes <=y. We have counted a superset of the original tuples with nonnegative weights, yielding
    <<_B H(N) R^3 (1+T)(1+ell)^(2(s-1)) P/L^(3-8/20).

8. Combine. Since T=O((1+ell)^2 L^.01), R and H(N) are O(1+ell), both steps 6 and 7 are O_B(P/L^2.5): before absorbing fixed powers of ell the exponent is -2.59. The discarded contributions are smaller. Prime a>=P>D has K_D(a)=1. This completes the proposed full-composite transfer proof.

## Exact remaining obstacle

For squarefree m define
    lambda(m)=sum_{d,e,f<=D, lcm(d,e,f)=m}
      mu(d)mu(e)mu(f) [log(D/e)/log D] [log(D/f)/log D]^s.
For nonsquarefree m it vanishes; |lambda(m)|<=7^omega(m). For m<=D, fix e,f|m. If lcm(e,f)>1, a prime dividing e or f may be toggled in d without changing the lcm; the mu(d) sum cancels. For e=f=1, d=m, hence lambda(m)=mu(m). Let B_m=#{i in I : i≡N (mod m)}. Every contributing modulus divides a<=N-3 and is coprime to N. Expanding the score and applying the earlier small-cutoff cancellation gives
    G(P,N)=sum_{D<m<=N-3, gcd(m,N)=1} lambda(m) B_m
           +O_B(P/L^(5/2)).
This is an exact reduction with a power-saving absolute error, not a positive lower bound.

For N=3p+3 and P the next prime after p, the band 2P<=N<=4P holds for sufficiently large p by the prime number theorem. A uniform lower bound for the displayed signed large-modulus sum by c P/L^2, c>0, would establish Goldbach for this family for sufficiently large p. A finite-range certificate covering the actual threshold would still be needed for an all-p assertion. Neither this lower bound nor the finite-range certificate has been obtained here. In particular, ordinary Bombieri–Vinogradov controls the initial segment, not the whole tail up to N-3. The third weight increases the algebraic complexity of lambda; the support cap N-3 nevertheless remains exact.

## Status

New candidate lemma: full-composite transfer, no restriction on omega or Omega of a. The proof above is on paper, with dependencies stated; independent mathematical audit and Lean verification remain to be done. The constants and threshold may be enormous (s=200); this is an asymptotic argument. Novelty relative to the literature is not established. The overarching case I is not declared closed. No change to main.

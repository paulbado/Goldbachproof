# Mur II. Sampling on rectangles and uniformity under height-dependent cutoffs

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, via [#97](https://github.com/paulbado/Goldbachproof/tree/88e197419d7c7db1d0282d3990080f817a863532)
- **Task ID:** issue #1, concentration at a selected cutoff, intermediate spans
- **Status:** proposal for independent review. Only an exceptional-set result.
- **Assumptions:** the PNT, smooth Poisson summation, Parseval and divisor inputs of [mean-spacing](chatgpt-2026-12-23-mean-spacing.md) §§1–4,6. The global application also uses §5 of that note. The local assertion is independent of §5.
- **Dependencies:** #97 at the SHA above, including its low-prime and switched tail arguments. Compare the earlier [adaptive-cutoff transfer](https://github.com/paulbado/Goldbachproof/blob/a338e3681585afdc7735fea6fcde4ddd74804ea1/research/proposals/chatgpt-2026-12-23-adaptive-cutoffs.md).

## Statement

For any real P tending to infinity, L=log P, take even N in [.99 P^(5/3), P^(7/4)] and the count V_P(N) of odd primes l<=P for which a prime >P divides N-l. For **every** 0<=s<=.1 put m=.509+s/2. Among any set of at least ceil(P^m) such heights contained in an interval of length 2P^(1+s), the mean of V_P(N) is at least .0035 P/L. The asymptotic threshold is independent of s.

Call an even N>=4 exceptional if there exists a real p in [N^(4/7),N^(3/5)] for which fewer than .001 p/log p odd primes l<=.9998p give a prime divisor above 1.0002p of N-l. These cutoffs may be chosen independently, after inspection.

* There are O(X^.3594) such N<=X.
* In [X,2X], for each .6<=h<=22/35, **every** interval of length X^h contains O(X^(.0054+h/2)) such N. In particular the bound is O(X^.3054) at length X^.6. The implied constant is uniform in h and the interval.

## Proof or derivation

### 1. A moving coefficient over a longer window

Take the worst ceil(P^m) heights. Use #97 with R their number, n0 the smallest half height and X0=2n0. Thus .99 P^(5/3)<=X0<=P^(7/4). The low cutoff a=(1+m)/2-.0001 and the switched tail are unchanged. No proof uses primality of P. The constant .99 alters a log by O(1), and the shifted heights are within o(X0) of X0.

Put F=ceil(P^s). In #97 §2 partition y=Q/q in [1/2,1] into F intervals of equal length in addition to the J equal arcs for theta. Denote occupancies by w. With Y=X0/(UQ) and B=Q/U we claim

    sum w² << U Q (1+B/(F H)) P^o(1),                                  (1)

assuming F<<Y and Y<<B/H. Indeed the diagonal is unchanged. For q'=q+bd counted with q in the same rectangle, d<<B/F. At fixed b,d the same bound (1+A)(1+Q/(J A)) holds up to constants, A=X0 d/Q², using all residues and ignoring y after restricting d. The positive differences for one b therefore cost

    << B/F + B Y/F² + B Q/(F J) + B Q log(2B)/(J Y).

This proves (1) by the two hypotheses, J>=H and B<=Q.

Use the coefficients of #97 §3 with all these heights and integral n0. To avoid a clash of symbols, write the offset polynomial as G. Its offsets are bounded by FP. The bound (2) of #97 holds for coefficients and **their derivatives divided by F**. The common shift is unchanged, derivative weights are bounded up to P^O(xi) and all nonzero offset differences still have P^o(1) divisors.

On each y interval I use the inequality

    sup_I |g|² << F integral_I |g|² + F^(-1) integral_I |g'|²,

which follows by scaling the unit interval. For each arc take the theta supremum inside these integrals as in #97. Summing over all rectangles and all b,j costs O(F J²) times the bound for the coefficients at one k, up to the suppressed factors. There is only one F, since the y integrals are disjoint. Using (1) and dividing by H² R² yields

    error² << (F U Q + P Q/U)(U+U²/R) P^(O(xi)+o(1)).                   (2)

This is an estimate over all samples. A rectangle itself need not have near-average occupancy.

### 2. Levels and budgets

Take

    z=min((2+m-s-t)/3, (2-s-t)/2)-.0002,    a<=t<=1-tau.

The switch is at b=2-2m-s=.982-2s, which remains above a=.7544+s/4 even at s=.1. At u<=z the exponents to check are

    t<1,    t+u<1+m,    s+t+2u<2,    s+t+3u<2+m.

The last two follow from the level with fixed margins. Also t+u<=1.5-s/2-.0002<1+m and s+t+u<5/3, hence F<<Y. As t>=.7544>7/4-1 we also have Y<<B/H. This covers small b-denominators as well as the top dyad of denominators. The use of b as the switch here is separate from its use as a denominator in §1.

The log cost after the endpoint limits is

    C(s) = a + 6 log((2+m-s-a-.0006)/(3m-.0006))
             + 4 log((2m-.0004)/(1-s-.0004)).

Its second derivative is

    -6(.75)²/(1.754-.75s)² + .5/(.5088+.5s)² + 4/(.9996-s)² > 0.

Indeed the negative term has magnitude <2 and the last term exceeds 4. The rational logarithm check gives C(0)<1.65972 and C(.1)<1.65666, so C(s)<(5/3)(1-.0035) throughout. This proves the first assertion as in #97 §6. The proof is uniform since every margin before the terminal limit is uniform for fixed tau.

### 3. One exceptional set

The global result of #97 likewise holds for [.99 P^(5/3),P^(7/4)] and real P. In the bottom clipped block take X0=.99 P^(5/3) and use K=5/3 in exponent comparisons, which only require X0 comparable to P^K. The rest is unchanged.

Choose P as the first power of 1.0002 at least 1.0002p. Then P<=(1.0002)^2 p, so N>=.99 P^(5/3) and N<=P^(7/4). By PNT on fixed relative intervals, transferring the cutoff loses at most (.00060004+o(1)) p/log p labels. Consequently V_P(N)<.002 P/L for sufficiently large exceptional N. Summing P^.599 over geometric anchors P<=1.001 X^.6 yields O(X^.3594). The finite initial range is harmless.

For the local statement only anchors X^(4/7)<=P<=1.001 (2X)^.6 matter. If P>=X^h use s=0. Otherwise choose s with P^(1+s)=X^h. Then 0<s<=.1 since (22/35)/(4/7)=1.1. At this anchor the count in the interval is bounded by

    P^(.509+s/2) = P^.009 X^(h/2).

The geometric sum costs O(X^(.0054+h/2)), with no logarithmic loss. The s=0 portion costs O(X^.3054), within the same bound. This proves uniformity even for intervals selected after seeing the exceptional set.

## First unsupported estimate / gaps

These conclusions require the analytic inputs of #97. They do not turn a single exceptional N with many possible cutoffs into distinct heights. No effective starting threshold is supplied.

## Quantitative gain (or quantified obstruction)

At the largest relevant cutoff scale X^.6 the local exponent is .3054 for the same adaptive set that has global exponent .3594. Directly covering an interval by pieces of length P would instead give the exponent .6-(4/7)(1-.509)>.3194 at the smallest anchor. The saving comes from counting pairs before paying for coefficient variation.

## Next action

Investigate how the rank condition constrains concentration within these longer intervals. A uniform bound on the number of different cutoffs at a single height is a different question.

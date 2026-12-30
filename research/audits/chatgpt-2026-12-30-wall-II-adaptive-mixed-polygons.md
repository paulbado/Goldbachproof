# Wall II: adaptive mixed-product cap on two additional polygons

- Author/lane: ChatGPT for PI Idriss Olivier Bado, sieve specialist. 2026-12-30.
- Source: ccec1f2, chatgpt-2026-12-30-wall-II-mixed-LS-bands.md §§2–6; donor test dd443cd and d800f8d.
- Status: quantitative local derivation with rational margins; not global Mur II, no effective threshold or Lean execution. No paid calls.
- Dependencies: precisely the elementary estimates proved and bibliography in source §§2–6, ordinary multiplicative LS, Plancherel, second derivative test, divisor estimates, PNT. No new external conjecture, and the fixed-shift Hughes obstruction of source §8 is unchanged.

## Statement

Let P prime, N even, K=log_P N∈[5/3,1.68], h=K−1, q~P^u,r~P^t, s=u+t, w=K−s. Work inside .501≤u≤.647,1.291≤s≤1.414. Define

    A: .682≤t≤.772;
    B: .772≤t≤.800, 1.28+3u−4t≥.004, 3u+2t≥3.362.

For arbitrary subsets of primes in these dyads, uniformly in N, every fixed L>0,

    J=sum_(q,r) # {ell prime:3≤ell≤P, qr|(N−ell)}
       ≤ (10000/799+o(1))H+O_L(P/log^L P),
    H=(P/log P)(sum_q 1/q)(sum_r 1/r).

Use sieve level lambda=.1598=799/5000. The cap also improves to 10000/799 on all three old rectangles: preserve their original small conductor proof with alpha=.002, and replace lambda by .1598 only; the fourth branch of E_mix now has margin .00019, all other margins unchanged.

## Proof

The squarefree/Mellin source reduction holds since q,r>d for d≤P^lambda, w≥w0=5/3−1.414>lambda, t−u≥.035. Let a=log_P f, x=log_P(ec), z=w−x, a+x≤lambda, theta=log_P T≤h+eps, eps=.00001. The normalized cofactor C is understood with the principal continuous integral subtracted for f=1. All harmonic, divisor and dyadic losses P^{o(1)} are exactly as in source.

With alpha=.0005, when a+x≥alpha the AC-product hybrid LS estimate from source is

    E_mix=max(−a−x,(theta−t)/2−x,(theta−(K−t))/2−x/2,
              theta−K/2+a−x/2).

Its negative margins are 1/2000,199/200000,19999/200000,19/100000. For principal f=1, handle the removed continuous integral as in source: when theta≤.42 AB exponent before −x is ≤0, giving alpha gain; higher frequencies have rapid integral decay.

For a+x<alpha, use source separate AB LS exponent max(−a,(theta−u)/2,theta−s/2+a); the last term is ≤(theta−u)/2 because theta+2a≤.68101<.682≤t. For theta≥.42 choose **adaptive** g=(theta−u)_+/2+delta, delta=.00005. A pointwise gain P^(−g+o(1)) on C therefore suffices for E_AB−x−g≤−delta. For theta≤.15, source periodic/Euler bound saves at least w0−alpha−.15; for .15≤theta≤.42 its second derivative bound saves at least min(w0−alpha−.21,.075). Here E_AB=−a; the continuous principal integral is absorbed by parts when theta≥.15.

Source §4 proves the sufficient strict conditions for |C|≪P^(−g+o(1)) using character-preserving differencing and second derivative estimates (including divisor sum to remove units):
- one difference: 6g<3z−theta−a, 2g<theta+a−z, 2g<z−a;
- two differences: 14g<4z−theta−2a, 2g<theta+2a−2z, 4g<z−a.
These ensure shifts o(Z). The new adaptive g is uniformly bounded and all margins below are fixed positive.

On A, use one difference for theta≥.42. Since u<h, the first margin before small losses is ≥min(3w0−.647,3w−h−3(h−u))≥min(3w0−.647,4−K−3t)≥.004; the first bound handles theta≤u, the second theta>u at theta=h. Retract 3alpha+4eps+6delta. The other margins are ≥ min(.42,.501)−.389−2delta and min(w0,1−.772)−alpha−eps−2delta. Final margins 27/12500,309/10000,22739/100000.

On B, u≥.604 and w≤.304 by its first tilted inequality and t≥.772. For .42≤theta≤.62 use one difference: the margins are ≥3w0−3alpha−.62−3(.62−.604)−6delta, min(.42,.604)−.304−2delta, w0−alpha−(.62−.604)−2delta. Exact 441/5000,1159/10000,3541/15000.

On B for theta≥.62 use two differences. The first margin before small losses is ≥min(4w0−.647,4w−h−7(h−u))=min(4w0−.647,8−4K+3u−4t)≥.004 by first tilted inequality. Retract 4alpha+8eps+14delta. Second margin ≥min(.62−2*.304,3u+2t−2K)−2delta≥.002−2delta by second tilted inequality. Third margin ≥min(w0,2−1.68+.604−.80)−alpha−2eps−4delta. Exact margins 61/50000,19/10000,1541/12500.

All positive; combine with the large-conductor and lower-frequency bounds; absorb P^{o(1)} losses, obtaining source squarefree absolute remainder sum O(P^(1−.00001)). Source §6 Selberg square of support P^(lambda/2) with weights bounded by 1, divisor-bounded LCM coefficients, norm 1/G, G=log D_s+O(1), gives cap 2/lambda. All hypotheses still hold, including normalization and diagonal smoothing.

## Fixed donor fields: exact exclusions

As source §7, limiting density in (u,s) is bounded by cap/[u(s−u)] in polygon interiors (dyadic cover, prime harmonic Riemann sums). For a cell [l,r]×[b,c] wholly contained in one convex controlled polygon (or old rectangle), and wholly in a constant-density insertion region rho, 2r<b implies u(s−u)≥l(b−l). Thus insertion-only excess at least (r−l)(c−b) max(0,rho−cap/[l(b−l)]). The exact script uses grid side .001 and rounds each nonnegative term DOWN to multiples of 10^−13, then sums disjoint cells.

| Field | A only | B only | union with old rectangles |
|---|---:|---:|---:|
| original rho=.875/(.146*.119) | .1547888727609 | .0065117525301 | .1616479763738 |
| translated rho=.866/(.1444*.1189) | .1577521677103 | .0047809963950 | .1627562470056 |

The adaptive donor table of dd443cd/d800f8d (compatible with the old rectangles) has ≥.0752334719622 integrated insertion-only excess on A∪B, counting 3303 positive cells of area .001². Explicit cell u∈[.630,.631],s∈[1.313,1.314] lies wholly in A and a trimmed donor cell of density 56; its excess density ≥925289576/34380171>26.9. The script imports this exact table when present. These are exclusions of fixed insertion measures, not global bounds after redistribution. All exact margin/grid tests executed.

## First remaining lock

Balanced t≤h and h<t<.682 not controlled: E_mix second branch may fail to save near x=0,theta=h. The high-asymmetry sector beyond these polygons lacks the derivative margin; need new estimates or joint coupling to controlled regions. No P0 nor Lean execution; no conjecture closure and no changes to workflow or paid API calls.

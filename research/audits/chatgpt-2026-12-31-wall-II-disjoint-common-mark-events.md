# Additive common-mark gain by disjoint events and impossible triple terms

- Lane: ChatGPT sieve/distribution for PI Idriss Olivier Bado, 2026-12-31 UTC.
- Source: 0ca9e9b5043e391d273c3d6d1138595bfe5a33c7 and a70d878b41110d770828f86f5e9a00a2aaf379aa; source main 715bb7a. Independent analytic review pending, as for the new short-residual marked theorem. No paid calls/reruns/Lean.
- Status: exact conditional-on-that-theorem additional all-u BV gain, not Wall II or Goldbach proof.

Use the preceding short-residual theorem, lambda=.1599, W_min=.01, all grouped exponents in [.682,.99], K in [5/3,1.68]. Further additive gain on slabs s>=1.364 exploits two disjoint events on v=(N-ell)/(qr). The old one-mark event A is existence of a prime divisor p with exponent in (.182,c], c as in previous table. Define B to be existence of two distinct mark primes p1,p2, with exponents in disjoint bands (b1,c1],(b2,c2], both bands below or equal .182, and b1+b2>=.182. Thus p,p1,p2 would be three distinct primes with total exponent >.364; but log_P v<=K-s<=.316. Hence A and B are disjoint, independent of u,t, including for the harmonic cofactor measure on limiting cells (buffers smaller than the strict margin). We may switch BV on the complement of A union B, then bound the marked counts for A and B separately. This adds the two certified gains; it is NOT subtraction of overlapping events.

Improved B cofactor fraction: write L_i=log(c_i/b_i), n_i number of distinct divisors of v in band i. The generic Bonferroni bound
    1_B >= n1*n2 - binom(n1,2)*n2 - n1*binom(n2,2)
follows by checking n1+n2=2,3,>=4 when both positive. If 2b1+b2>=Khi-s_lo, the first triple term is identically zero (lower mark edges are open). Likewise if b1+2b2>=Khi-s_lo, the second triple term is zero. Let epsilon1,epsilon2 be indicators that these respective inequalities FAIL. By the same harmonic moments as 3ef9104, cofactor fraction of B is at least L1 L2(1-(epsilon1 L1+epsilon2 L2)/2). Marked tuple density <=D_full L1 L2. With S=s_hi, E_min(S)=2/(S+.5-5/3), D_full(S)=(2/.1599)log(2S-1)/S, additional gain is bounded below by
    [E_min(S)*(1-(epsilon1 L1+epsilon2 L2)/2)-D_full(S)]*L1*L2.

For these slabs t>=s/2>=.682, so group q,p1,p2 versus r. Minimum grouped lengths .5+b1+b2>=.682, .682; maximum <.99 follows hi/2+c1+c2<.99, hi-.5<.99. The exact script checks W_min>=.01, disjointness A/B, positive gain, and all geometric margins. Every gain rounds downward by rational log bounds.

|s slab|mark 1|mark 2|epsilon1,epsilon2|additional G|
|---|---|---|---|---:|
|1.364–1.37|.070–.104|.123–.182|1,0|.4393|
|1.37–1.38|.064–.094|.123–.182|1,0|.3689|
|1.38–1.39|.063–.087|.119–.179|1,0|.3058|
|1.39–1.40|.073–.096|.109–.160|1,0|.2256|
|1.40–1.41|.080–.102|.102–.144|1,0|.1598|
|1.41–1.414|.082–.106|.106–.136|0,0|.1759|

This gives additive weighted gain 6030199/312500000=.0192966368 on [1.364,1.414]. Same impossible-triple observation improves three EXISTING earlier double-mark bands (no new event there): the second triple term always vanishes, so the gain is replaced as follows, all other table entries unchanged:
    [1.34,1.35]: .2679 -> .5357;
    [1.35,1.36]: .2128 -> .4256;
    [1.36,1.364]: .1935 -> .3865.
The extra weighted gain from these replacements is 3768407/500000000=.007536814. Therefore NEW total all-u weighted subtraction from pure BV product envelope over [1.291,1.414] is .1628868585 (replaces .1360534077, not added to it). The high-t separate bound unchanged; still no summing high and all-u.

First remaining lock: incorporate these inequalities and true marks into a sharp joint capacity certificate; prior fixed donor refutation (373e1e1,62f8914) persists with stronger bounds. Neither relative unmarked cap26 nor the missing uniform dispersion follows. Asymptotic only, no effective numerical P0.

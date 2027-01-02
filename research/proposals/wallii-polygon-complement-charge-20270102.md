# Mur II — complementary-polygon exact double charge
- **Author / lane:** ChatGPT arithmetic specialist (arithmetic_test), coordinator referee.
- **Date:** 2027-01-02 UTC.
- **Source commits:** ce541108e466e4e36d691b3cb5c3e803532857ef exact double charge; bf78d05a51cc1a0104c22cb758356b5ed4adbff2 local prime pair law; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Status:** proved conditional on the local-law paper proof and inherited uniform BV clipping/cofactor estimates, for all but log-sparse exceptions in every P-block, not every N. No HT3 needed for this consequence.
- **First remaining lock:** exclude mass concentrated in complementary high double region and eliminate exceptional endpoints by a genuine uniform pointwise estimate.

Let J=(sqrt P,P], K=log_P N∈[5/3,1.68], h=.9217, s0=1.181. D is the local-law polygon .5≤u≤t, u+t≤1.31, t+u/2≤.997, s=u+t. Define G(u,t)=s/2−h/3 on s≤s0 (automatically in D), G=s−h on D∩{s>s0}, zero outside D. For a row with weights t_i, T=sum_i t_i, D_h=sum_i(t_i−min(t_i,h)), define W_ext= min(t1,h)+min(t2,h)−h on exact-double rows whose pair is outside D, zero elsewhere. Then
    T ≤ h+D_h+sum_{unordered pairs} G(u,t)+W_ext.
At most three high prime factors. Every triple pair has s≤K−.5≤1.18, its three charges sum T−h. For low exact doubles s≤s0<4h/3, G≥s−h; for remaining doubles in D, t≤.747<h and G=s−h. On external doubles W_ext gives equality; singleton/empty rows covered by clipping budget. Deterministic row inequality.

By local reciprocal law and finite polygon step approximations, for each fixed A and tolerance ε>0 all but O_{A,ε}(B/log^A P) endpoints in every block B≥P obey mean pair charge ≤J_D+ε, with
 J_D=∫_1^s0 (1/2−h/(3s)) log(2s−1) ds
 +∫_s0^1.247 (1−h/s) log(2s−1) ds
 +∫_1.247^1.31 (1−h/s) log((1.994−s)/(2s−1.994)) ds.
Last logarithm follows from u≥2(s−.997), u≤s/2. Right bounds for increasing factors and left bounds for decreasing log, with 10000 rational cells and outward round-up, give J_D≤.01647455667887. Inherited cofactor BV and layer-cake bound on W_ext gives mean W_ext≤(K−h−.5)d+1−exp(−d/2)+o(1), d=proportion of exact-double rows outside D. Inherited clip Ucap(K,h)=∫_h^1 12(t−h)/(t(5−K−2t))dt. If d≤.2828, at K0=5/3 use 1−exp(−d/2)≤x−x²/2+x³/6, x=d/2. Exact Fraction certificate:
 K0−.5−h−Ucap(K0,h)−J_D−[(K0−h−.5)d+x−x²/2+x³/6] > .00005 (computed lower .00006219328578666).
Margin derivative lower 1−d−12(1−h)^2/[2h(3−1.68)^2]>0. Fix local tolerance 1e−5 and then P sufficiently large. Saturation at such an endpoint requires d>.2828. Every pair outside D has s>1.247, since s≤1.247 implies t+u/2=s−u/2≤.997. Thus cofactor (N−ell)/(qr)<P^.433, strictly shorter than <P^.499 from previous gate. Required fraction is smaller but location stronger; both necessary conditions can be retained jointly.

## Independent tests and audit
Companion script exact Fraction enclosure and seeded actual rows: 52,488 rows incl 165 triples and 8,908 external doubles; min floating algebra gap −2.22e−16 (rounding), and 35,782 exact AP floor counts agree with enumeration. Finite tests not a uniform proof. Independent referee (referee_local_recip) reconstructed first-derivative lag bound, Vaaler endpoint/error treatment, and L² transfer. Fejér error bounded independently, using H^-1 sum_{j≤H}(j A0/(dQR))^-1/2 ≪ sqrt(dQR/(NH)); only sawtooth main coefficients use endpoint multiplier h/H0. L² remains almost everywhere. HT3 gate .30785 validated algebraically conditional on analytic hypotheses, not certified as pointwise. No main edit, paid call or rerun.

"""Claude audit check 3: Lemma Omega notes (da466d5/f143a61/d064488,
b012b08/3c67c59, 24a1557). Exact margins of the tilted-anchor law, R911
sufficiency gap, adaptive-cutoff table (high precision, independent of the
note's Taylor bound), and a small-P direct test of the Fourier identity and
of inequality (B1). Standalone; exit 0."""
from fractions import Fraction as F
import mpmath as mp
mp.mp.dps = 40
lam = F(1, 68)
out = {}
for a in (F(23, 30), F(1533, 2000)):
    for K in (F(5, 3), F(42, 25)):
        b = K - a; d = b - a
        assert d > 0 and b < 1
        # F(t) on [a,b] from formula (1), dense rational check vs H++ cap 12/(5-K-2t)
        worst = None
        for i in range(0, 2001):
            x = F(i, 2000); t = a + d*x
            # direct: t g(t) + Pr(C>t)
            g = (1 + lam*(2*x - 1))/d
            G = (1 - x) + lam*((1 - x)**2 - (1 - x))
            Fd = t*g + G
            Ff = b/d + lam*((a/d)*(2*x - 1) + 3*x*x - 2*x)
            assert Fd == Ff
            m = 12/(5 - K - 2*t) - Fd
            worst = m if worst is None else min(worst, m)
        out[f'single margin a={float(a):.4f} K={float(K):.4f}'] = worst
        assert worst > 0
        out[f'pair cap K/d+lam a={float(a):.4f} K={float(K):.4f}'] = K/d + lam
assert F(5, 3)/(F(5, 3) - 2*F(23, 30)) + lam == F(851, 68) < F(10000, 799)
assert F(5, 3)/(F(5, 3) - 2*F(1533, 2000)) + lam == F(340401, 27268) < F(20000, 1599)
assert 12/(5 - F(5, 3) - 2*F(23, 30)) - (1 + (1 - lam)*F(23, 30)/(F(5, 3) - 2*F(23, 30))) == F(1, 816)
# R911 sufficiency gap
def G(K, th):
    K = mp.mpf(K.numerator)/K.denominator if isinstance(K, F) else mp.mpf(K); th = mp.mpf(th)
    return K - th - 6*mp.log((5 - K - 2*th)/(3 - K))
out['G(5/3,.911)'] = G(F(5, 3), '0.911'); out['G(5/3,.910)'] = G(F(5, 3), '0.910')
assert out['G(5/3,.911)'] > mp.mpf('0.0033748') and out['G(5/3,.910)'] < -mp.mpf('0.003')
for KK in [F(5, 3) + F(i, 300) for i in range(0, 100)]:
    assert G(KK, '0.911') >= G(F(5, 3), '0.911') - mp.mpf('1e-30')
# adaptive table (true minima at endpoints, concave in K)
rows = [(F(5, 3), F(17, 10), '0.911', '0.00380545'), (F(17, 10), F(7, 4), '0.909', '0.00483032'), (F(7, 4), F(37, 20), '0.906', '0.00334157'),
        (F(37, 20), F(19, 10), '0.902', '0.00374780'), (F(19, 10), F(39, 20), '0.901', '0.00591265'), (F(39, 20), F(2), '0.900', '0.00387856')]
for lo, hi, th, claimed in rows:
    vals = [G(lo + (hi - lo)*F(i, 200), th) for i in range(201)]
    mn = min(vals)
    assert mn == min(vals[0], vals[-1]) and mn > mp.mpf('0.003') and mn >= mp.mpf(claimed)
    out[f'adaptive min G on [{float(lo):.3f},{float(hi):.3f}] th={th}'] = mn
# pseudorow union bound and mean
# small-P direct test: Fourier identity and (B1)
def primes_upto(n):
    s = bytearray([1])*(n + 1); s[0] = s[1] = 0
    for i in range(2, int(n**.5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]
import cmath, math
for P in (211, 499):
    pr = primes_upto(P); ells = [p for p in pr if p > 2]; m = len(ells)
    qs = [q for q in pr if q*q > P and q <= P**0.911]
    mu = m*sum(math.log(q)/q for q in qs)
    coef = {(q, a): math.log(q)/q*sum(cmath.exp(-2j*math.pi*a*l/q) for l in ells) for q in qs for a in range(1, q)}
    N0 = int(P**(5/3)); N0 += N0 % 2; M = 60
    tot = 0.0
    for jj in range(M):
        N = N0 + 2*jj
        R = sum(math.log(q)*sum(1 for l in ells if (N - l) % q == 0) for q in qs)
        Fs = sum(c*cmath.exp(2j*math.pi*a*(N % q)/q) for (q, a), c in coef.items())
        assert abs(R - mu - Fs) < 1e-8
        tot += (R - mu)**2
    L = math.log(P); J = math.ceil(math.log(P**0.411)/math.log(2))
    rhs = 5*m*J*L**2*(M + P**1.822)
    assert tot <= rhs
    out[f'B1 ratio lhs/rhs P={P}'] = tot/rhs
for k, v in out.items():
    print(f'{k:52s} {mp.nstr(mp.mpf(v) if not isinstance(v, F) else mp.mpf(v.numerator)/v.denominator, 10)}')
print('check3 OK')

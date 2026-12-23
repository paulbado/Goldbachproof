"""Independent numeric re-derivation for audit claude-2026-12-23-stride-witness-gaps.
Exact rationals where possible; mpmath only for logarithms. Not an analytic proof."""
from fractions import Fraction as Fr
from math import factorial, floor
from mpmath import mp, mpf, log
mp.dps = 30

# --- PR #69: optimisation of the prime-modulus gap (alpha = 1)
def gstar(K):
    return min(Fr(2, 3)*(K-Fr(5, 4)), (K-1)/2)
for K in [Fr(5, 3), Fr(2), Fr(237, 100)]:
    g = gstar(K)
    gap = K-g-1
    # constraint 2K-gamma-2a<1 at a=1+gamma needs gamma>(2K-3)/3
    assert g > (2*K-3)/3
    print("#69 K", K, "gamma*", g, "gap exponent", gap)
assert Fr(5, 3)-gstar(Fr(5, 3))-1 == Fr(7, 18)
# certificate K=5/3, gamma=.27, a=1.271, b=1.278, r=100
K, g, a, b, r = Fr(5, 3), Fr(27, 100), Fr(1271, 1000), Fr(1278, 1000), 100
print("#69 FI margin", K-g/2-b-Fr(r+1, 4*r), " UZ exponent", 2*K-g-2*a)
# composite certificate beta=.01
K, beta, g, a, b, r = Fr(5, 3), Fr(1, 100), Fr(195, 1000), Fr(1206, 1000), Fr(1208, 1000), 7
al = 1+beta; s = K-g-b
print("#69 HB margin", s+g/3-al*Fr(r+1, 4*r)-r*beta/2, " s-beta", s-beta, " s-al/2r", s-al/(2*r))
# Heath-Brown 3r-th moment => l^{3r} exponent of q equals (r+1)/(4r^2)
for r in range(2, 9):
    assert (Fr(3, 4)+Fr(3, 4*r))/(3*r) == Fr(r+1, 4*r*r)

# --- PR #70: HB derivative orders and budget
def k_typeII(K):
    al = 1+(K-Fr(19959, 10000))/Fr(4994, 10000)
    return floor(al)+2, al
print("#70 alpha at 17.975 (band 1 end)", float(k_typeII(Fr(719, 40))[1]),
      " at 18.25", float(k_typeII(Fr(73, 4))[1]))
assert Fr(2497, 10000)/(34*33) > Fr(139, 625000)
assert Fr(2497, 10000)/(35*34) > Fr(209, 1000000)
def U70(g): return mpf(1)/2+2*log(1/(4*g))+3*log(3)
for K, g in [(mpf(357)/20, mpf(139)/625000), (mpf(719)/40, mpf(209)/10**6),
             (mpf(73)/4, mpf('0.249')/(2*mpf(73)/4*(2*mpf(73)/4-1))),
             (mpf(47), mpf('0.249')/(94*93))]:
    print("#70 K", float(K), "U", float(U70(g)), "margin", float(K-U70(g)))

# --- PR #71: critical-band savings
print("#71 II typeI k=3 third", .616/9, " k=4", .609/12, " typeII 3rd-deriv", (2*.4949-.5201)/6/2)
print("#71 follow-up typeI", (3*.4149-.8201)/6, " offdiag", (1/6+.14)/4, " diag", .14/2)
g = lambda K, th: K-th-4*log(1+3*(1-th)/(3-K))
for th, Ks in [(mpf('0.9075'), [mpf(5)/3, mpf('2.37')]), (mpf('0.9072'), [mpf(5)/3, mpf('1.73')])]:
    for K in Ks:
        print("#71 III g", float(th), float(K), float(g(K, th)))
print("#71 III residual", .0025-.00005-.00052-.0001-.0004, " follow-up", .0009-.00005-.000145-.00005-.00015)

# --- PR #68: marked Poisson numeric example
assert Fr(7, 5)**30/factorial(30) < Fr(1, 10**28)
# --- Addendum: ChatGPT partial-stride lemma (comment 7973607000 on #73)
K, dd, J, mu, x = 1.73, .15, .14, .4949, .99
up = (K+dd+J-mu-2*x)/2            # sqrt(d2 F_j)/M <= sqrt(64|Y|d J/(M X^2))
low = .10-1/12-J/2                # d2 P^{-1/12} J^{-1/2}, d2 <= P^.10
diag = -J
typeII = -max(up, low, diag)/2
Z = .99/2-dd; Fhi = K+dd-.99; Flo = 5/3-dd-1
typeI = min((3*Z-Fhi)/6, Flo/6)
print("addendum: upper", up, "lower", low, "typeII saving", typeII, "typeI saving", typeI,
      "Jd1 vs T exponents", J+.10, .99/4)
assert typeII > .023 and typeI > .023 and J+.10 < .99/4
# --- Addendum 2: full stride, J=P^.047, any d-periodic unit G, d<=P^.20 (comment 7975135166)
K, J, dl = 1.73, .047, .20
up = (K+dl+J-.4949-1.98)/2; low = -1/12-J/2
typeII = -max(up, low, -J)/2
worstI = min((2.5*x - K - dl - 2*d)/6 for x in [.99, 1.0] for d in [0, .1, .2])
lowF = (5/3-1-dl)/6
print("addendum2: upper", up, "lower", low, "typeII", typeII, "typeI (coupled)", worstI, lowF, "Jd", J+dl)
assert typeII > .023 and worstI > .023 and lowF > .023 and J+dl < .99/4
print("all assertions passed")

"""Independent checks for the Claude audit of #121 d9d3102, 26b6871, 21606b5 (2026-12-30).
Run: python claude-2026-12-30-audit-121-transport.py"""
import numpy as np
from scipy.integrate import quad, dblquad
def Z(L,a):
    # forbidden set (a,inf); k<=3 terms suffice when 4a>L
    if L<=a: return 1.0
    t1=np.log(L/a)
    t2=0.0
    if L>2*a: t2=quad(lambda x: (np.log((L-x)/a) if L-x>a else 0)/x, a, L-a)[0]/2
    t3=0.0
    if L>3*a:
        t3=dblquad(lambda y,x: (np.log((L-x-y)/a) if L-x-y>a else 0)/(x*y), a, L-2*a, lambda x:a, lambda x:L-x-a)[0]/6
    assert L<=4*a
    return 1+t1+t2+t3
C=.06;eta=.04;A=.025;J=3
def K(delta):
    a=min(delta*eta,eta,A)
    c=1/Z(C,a)
    m=np.array([(a/eta)**i/i for i in range(1,J+1)])
    S=np.zeros((J,J))
    for i in range(1,J+1):
        for k in range(1,J+1):
            S[i-1,k-1]=quad(lambda s:(1/Z(C-s,a))*(s/eta)**(i+k)/s,0,a,limit=200)[0]
    Kt=np.zeros((J+1,J+1));Kt[0,0]=c;Kt[0,1:]=c*m;Kt[1:,0]=c*m;Kt[1:,1:]=S+c*np.outer(m,m)
    return Kt
# derivative identity check
a=.021;h=1e-6
for L in [.05,.06]:
    num=(Z(L,a+h)-Z(L,a-h))/(2*h); print('dZ',L,num,-Z(L-a,a)/a)
K1=K(.50);K2=K(.55)
p=np.array([1,-8/5,16,-32])
print('pKp',p@K1@p,p@K2@p,p@K2@p-p@K1@p)
print('eig K(.55)-K(.50)',np.linalg.eigvalsh(K2-K1))
# Mass-aware harmonic capacity, local example of 21606b5 and tangent intercept
from mpmath import mp, mpf, exp, log, quad as mquad
mp.dps = 30
h, t0, l, y, eta2, m = mpf('.5'), mpf('.3'), mpf('.3'), mpf('.32'), mpf('.05'), mpf('.12')
Phi = ((h-t0)*m - 2*(h-y)*(exp(m/2)-1))/eta2
ws = h-(h-y)*exp(m/2)
print('H(J)', 2*log((h-l)/(h-y)), 'full cap', mquad(lambda w: (w-t0)/eta2*2/(h-w), [l, y]))
print('Phi', Phi, 'direct', mquad(lambda w: (w-t0)/eta2*2/(h-w), [ws, y]), 'gap vs .042', mpf('.042')-Phi)
# harmonic cap 2 log(2R/(2R-1)) vs d9d3102 marked table
for R, new in [(5, .242599324047), (6, .205847391727), (8, .158191957797), (10, .128666500503)]:
    print('R', R, 'harmonic', float(2*log(mpf(2*R)/(2*R-1))), 'new-harmonic', new-float(2*log(mpf(2*R)/(2*R-1))))

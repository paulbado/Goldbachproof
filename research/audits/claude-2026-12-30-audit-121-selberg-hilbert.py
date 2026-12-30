import numpy as np, mpmath as mp
from fractions import Fraction as F
# Dickman: D(x)=e^-g * int_0^x rho
rho=lambda u: mp.mpf(1) if u<=1 else (1-mp.log(u) if u<=2 else None)
def rho3(u):  # 2<u<=3
    return 1-mp.log(u)+mp.quad(lambda t: mp.log(t-1)/t,[2,u])
def D(x):
    s=mp.quad(lambda u:1,[0,min(x,1)])
    if x>1: s+=mp.quad(lambda u:1-mp.log(u),[1,min(x,2)])
    if x>2: s+=mp.quad(rho3,[2,x])
    return mp.e**(-mp.euler)*s
print('1/D(2.4865)',1/D(2.4865), 'e^g', mp.e**mp.euler)
print('coeffs', mp.e**mp.euler*.05/.09946, mp.e**mp.euler*.04/.09946)
# independent Z(L,I) by fine discretization of compound Poisson density (float)
def Z(L,ints,M=20000):
    h=L/M; grid=np.arange(1,M+1)*h
    lam=np.zeros(M+1)
    for a,b in ints:
        for j in range(1,M+1):
            lo=max(a,(j-.5)*h); hi=min(b,(j+.5)*h)
            if hi>lo: lam[j]+=np.log(hi/lo)
    # c_n = (1/n) sum_j j lam_j c_{n-j}
    c=np.zeros(M+1); c[0]=1
    jl=np.arange(M+1)*lam
    for n in range(1,M+1):
        c[n]=np.dot(jl[1:n+1],c[n-1::-1][:n])/n
    return c.sum()
eta,L=.04,.09946
for d in [.1,.01]:
    zp=Z(L,[(d*eta,eta)],4000)
    zo=Z(L,[(d*eta,L)],4000)   # overlap A=.02<eta: union (d eta, L]
    zd=Z(L,[(d*eta,eta),(.05,L)],4000)
    print(d,'pure',1/zp,'disjoint',1/zd,'overlap',1/zo)
# rank-one denominators
def den(b,x):
    C=np.array([[b*b/2,b**3/3],[b**3/3,b**4/4]]);u=np.array([b,b*b/2]);y=np.array(x)-u
    return 1+y@np.linalg.solve(C,y)
print(den(.5,[.4,.04]),1636/625,den(.4,[.4,.04]),13/4)
print('ex1 cap',1/(den(.5,[.4,.04])*Z(.07946,[(.02,.07946)],4000)),'ex2 cap',1/(3.25*Z(.08346,[(.016,.08346)],4000)))
# Monte Carlo check of H_J(b) via Poisson model on (0,b] intensity dx/x, X_i=sum (x)^i
rng=np.random.default_rng(1);b=.5;N=200000;eps=1e-6
lamtot=np.log(b/eps);k=rng.poisson(lamtot,N)
X1=np.zeros(N);X2=np.zeros(N)
pts=eps*np.exp(rng.random(k.sum())*lamtot);idx=np.repeat(np.arange(N),k)
np.add.at(X1,idx,pts);np.add.at(X2,idx,pts**2)
V=np.vstack([np.ones(N),X1,X2]);print(V@V.T/N)
print([[1,b,b*b/2],[b,b*b*(1+.5),b**3*(1/2+1/3)],[b*b/2,b**3*(1/2+1/3),b**4*(1/4+1/4)]])

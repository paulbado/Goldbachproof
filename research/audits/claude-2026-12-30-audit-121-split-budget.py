from fractions import Fraction as F
import numpy as np, sys
sys.path.insert(0,'/tmp/claude-0/chk')
def G(J):
    M=[[F(1) if i==j==0 else (F(1,i+j) if i*j==0 else F(1,i*j)+F(1,i+j)) for j in range(J+1)] for i in range(J+1)]
    return M
def T(J,al):
    g=G(J);return [[al*g[i][j]+(i+j)*g[i][j] for j in range(J+1)] for i in range(J+1)]
def det(M):
    import sympy;return sympy.Matrix(M).det()
M=T(2,F(7,8));print('minors',[det([r[:k] for r in M[:k]]) for k in (1,2,3)])
# entries identity check
g=G(3);DG=[[(i+j)*g[i][j] for j in range(4)] for i in range(4)]
v=[F(1),F(-4,5),F(4),F(-4)]
q=lambda A:sum(v[i]*A[i][j]*v[j] for i in range(4) for j in range(4))
print('vGv',q(g),'v(DG+GD)v',q(DG))
al=1.5/(1+np.log(2));print('alpha',al,'form',al*float(q(g))+float(q(DG)))
print('min eig J3 at alpha', min(np.linalg.eigvalsh(np.array([[float(x) for x in r] for r in T(3,F(al))]))))
print('min eig J2 at 7/8', min(np.linalg.eigvalsh(np.array([[float(x) for x in r] for r in T(2,F(7,8))]))))
# Z via compound Poisson (float)
def Z(L,ints,M=4000):
    h=L/M;lam=np.zeros(M+1)
    for a,b in ints:
        for j in range(1,M+1):
            lo=max(a,(j-.5)*h);hi=min(b,(j+.5)*h)
            if hi>lo: lam[j]+=np.log(hi/lo)
    c=np.zeros(M+1);c[0]=1;jl=np.arange(M+1)*lam
    for n in range(1,M+1): c[n]=np.dot(jl[1:n+1],c[n-1::-1][:n])/n
    return c.sum()
C=.09946;eta=.04
for d in (.4,.45,.5):
    a=d*eta;L=C-a;print('delta',d,'scalar cap',1/Z(L,[(a,L)]))
# W(r) recursion check: W(r)-W(r-1) vs integral
# split-budget
Zs=Z(.08346,[(.016,.08346)]);Zm=Z(.09146,[(.016,.09146)]);Zl=Z(.09946,[(.016,.09946)])
print('Z small mid large',Zs,Zm,Zl)
b=.4;Cb=np.array([[b*b/2,b**3/3],[b**3/3,b**4/4]]);y=np.array([0,-.04])
hil=y@np.linalg.solve(Cb,y);print('hilbert form',hil)
print('old common',1/(Zs*(1+hil)),'scalar',1/Zl,'one-band',1/(Zl+hil*Zs))
S=np.array([[ (1/Zm)*.2**(i+j)/(i+j)+(1/Zs)*(.4**(i+j)-.2**(i+j))/(i+j) for j in (1,2)] for i in (1,2)])
print('two-band',1/(Zl+y@np.linalg.solve(S,y)))
# continuum limit S_* (fine partition) for interest
from scipy.integrate import quad
cs=lambda u:1/Z(C-u,[(.016,C-u)],1500)
us=np.linspace(0,.016,33)[1:];cv=[cs(u) for u in us]
Sst=np.array([[sum(cv[k]*((us[k]/eta)**(i+j)-((us[k]-.0005)/eta)**(i+j))/(i+j) for k in range(32)) for j in (1,2)] for i in (1,2)])
print('32-band cap',1/(Zl+y@np.linalg.solve(Sst,y)))

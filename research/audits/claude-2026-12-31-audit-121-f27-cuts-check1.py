import numpy as np
from scipy import integrate
from math import log
# 1. W_I closed form
M=20000/1599; C=4000/119; T=.6801; A=1.291; B=1.414
I0=integrate.quad(lambda s: log(2*s-1),A,B)[0]
I1=integrate.quad(lambda s: log(T/(s-T)),A,2*T)[0]
# direct 2D
def dens(s):
    f=lambda u: s*(M if s-u>=T else C)/(u*(s-u))
    return integrate.quad(f,.5,s/2,points=[s-T] if .5<s-T<s/2 else None,limit=200)[0]
W2=integrate.quad(dens,A,B,points=[2*T],limit=200)[0]
print("W_I closed",M*I0+(C-M)*I1,"direct",W2)
# 2. range-deficit constants
Aj,Bj=.374,.490; eps=.0001;u=.5-Aj; L=log(Bj/Aj)
def Hd(d):
    f=lambda y: integrate.quad(lambda v: 2*(d(y)-v)/((1-2*y-v)*y*(y+v)),0,min(d(y),Bj-y))[0]
    return integrate.quad(f,Aj,Bj,limit=400,points=[.471,.483,Bj-.012])[0]
def Md(d): return integrate.quad(lambda y:d(y)/y,Aj,Bj,limit=400,points=[.471,.483])[0]
c0=161/1161
from math import exp,factorial
I=integrate.quad(lambda x: exp(-24*x)/x,eps,u,limit=400)[0]
E28=exp(24*.252)*I**28/factorial(28)
print("A*E28",Aj*E28)
for name,d,D in [("fixed",lambda y:.0117,.0117),("adapt",None,.012)]:
    if d is None:
        def d(y):
            l=np.floor(y*10000)/10000; z=l+.00005
            return min(.012,.011-.39*(z-.474)) if .471<=z<.483 else .012
    m,h=Md(d),Hd(d)
    slope=2*u/(Aj*D); icpt=(m-h-eps*L)/D-8*u/D*E28
    print(name,"M",m,"H",h,"slope",slope,"icpt",icpt,"F27>",(icpt-c0)/slope)
# triangular
d=.0117;h=Hd(lambda y:d)
print("triangular H",h,"slope",4*.252/(Aj*d),"icpt",L-h/d-eps*L/d-4*.252/d*E28,"F27>",(L-h/d-eps*L/d-4*.252/d*E28-c0)/(4*.252/(Aj*d)))
# 3. tilt
K=5/3;a=379/1500;b=223/600;g=1e6/138159;th=33/125;dl=.1
print("mass",g*(b-a),1000/1161,"budget",g*integrate.quad(lambda w:K-w,a,b)[0],K-.5)
print("weighted margin",K-.5-(1+dl)*g*integrate.quad(lambda w:K-w,th,b)[0])
print("H dom",(1+dl)*g,2/(.5-a))
print("D1",dl*g*(K-b)*(b-th-eps)**2/(2*b))
w0=.33;R=dl*g*(K-b)*(b-w0)/b;S=0
for k in range(1,28):
    mk=(w0-th)/k; S+=R*(mk-eps)*log(mk/eps)**(k-1)/factorial(k-1)
print("F27 tilt lower",S)
# exact Delta_1 by quad (true value)
def D1true():
    f=lambda w: g*(K-w)*integrate.quad(lambda x:(log(w/th)-max(0,log((w-x)/th)))/x,eps,u)[0]
    return dl*integrate.quad(f,a,b,points=[th])[0]
print("Delta1 true",D1true())

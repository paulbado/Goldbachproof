from fractions import Fraction as F
rho=F(9991,10000);tau=F(39283,50000);th=F(99909,100000);Km=F(42,25);e=F(1,10**6);u0=F(9,16);s0=F(597,400);d=F(1,3000)
print(rho-Km+(F(13,15)-e)*(tau-e), F(11043023,3000000000000))
print(2*(u0-e)-(Km-(tau-e)), F(230657,1000000))
print(rho-(th+e))
print('GM exponent', (F(30,13)+e*0)) 
import sympy as sp
E=sp.symbols('E'); print(sp.expand((sp.Rational(30,13)+E/4)*(sp.Rational(13,15)-E/3)))
# masses by quadrature
from mpmath import mp,quad,log,mpf
mp.dps=30
x=mpf(42)/25-mpf(1)/3000; S0=mpf(597)/400; U0=mpf(9)/16
a=S0/2;b=x/2;c=S0-U0
def dens(t):
    if t<=b: U,L=t,S0-t
    elif t<=c: U,L=x-t,S0-t
    else: U,L=x-t,U0
    return log(U/L)/t if U>L else 0
T=mpf(39283)/50000; TH=mpf(99909)/100000
low=quad(dens,[a,T]); mid=quad(dens,[T,b,c,TH]) if T<b else None; top=quad(dens,[TH,1])
print('a,b,c',a,b,c)
mid=quad(dens,sorted([T,b,c,TH]))
print('low',low, mpf(2696454809979)/10**15)
print('mid',mid, mpf(56479928204619)/10**15)
print('top',top, mpf(172870184617)/10**15)
C=mpf(20000)/1599
edges_note=mpf(717331248649)/19987500000000
print('C*(low+top)',C*(low+top),'note',edges_note, C*(mpf(2696454809979)+172870184617)/10**15)
need=mpf('.149')-edges_note; print('need J_B>=',need, mpf(2260806251351)/19987500000000)
# Markov: fraction bad <= Mmid/need
print('bad frac <=', mid/need, ' good >=',1-mid/need, ' note', mpf(90553094908894219)/180864500108080000)
fr=1-(F(56479928204619,10**15))/(F(149,1000)-F(717331248649,19987500000000)); print(fr, F(90553094908894219,180864500108080000), fr==F(90553094908894219,180864500108080000))

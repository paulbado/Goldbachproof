"""Addendum 1 checks (Claude audit, PR #180): integrated terminal exponent .5892, Shaik-transfer covariance/quadratic certificates. Run: python3 -I <this file>. Needs sympy."""
from fractions import Fraction as F
from math import log
e=F(1,3); eta=F(81,1000)*e*e
cap=8*eta/(e*(e-eta)); print(cap, F(648,973), float(cap))
m=F(2,3)-2*eta**2/(1-eta)-F(648,973); print(m, F(754561,1446364500), float(m), m>F(1,2500))
print(float(F(1473,2500)), 62/105, 20.3248*2*2500**2)
import sympy as sp
k=sp.symbols('k'); print(sp.expand(2500*k*(sp.Rational(1473,2500)-(1-sp.Rational(81,500)*(2-k)**2)/k) - (3*k-5)*(135*k+176)))
# margin vs epsilon
for ee in [F(1,3),F(1,4),F(1,5),F(1,10)]:
  et=F(81,1000)*ee*ee; print(float(F(2,3)-2*et**2/(1-et)-8*et/(ee*(ee-et))))
# optimal c
import numpy as np
for c in [0.08,0.081,0.0812,0.0815]:
  E=1/3; et=c*E*E; print(c, 2/3-2*et**2/(1-et)-8*et/(E*(E-et)))
# sec3 covariance
x,a_,t=.57,.59,.3; c=x+(1-x)*t-a_; print("c",c,c*c,t*t/2*x*(1-x))
x=.5699; print(x+(1-x)*t-a_-0.000023, .04501*x*(1-x), (x+(1-x)*t-a_-0.000023)**2)
# quadratic at alpha=.6
a=F(93,100); t=F(1,3); C=2*t*t; al=F(3,5); A0=(1-t)**2+t**2-al**2/2
lg=F(604,1029); print(float(lg), log(9/5))
num=2*a*(1-al)-A0+C*(lg-1); den=a*a-C; print(num, F(640541,2315250), den, F(57841,90000), float(num/den), float((num-F(1,10000))/den))
print((num-F(43,100)*den), F(2873273,9261000000))
# exact log numerator
print(float(2*a*(1-al)-A0+C*(log(1.8)-1))/float(den))
# derivative sign on [.59,.6]
for al2 in [0.59,0.595,0.6]: print(-2*0.93+al2+float(C)/al2)
# sec5
x=.5799; t=.2975; al=.6
c=x+(t-0.00001)*(1-x)-(al+0.00003); print(c, .104845549)
print(c*c-(t*t/2+1e-5)*x*(1-x))

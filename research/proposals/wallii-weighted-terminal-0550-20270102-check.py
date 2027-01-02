#!/usr/bin/env python3
from fractions import Fraction as F
rows=[
(F(5,3),F('1.6673'),F('.1189'),F('.11895'),F('.238'),F('.796'),F('.04204')),
(F('1.6673'),F('1.67'),F('.1184'),F('.1185'),F('.237'),F('.782'),F('.04189')),
(F('1.67'),F('1.68'),F('.117'),F('.1171'),F('.236'),F('.731'),F('.0415'))]
assert sum(F('.6932')**k/__import__('math').factorial(k) for k in range(11))>2
for a,b,s,h,u,t,d in rows:
 E=[1+s-h,s+(b+h)/2+(1-d)*(2*u-F(1,2)),2*s+F(3,2)-a/2,(b+h)/2+s*(1+t)/2,F(7,8)+s*(5-t)/4,1-u/2+s,F(5,4)-a/4+F(5,4)*s,F(3,4)+F(5,4)*s,F(1,2)+s]
 assert max(E)<1-F('.00002')
 assert a-s-F(3,2)>0 and 2*(1-d)-b-h>0 and 0<s<h and 0<u<F(1,4) and 0<t<1
 margin=a-1+d-2*d/s
 count=(1-2*d)/a
 J=d*d/2+d**3/(6*(1-d))
 A=1-(F(1,2)+2*J/s)/(a-1+d)
 W=4*A**3/F('.6932')**2
 assert margin>F('.0015')
 assert count<=F('.549552')
 assert A>F('.27320')
 assert W>F('.16975')
 print('band', a,b,'max exponent', float(max(E)), 'shift margin',float(2*(1-d)-b-h),
       'phase margin',float(a-s-F(3,2)),'anomaly',float(margin),'count',float(count),
       'density',float(A),'wedge',float(W))
assert max(F('.54761905'),F('.54235295'),F('.53045978'),F('.52808989'),F(100,183))<F('.549552')

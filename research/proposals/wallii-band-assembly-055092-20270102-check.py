from fractions import Fraction as F
def logupper(v):return v+v*v/(2*(1-v))
bands=[
(F(5,3),F('1.67'),F('.1184'),F('.1185'),F('.237'),F('.782'),F('.0409')),
tuple(map(F,('1.67','1.68','.117','.1171','.236','.731','.0405'))),
tuple(map(F,('1.68','1.70','.1141','.1142','.230','.623','.040'))),
tuple(map(F,('1.70','1.74','.1084','.1085','.218','.393','.039'))),
tuple(map(F,('1.74','1.78','.1027','.1028','.207','.137','.0385'))),
]
for a,b,s,h,u,t,d in bands:
 E=[1+s-h,s+(b+h)/2+(1-d)*(2*u-F(1,2)),2*s+F(3,2)-a/2,(b+h)/2+s*(1+t)/2,F(7,8)+s*(5-t)/4,1-u/2+s,F(5,4)-a/4+F(5,4)*s,F(3,4)+F(5,4)*s,F(1,2)+s]
 shift=2*(1-d)-b-h
 phase=a-s-F(3,2)
 ex=a-1+d-2/s*logupper(d)
 power=(1-2*d)/a
 print(float(a),float(b),float(max(E)),float(shift),float(phase),float(ex),float(power),power)
 assert max(E)<1 and shift>0 and phase>0 and 0<t<1 and 0<u<F(1,4) and ex>F('.001') and power<F('.551')
a,b,s,h,u,d=map(F,('1.78','1.83','.0845','.0846','.18','.03'))
E=[1+s-h,s+(b+h)/2+(1-d)*(2*u-F(1,2)),2*s+F(3,2)-a/2,(b+h+s)/2,F(7,8)+F(5,4)*s,1-u/2+s,F(5,4)-a/4+F(3,2)*s,F(1,2)+s]
print('fallback',float(max(E)),float(2*(1-d)-b-h),float(a-1+d-2/s*logupper(d)),float((1-2*d)/a))
assert max(E)<1 and 2*(1-d)>b+h and a-1+d-2/s*logupper(d)>F('.001') and (1-2*d)/a<F('.551')
assert 1/F('1.83')<F('.551')

from fractions import Fraction as F
K0,K1=F(5,3),F('1.68')
s0,s1=F('1.291'),F('1.364')
b0,b1=F('.073'),F('.091')
t0,t1=s0/2,F('.682')
u0=s0-t1
w0,w1=K0-s1-b1,K1-s0-b0
alpha,eps,delta=F('.0005'),F('.00001'),F('.00005')
lam=F('.1598'); cap=2/lam
high=[alpha,(u0+b0-(K1-1)-eps)/2,(1-t1-b1-eps)/2,1-K1/2-lam-eps]
assert K1-1+eps+2*alpha<u0+b0
low=[w0-alpha-F('.15'),w0-alpha-F('.41')/2,F('.075'),(t0-F('.41'))/2-alpha]
one=[3*w0-F('.633')-3*alpha-6*delta,F('.41')-w1-2*delta,w0-alpha-2*delta]
two=[min(4*w0-t1,8-4*K1-t1-4*b1)-4*alpha-8*eps-14*delta,min(F('.633'),t0)-2*w1-2*delta,min(w0,2-K1-b1)-alpha-2*eps-4*delta]
assert min(high+low+one+two)>F('.00001') and w0>lam
for name,M in [('high',high),('low',low),('one',one),('two',two)]:
 print(name, M, list(map(float,M)))
def log_bounds(r):
 assert 1<=r<=2
 z=(r-1)/(r+1); n=20
 lo=2*sum(z**(2*j+1)/F(2*j+1) for j in range(n))
 return lo,lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))
a,A=log_bounds(F(91,73)); b,B=log_bounds(F(4,3)); c,C=log_bounds(F(51,43))
hl=a-A*A/2 + b*c*(1-(B+C)/2)-A*B*C
h1=a-A*A/2
D=cap*F('.0345')/(F('.613')*F('.6475'))
emin=2/(F('.5')-(K0-s1))
M1=D*A; M2=D*(A+B*C)
gain1=emin*h1-M1; gain2=emin*hl-M2
for name,x in [('l_single_min',a),('l2_min',b),('l3_min',c),('union_mass_lower',hl),('Dmax',D),('Emin',emin),('marked1_upper',M1),('marked_union_upper',M2),('saving1_lower',gain1),('saving2_lower',gain2)]: print(name,float(x))
assert M1<F('.24') and M2<F('.294') and gain1>F('1.7478') and gain2>F('1.96830') and hl>F('.223131116434') and M2<F('.293163')

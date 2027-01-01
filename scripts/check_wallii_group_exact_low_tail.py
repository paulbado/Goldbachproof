from fractions import Fraction as F
from math import ceil
K0,K1=F(5,3),F(42,25); h=F(93,100); delta=F(1,3000)
C=M=F(0)
for k in range(100):
 a=1+F(k,1000);b=a+F(1,1000);x=a-1;y=b-1
 l0=F(9999,10000)-max(F(5,6),3*b/4)
 l1=F(9999,10000)-max(F(84,100),3*b/4)
 U=(y*y-x*x)*(1-x+F(4,3)*x*x)/a
 hi=F(ceil(16*(b/2-F(31,100))),16)
 C+=(2/l0-1)*hi*U; M+=hi*U/l1**2
def log_encl(R,n=12):
 assert R>=1
 z=(R-1)/(R+1)
 lo=2*sum((z**(2*i+1)/F(2*i+1) for i in range(n)),F(0))
 return lo,lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))
def angle(s,a,b):
 if a>=b:return F(0),F(0)
 assert 0<a<b<s
 lo,hi=log_encl(b*(s-a)/(a*(s-b)))
 return lo/s,hi/s
def int_bounds(sa,sb,a,b):
 lo=angle(sb,a(sb),b(sa))[0]
 hi=angle(sa,a(sa),b(sb))[1]
 return (sb-sa)*lo,(sb-sa)*hi
D=40000
points=set(F(i,D) for i in range(D,ceil(D*(K0-delta))))
points.update([F(1),F(11,10),K0-F(1,2),K0-delta,F(3,2),h+F(1,2)])
for g in range(17):
 points.update([h+F(g,16),2*(F(g,16)+h/3)])
points=sorted(p for p in points if 1<=p<=K0-delta)
scale=10**14
lo=[0]*17;hi=[0]*17;loR=[0]*17;hiR=[0]*17; lowW=0
def add(g,sa,sb,a,b):
 global lowW
 if a(sa)>=b(sb):return
 l,u=int_bounds(sa,sb,a,b)
 il=(l*scale).__floor__();iu=ceil(u*scale)
 lo[g]+=il;hi[g]+=iu
 if sa>=F(11,10):loR[g]+=il;hiR[g]+=iu
 else:
  assert sb<=F(11,10)
  lowW+=ceil(u*(sb/2-h/3)*scale)
for sa,sb in zip(points,points[1:]):
 mid=(sa+sb)/2
 if mid<=K0-F(1,2):
  g=ceil(16*(mid/2-h/3)); add(g,sa,sb,lambda s:max(F(1,2),s-1),lambda s:s/2)
 else:
  g=ceil(16*(mid-h)); add(g,sa,sb,lambda s:max(F(1,2),s-1,s-h),lambda s:s/2)
  if sb>h+F(1,2):
   for g in range(9,13):
    add(g,sa,sb,lambda s:max(F(1,2),s-1,F(g-1,16)),lambda s:min(s-h,s/2,F(g,16)))
print('upper full',hi,flush=True)
print('lower rest',loR,'upper rest',hiR,flush=True)
Hlo={g:F(loR[g],scale) for g in range(5,13)}
I1=sum(F(hiR[g],scale)*F(g,16) for g in range(17))
I2=sum(F(hiR[g],scale)*F(g,16)**2 for g in range(17))
A=5-K0; c=-12*h/A;d=12+2*c
U=c*log_encl(1/h)[0]+d/2*log_encl((A-2*h)/(A-2))[1]
lowDebit=2*F(lowW,scale)/(F(9999,10000)-K0/2)
G0=K0-F(1,2)-h-U-I1-lowDebit-F(3,2998)-F(2,10000); I0=I2
S0=F(699,1000)-M
print('baseline refined',float(I1),float(I2),float(U),float(G0),float(S0),'lowW',lowW,'lowDebit',float(lowDebit),flush=True)
def calc(es,new=False,ht3=True,quad=False):
 G,I,S=G0,I0,S0
 for g,ell in zip(range(5,13),es):
  w=F(g,16)
  Cg=2/(h+w-ell+F(1,2)-K1)+(2/(w*(1-w)) if g>=9 else 0)
  if ht3 and g==6: assert ell<=F(9,1000);Cg=F(57,10)
  if ht3 and g==7: assert ell<=F(74,10000);Cg=F(51,10)
  if new and g in (8,9,10,11):
   assert ell<=F(1,100);Cg={8:F(11,2),9:F(635,100),10:F(819,100),11:F(1113,100)}[g]
  if new==2 and g in (8,9,10,11):
   Cg={8:F(543,100),9:F(604,100),10:F(483,100),11:F(381,100)}[g]
  if g==12: Cg=2/(F(1,2)-delta-ell) if new!=2 else F(405,100)
  B=Cg*ell**2/2
  if quad and g==12:
   assert new==2 and ell<=F(1,100)
   B=F(187,100)*ell**2/2+F(926,100)*ell**3/3
  G+=Hlo[g]*ell-B
  I-=Hlo[g]*(2*w*ell-ell**2)
 beta=K1-K0+delta;w=F(12,16)-es[-1]
 G+=beta*Hlo[12];I-=Hlo[12]*(2*w*beta-beta**2)
 S-=Hlo[12];I_s=F(1,4)+2*w*Hlo[12]
 return G,I,S,I_s
def verify(es,new,c,ht3=True,quad=False):
 G,I,S,A=calc(es,new,ht3,quad)
 print('threshold',float(c),'G',float(G),'I',float(I),'limit',float(2*G**2/I),flush=True)
 assert G>0 and I>0 and S>0
 assert G*G>c*I/2
 assert S*S*c*I/2>(c*A/4)**2
es=[F(i,10000) for i in [13,61,74,58,43,39,32,54]]
verify(es,False,F(3267,10000))
es=[F(i,10000) for i in [13,61,74,88,100,66,42,54]]
verify(es,True,F(3292,10000))

es=[F(i,10000) for i in [13,21,37,58,43,39,32,54]]
verify(es,False,F(3255,10000),ht3=False)

assert log_encl(1/(K0-delta-1))[1]/(K0-delta)<F(245,1000)
assert log_encl(F(34,25))[1]/F(7,6)<F(264,1000)
assert F(245,1000)*F(3,4)+F(264,1000)/16<F(201,1000)
assert F(245,1000)*F(3,4)**2+F(264,1000)*F(9,256)<F(148,1000)
assert 12*(1-h)**2/(2*h*(5-K1-2)**2)<F(21,1000)
assert 1-F(201,1000)-F(21,1000)>F(699,1000)
assert F(148,1000)<F(1,4)
assert F(9999,10000)-K0/2<F(1,6)
assert F(9999,10000)-K1/2>0
assert K0-F(11,10)>F(1,6)
assert 1-max(F(3,5),2*F(11,10)-K0)>F(1,6)
assert F(3,4)*F(11,10)<K0/2
assert F(11,10)<K0-F(1,2)
print('all low strip level and derivative checks passed')

# New full-level caps: conditional on the independent HT3 proof.
es=[F(i,10000) for i in [13,62,74,91,100,100,100,56]]
verify(es,2,F(3314,10000))
assert 2/(F(1,2)-delta-es[-1])<=F(405,100)
# Optional stronger terminal cap: joint full-level HT3/quad-density proof.
es=[F(i,10000) for i in [13,62,74,91,100,100,100,100]]
verify(es,2,F(3319,10000),quad=True)

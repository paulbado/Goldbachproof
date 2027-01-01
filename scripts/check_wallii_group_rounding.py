from fractions import Fraction as F
from math import ceil
K0,K1=F(5,3),F(42,25); h=F(93,100); delta=F(1,3000)
C=Ls=M=F(0)
for k in range(100):
 a=1+F(k,1000);b=a+F(1,1000);x=a-1;y=b-1
 l0=F(9999,10000)-max(F(5,6),3*b/4)
 l1=F(9999,10000)-max(F(84,100),3*b/4)
 U=(y*y-x*x)*(1-x+F(4,3)*x*x)/a; L=(y*y-x*x)/((2*b-1)*b)
 hi=F(ceil(16*(b/2-F(31,100))),16);lo=F(ceil(16*(a/2-F(31,100))),16)
 C+=(2/l0-1)*hi*U; Ls+=lo**2*L; M+=hi*U/l1**2
G0=F(11428,100000)-C-F(3,2998)-F(2,10000);I0=F(5364,100000)-Ls;S0=F(699,1000)-M
print('baseline',float(G0),float(I0),float(S0))
D=1200;scale=10**12
Hs={g:0 for g in range(5,13)}
for i in range(D//2,D):
 for j in range(i+1,D):
  if 10*(i+j)<=11*D or 3000*(i+j+2)>4999*D:continue
  a=min(i,1116)+min(j,1116)-1116;b=min(i+1,1116)+min(j+1,1116)-1116
  g=(16*b+D-1)//D
  if g not in Hs or 16*a<=(g-1)*D:continue
  Hs[g]+=scale//((i+1)*(j+1))
print('H',Hs)
Hs={g:F(v,scale) for g,v in Hs.items()}
def calc(es,ht3=False):
 G,I,S=G0,I0,S0
 for g,ell in zip(range(5,13),es):
  w=F(g,16)
  Cg=2/(h+w-ell+F(1,2)-K1)+(2/(w*(1-w)) if g>=9 else 0)
  if ht3 and g==6:
   assert ell<=F(9,1000)
   Cg=F(57,10)
  if ht3 and g==7:
   assert ell<=F(74,10000)
   Cg=F(51,10)
  G+=Hs[g]*ell-Cg*ell**2/2
  I-=Hs[g]*(2*w*ell-ell**2)
 beta=K1-K0;w=F(12,16)-es[-1]
 G+=beta*Hs[12];I-=Hs[12]*(2*w*beta-beta**2)
 S-=Hs[12];I_s=F(1,4)+2*w*Hs[12]
 return G,I,S,I_s
es=[F(x,10000) for x in (8,21,37,56,42,37,30,14)]

# Upper log-density constants verified with elementary positive Taylor bounds:
def exp_lower(x, n=20):
    from math import factorial
    return sum((x**k/F(factorial(k)) for k in range(n+1)),F(0))
assert exp_lower(F(477,1000))>F(161,100)
assert exp_lower(F(552,1000))>F(1735,1000)
# At K1 dominate both actual caps pointwise by rounded uppers.
e=F(1,100000)
hi=F(12502,1000); low=F(26675,1000)
assert hi>2/(1-K1/2-2*e)
assert low>2/((9-5*K1)/8-9*e/4)
slo=F(1296,1000); t0=K1-1+2*e
g6=hi*F(477,1000)/slo+(low-hi)*(t0-slo/2)/((slo-t0)*t0)
g7=hi*F(552,1000)/F(13601,10000)
assert g6<F(57,10) and g7<F(51,10)
assert F(13601,10000)>2*t0
def verify(es,ht3,c,extra=F(0)):
    G,I,S,A=calc(es,ht3); G+=extra
    assert G>0 and I>0 and S>0
    assert G*G>c*I/2
    assert S*S*c*I/2>(c*A/4)**2
    print('threshold',float(c),'G',float(G),'I',float(I),'limit',float(2*G**2/I))
verify(es,False,F(3024,10000))
new=es[:];new[1]=F(59,10000);new[2]=F(74,10000)
verify(new,True,F(3034,10000))
# Optional extra loss for X in the ORIGINAL corrected HT3 domain.
def L(x):
    a=x-F(26367,1000000)
    z=max(F(0),min(F(104,10000),a/F(867,100)))
    return z*a-F(867,100)*z*z/2
assert F(2000,159)*F(1135,10000)/(F(511,1000)*F(784,1000))<F(357,100)
assert F(2000,159)*F(552,1000)/F(13675,10000)<F(51,10)
verify(es,False,F(3045,10000),L(F(1,10)))
verify(es,False,F(308,1000),L(F(15,100)))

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

G,I,S=G0,I0,S0
for g,ell in zip(range(5,10),new):
 w=F(g,16)
 Cg=2/(h+w-ell+F(1,2)-K1)+(2/(w*(1-w)) if g>=9 else 0)
 if g==6: Cg=F(57,10)
 if g==7: Cg=F(51,10)
 G+=Hs[g]*ell-Cg*ell**2/2
 I-=Hs[g]*(2*w*ell-ell**2)
for g in [10,11,12]:
 w=F(g,16)
 G+=Hs[g]*w
 I-=Hs[g]*w*w
print('high mass replacement',float(G),float(I),float(S))
for m0 in map(F,['0.075','0.10','0.11','0.12','0.125','0.13','0.14','0.145','0.149','0.15','0.16']):
 B=(K0-h)*m0-m0**2/8+m0**3/48
 A=G-B
 C=2*A*A/I
 print('M',str(m0),float(B),float(A),float(C),'deriv',float((S-m0)**2*C*I/2-(C/16)**2))

def mixed(cut):
 G,I=G0,I0
 for g in range(5,cut):
  ell=new[g-5];w=F(g,16)
  Cg=2/(h+w-ell+F(1,2)-K1)+(2/(w*(1-w)) if g>=9 else 0)
  if g==6: Cg=F(57,10)
  if g==7: Cg=F(51,10)
  G+=Hs[g]*ell-Cg*ell**2/2
  I-=Hs[g]*(2*w*ell-ell**2)
 for g in range(cut,13):
  w=F(g,16);G+=Hs[g]*w;I-=Hs[g]*w*w
 return G,I
for cut in range(6,13):
 G,I=mixed(cut)
 print('cut',cut,'G,I',float(G),float(I))
 for m in [F(1,10), F(3,20), F(1,5),F(1,4)]:
  A=G-(K0-h)*m+m*m/8-m**3/48
  c=2*A*A/I
  print('M,c',float(m),float(c) if A>0 else None)
def cert(cut,m,c):
 G,I=mixed(cut)
 A=G-(K0-h)*m+m*m/8-m**3/48
 B=S0-m
 if A<=0 or B<=0:return False
 # quadratic minimum clipped to interval
 x=max(F(0),min(K1-K0,(c/8-2*A*B)/(2*B*B)))
 return (A+B*x)**2>c*(I+x/4)/2
for cut in range(6,13):
 for m in map(F,['.10','.15','.20']):
  lo,hi=0,50000
  while hi-lo>1:
   mid=(hi+lo)//2
   if cert(cut,m,F(mid,10000)):lo=mid
   else:hi=mid
  print('uniform cut,m,certc',cut,float(m),lo/10000)
CERT_ROWS={
 6:{'.10':'2.8543','.15':'1.2708','.20':'.3296'},
 7:{'.10':'1.8273','.15':'.7519','.20':'.1432'},
 8:{'.10':'1.0600','.15':'.3820','.20':'.0294'},
 9:{'.10':'.5475','.15':'.1369'},
 10:{'.075':'.3558','.10':'.1986','.11':'.1487','.12':'.1062','.13':'.0709','.14':'.0428','.149':'.0236','.15':'.0218','.16':'.0078'},
 11:{'.10':'.0720','.15':'.0001'},
 12:{'.10':'.0231'},
}
for k,row in CERT_ROWS.items():
 for m,c in row.items():
  assert cert(k,F(m),F(c)),(k,m,c)
print('exact assertions passed',sum(map(len,CERT_ROWS.values())))

from fractions import Fraction as F
def f(x):return F(str(x))
# rho sigma tau lambda t0 split h0 h1 u theta
profiles=[
('.05','.069','1','0','.872','.909','.038','.121','.244','.9'),
('.08','.04','1','0','.872','.909','.038','.121','.244','.9'),
('.10','.02','1','0','.872','.909','.038','.121','.244','.9'),
('.12','.003','1','0','.87','.91','.04','.124','.248','.9'),
('.15','.016','.95','.12','.83','.88','.05','.117','.248','.9'),
('.19','.01','.90','.15','.79','.84','.045','.101','.248','.9'),
('.22','.006','.85','.19','.77','.81','.04','.077','.248','.9'),
('.245','.006','.80','.22','.743','.77','.024','.052','.248','.9'),
('.27','.004','.75','.245','.725','.735','.011','.025','.248','.9')
]
a,b=F(5,3),F(42,25)
for p in profiles:
 r,s,T,l,t,v,h0,h,u,th=map(F,p)
 E=[t+r+s,v+r+s-h0,T+r+s-h,
    s+(b+h)/2+t*(2*u-F(1,2))+r/2,
    2*s+3*T/2-a/2+3*r/2,
    (b+h)/2+s*(1+th)/2+r/2,
    7*T/8+s*(5-th)/4+r,
    T*(1-u/2)+s+r,
    5*T/4-a/4+5*s/4+5*r/4,
    3*T/4+5*s/4+r,T/2+s+r]
 G=[a-r-s-3*T/2,2*t+l-b-h0,2*v+l-b-h, u, F(1,4)-u,th,1-th]
 assert max(E)<=F(999,1000),(p,max(E),E)
 assert min(G)>0,(p,G)
 print(p[:4], float(max(E)), 'phase',*[float(y) for y in G[:3]])
c=F(51,50); h=F(2,3)
weighted=(1-c/2)*(1-h)+c/4*(1-h*h)
assert weighted==F(61,200)
for r,s,*_ in profiles[:4]:
 s=F(s)
 print('rho',r,'harmonic half .0018:',float(F(9,10000)*s/(2*weighted)),
        'half .0012:',float(F(6,10000)*s/(2*weighted)))
# Canonical divisor theorem finite with threshold B; d>B^2 implies d largest prime.
from itertools import combinations_with_replacement
n=0
for B in range(2,51):
 for k in range(1,5):
  for factors in combinations_with_replacement([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53],k):
   d=1
   for p in reversed(factors):
    d*=p
    if d>B:break
   if d>B*B:assert d==max(factors)
   n+=1
print('canonical divisor checks',n)

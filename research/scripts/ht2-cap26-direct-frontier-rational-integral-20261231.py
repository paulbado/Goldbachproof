from fractions import Fraction as F
import math

def area(poly):
 if len(poly)<3:return F(0)
 return abs(sum(x*y1-x1*y for (x,y),(x1,y1) in zip(poly,poly[1:]+poly[:1])))/2

# A,B,C split by signed linear inequalities >=0, boundary has area 0.
def clip(poly,A,B,C):
 out=[]
 if not poly:return out
 prev=poly[-1]; d0=A*prev[0]+B*prev[1]+C
 for cur in poly:
  d1=A*cur[0]+B*cur[1]+C
  if (d0<0)!=(d1<0):
   alpha=d0/(d0-d1)
   out.append(tuple(v0+alpha*(v1-v0) for v0,v1 in zip(prev,cur)))
  if d1>=0:out.append(cur)
  prev,d0=cur,d1
 return out

# Integral cap(u,s) / (u*(s-u)). Cap B has cancellation of t.
L=F(166,1000); R=F(390,1000)
# Exact rational arithmetic and integer ceiling per rectangle contribution.
den=10**12
M={p:0 for p in 'ABC'}; W={p:0 for p in 'ABC'}; areas={p:F(0) for p in 'ABC'}
counts={p:0 for p in 'ABC'}
for ui in range(501,647):
 a,b=F(ui,1000),F(ui+1,1000)
 for si in range(1295,1414):
  c,d=F(si,1000),F(si+1,1000)
  poly=[(a,c),(b,c),(b,d),(a,d)]
  Cpoly=clip(poly,1,-1,F(668,1000))
  hi=clip(poly,-1,1,-F(668,1000))
  # u<.535 and s>1+3/4*(u-.002)
  Bpoly=clip(clip(hi,-1,0,F(535,1000)), -F(3,4),1,-1+F(3,2000))
  # A complement in hi. Cover A with hi area - B area; no overlap.
  arC=area(Cpoly); arB=area(Bpoly); arA=area(hi)-arB
  assert arA+arB+arC==(b-a)*(d-c)
  assert arA>=0 and arB>=0 and arC>=0
  # conservative extrema on full rectangle; u*(s-u) increasing in u throughout,
  # because s-2u>=.001 globally. denominator min at (a,c).
  vals={'A':F(2)/L/(a*(c-a)),'B':F(4)/L/R/a,'C':F(2)/F(366,10000)/(a*(c-a))}
  for p,ar in [('A',arA),('B',arB),('C',arC)]:
   if not ar:continue
   z=ar*vals[p]
   M[p]+=math.ceil(z*den)
   W[p]+=math.ceil(z*d*den)
   areas[p]+=ar
   counts[p]+=1
print("counts",counts)
print("areas",areas)
print("mass",M,sum(M.values()),sum(M.values())/den)
print("log weighted",W,sum(W.values()),sum(W.values())/den)
assert sum(M.values())<599*10**9
assert sum(W.values())<813*10**9
assert areas == {'A':F(254,15625),'B':F(459,500000),'C':F(1,5000)}
assert M == {'A':440612455937,'B':110208321213,'C':25829778012}
assert W == {'A':595526361987,'B':154283813644,'C':33634009788}
assert sum(M.values())==576650555162
assert sum(W.values())==783444185419
# Exact direct band exponent margins (uniform continuum, not grid).
h,K,l=F('.6671'),F(5,3),F('.0366')
u0,t1,s0,s1=F('.574'),F('.740'),F('1.186'),F('1.407')
assert 3*(K-s1-l)-h==F('.0021')
assert (K-s1-l)/2-h/6==F('.00035')
assert l+5*h/6-s0/2==-F(29,60000)
assert 3*l/2+7*h/6-K/2==-F('.00015')
assert h/3-u0/2==-F(1939,30000)
assert 2*h/3+(t1-K+l)/2==-F('.0003')
print("all exact direct-band and polygon checks passed")

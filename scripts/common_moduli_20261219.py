"""Common prime moduli supporting deficits and marked excesses.
Run from any directory with both companion scripts in this directory.
"""
from pathlib import Path
import runpy
if not __debug__:
    raise RuntimeError("Enable assertions")
def read(s):
    return runpy.run_path(str(Path(__file__).with_name(s+'_20261219.py')))

m=read('marked_indices')
c=read('combined_levels')
U,H,T,A,B=[c[k] for k in ('U','H','T','A','B')]
S,h,t,a,b=[m[k] for k in ('S','H','T','A','B')]
assert S==U and A%a==B%b==0 and t%(3*b)==0
up,lev=c['up'],c['level']
# Factor one very small full cell allowance into all common comparisons.
rows=[]
cap=0
base_floor=14*U//10
for k in range(5*A//3+1,2*A+1):
    K=k*(T//A)
    kk=up(k,A//a)
    # The subtraction in the marked note bounds the whole tail, on any subset.
    tail=m['truncation'](kk)[1] if (k-1)%(A//a)==0 else tail
    x=y=0
    for j in range(B//2+1,B+1):
        d=lev(K,j*(T//B))
        deficit=c['table'][d][3]
        jj=up(j,B//b)
        level=max((b-jj)*t//b, ((5*a-kk)*b-2*a*jj)*t//(6*a*b))
        wide,short=m['cost'][level]
        combined=max(base_floor,deficit,wide+U//1000000)
        x+=combined
        y+=max(combined,short)
    base=(2*k-2-A)*U//(2*A)
    rows.append((base-up(x,B),base-up(y,B)-tail))
for typ,vals in zip(('wide and signed','with 3 to 11'),zip(*rows)):
    print(typ,min(vals)/U,vals.index(min(vals))+1)
# R2+R3 via C,E or integral bounds on x <= 19.
V=c['V']
v=0
for j in range(3*H+1,19*H+1):
    v+=up(V[j-2*H],j-H-1)
cap=v+V[18*H]
print('D upper bound',cap/U)

# For an exceptional height use the excess above b on moduli with
# score > b, bounding each score above by the ordinary deficit cap.
assert 100*cap <631*U
assert 12*min(x for x,y in rows)>U
assert 10000*min(y for x,y in rows)>106*U
assert 12*(200+631)<10000                 # .04/2 + 6.31*.010 < 1/12
assert 5000+631*8<10600                   # .01/2 + 6.31*.0008 < .0106
print("Simultaneous score and common modulus bounds passed.")

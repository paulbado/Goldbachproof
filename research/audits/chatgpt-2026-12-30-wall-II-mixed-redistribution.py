"""Exact certificate for an adaptive donor field; no numerical LP is required."""
from fractions import Fraction as F
U=list(map(F,['.501','.545','.580','.610','.627','.640','.647','.665','.680','.690']))
S=list(map(F,['1.295','1.315','1.335','1.350','1.365','1.380','1.397','1.414']))
G=[
[30,56,55,54,53,52,45],
[48,55,54,53,52,33,47],
[26,25,25,53,52,51,49],
[34,55,54,52,51,50,49],
[56,55,53,24,23,23,22],
[56,55,53,24,23,23,22],
[0,0,53,24,23,23,22],
[0,0,0,0,51,50,22],
[0,0,0,0,0,50,22],
]
K=F(5,3)
E=F(1,10**6)
MIX=F(2000,159)
BANDS=[tuple(map(F,x)) for x in [
    ('1.295','1.350','.580','.610'),
    ('1.350','1.397','.627','.665'),
    ('1.397','1.414','.628','.690')]]
def getcells(e):
    return [(a+e,b-e,c+e,d-e,G[i][j])
            for i,(a,b) in enumerate(zip(U,U[1:]))
            for j,(c,d) in enumerate(zip(S,S[1:])) if G[i][j]]
cells=getcells(E)
mass=sum((b-a)*(d-c)*h for a,b,c,d,h in cells)
moment=sum((b-a)*(d-c)*h*(c+d)/2 for a,b,c,d,h in cells)
assert F('.86')<mass<F('.875')<F('.94')
assert moment>F(7,6)+F('.013')
# Actual dyads must be wholly within these shrunken cells, so no boundary leakage.
for a,b,c,d,h in cells:
    assert F('.5')<a<b and 2*b<c and d-a<F('.93')
    assert d<K-F('.2') and K-d>F('.252')
    ratio=1+h*b*(d-b)
    assert ratio<26 and ratio*(1+K-2*S[0])<2
    for l,r,x,y in BANDS:
        if max(c,l)<min(d,r) and max(a,x)<min(b,y):
            assert ratio<MIX
# Sum both marginal contributions at every endpoint of the affine pieces.
knots=sorted(set(v for a,b,c,d,h in cells for v in [a,b,c-a,c-b,d-a,d-b]))
def marginal(t,side):
    return sum(h*(max(F(0),min(b,d-t)-max(a,c-t))+
        (d-c if (a<=t<b if side==1 else a<t<=b) else 0)) for a,b,c,d,h in cells)
maxm=max(marginal(t,k) for t in knots for k in [-1,1])
assert maxm+1/U[0]<8
# All of the genuine continuum product density is <=3/5 on this strip.
assert 2*(S[-1]-1)/S[-1]<F(3,5)
slack=[]
for c,d in zip(S,S[1:]):
    f=sum((b-a)*h for a,b,C,D,h in cells if c<C<D<d)
    slack.append(2/(d+F(1,2)-K)-f-F(3,5))
assert min(slack)>F('.13')
# Uniform Burgess margin for v>=P^.252: prime modulus p~P, r=250.
assert F('.252')/250-F(251,4*250**2)-F('.000001')>F('.000002')
variance=(2*mass-F('.49'))**2/F('.49')
assert variance>F('3.17')
for label,x in [('inserted_mass',mass),('high_log_mass',moment),('excess_over_7/6',moment-F(7,6)),('max_combined_marginal',maxm),('total_marginal_with_base',maxm+1/U[0]),('minimum_slab_slack',min(slack)),('max_total_cell_ratio',max(1+h*b*(d-b) for a,b,c,d,h in cells)),('positive_variance_lower_limit',variance)]:
    print(f'{label}: {x} = {float(x):.12f}')

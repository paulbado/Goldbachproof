"""Exact endpoint arithmetic for HT4. Not a proof of analytic inputs."""
from fractions import Fraction as F
Kmin=F(5,3)
Kmax=F('1.68')
H0=F('.681')
H1=F('.682')
kap=F('1e-7')
dy=F('.00002')
lam=lambda K: 1-K/2-F('.0001')
assert Kmax-1+dy-F('.6801') == -F('.00008')
assert -1+dy+F('.914') == -F('.08598')
assert lam(Kmax)+Kmax-1+dy-Kmax/2 == -F('.00008')
assert Kmin-F('1.414')-kap>F('.2526')
assert 3*F('.2526')>H0
assert (Kmax-1+dy)/6-(F('.2526')-kap)/2<-F('.003')
assert -F('.02')/6<-F('.003')
# Middle branches
assert F('.638')==2*(2*F('.5')-H0)
assert (F('.638')-F('.553'))/12-F('.00525')>F('.0018')
assert (4*(Kmin-F('.7876')-kap)-3*H0)/3-(3*H1-2*F('.7876'))>F('.0202')
assert F('.309')*F('.014')/(2*F('2.046'))>F('.00105')
assert 2/lam(Kmax)<F('12.508')
assert 2/lam(Kmin)<F('12.008')
print('Exact HT4 endpoint margins checked')

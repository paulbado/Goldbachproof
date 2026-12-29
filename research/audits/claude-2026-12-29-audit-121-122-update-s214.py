import mpmath as mp
mp.mp.dps=25
K=mp.mpf('1.667'); c=mp.mpf(5)/6
g=lambda y: mp.log(y-1)/y if y>2 else mp.mpf(0)
def B(z): return mp.quad(lambda u: g(u-1),[3,z])/z if z>3 else mp.mpf(0)
def h(y):  # f(y)/(2e^gamma), y in [2,4+5/12]
    if y<=4: return g(y)
    return g(y)+mp.quad(lambda r: B(r-1),[4,y])/y
# check h against direct delay-equation integration: (y f)' = F(y-1), sF(s)=2e^g(1+int_3^s h(w-1)dw)
def sF(s): return 1+ (mp.quad(lambda w: h(w-1),[3,s]) if s>3 else 0)
y=mp.mpf(53)/12
hy_direct=(mp.log(3)+mp.quad(lambda r: sF(r-1)/(r-1),[4,y]))/y   # y h(y) = log 3 + int_4^y F(r-1)/(2e^g) dr
print("h(53/12) formula vs delay:", h(y), hy_direct)
A=lambda t:(5-K-2*t)/6
inner=mp.quad(lambda w: h(w-c)-h(w-1),[5,mp.mpf(21)/4])
inner_g=mp.quad(lambda w: g(w-c)-g(w-1),[5,mp.mpf(21)/4])
wt=mp.quad(lambda t:2/A(t),[mp.mpf('.667'),mp.mpf('.95')])
print("inner h-diff",inner," g-only",inner_g," int 2/A",wt)
print("gain exact",wt*inner," g-only",wt*inner_g," claimed lower .00021225")
print("min g' on [4,53/12]:", min(((yy/(yy-1)-mp.log(yy-1))/yy**2) for yy in mp.linspace(4,53/mp.mpf(12),2001)))
print("r(.95)=",A(mp.mpf('.95'))/mp.mpf('.05'), " 2/A(.667)=",2/A(mp.mpf('.667')))
print("sum_{j<=7} 1.23^j/j! =", sum(mp.mpf('1.23')**j/mp.factorial(j) for j in range(8)), " 41/12=",mp.mpf(41)/12)
# monotonicity of h-g, B on grids
print("B nondecr:", all(B(a)<=B(b) for a,b in zip(mp.linspace(3,41/mp.mpf(12),40)[:-1],mp.linspace(3,41/mp.mpf(12),40)[1:])))
hg=[h(v)-g(v) for v in mp.linspace(4,53/mp.mpf(12),40)]
print("h-g nondecr:", all(x<=y2 for x,y2 in zip(hg[:-1],hg[1:])))
# larger s: gain curve (for t <= t at which r(t)<s ... keep t in [.667,.95])
for s in [5.25,5.5,6]:
    pass
print("new upper:", mp.mpf('3.120940590596')-mp.mpf('.00021225'), " exact-route:", mp.mpf('3.12078385')-wt*inner)

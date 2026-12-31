from fractions import Fraction as F
def ln_bounds(x,n=100):
    z=(x-1)/(x+1)
    if z<0:
        lo,hi=ln_bounds(1/x,n);return -hi,-lo
    s=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)), F(0))
    return s,s+2*z**(2*n+1)/(F(2*n+1)*(1-z*z))
k=F(5,3); z=F(23,25); A=6-k
G=12*((z/A)*ln_bounds(z)[0]+(F(1,3)-z/A)*ln_bounds((A-3*z)/(A-3))[0])
lower=G-F(1333,1000000)
assert lower>F(26614,1000000)
steps=200; delta=(1-z)/steps
C=delta*sum(((t-z)/t*(1-ln_bounds(2*(k-t))[0]) for t in (z+j*delta for j in range(1,steps+1))),F(0))
assert C<F(2225,1000000)
assert C/lower<F(84,1000)
print('G lower, hinge lower, reference upper, local saturation fraction upper:')
print(float(G),float(lower),float(C),float(C/lower))

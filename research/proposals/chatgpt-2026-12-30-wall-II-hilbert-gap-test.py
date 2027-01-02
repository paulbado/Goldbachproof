"""Exact local separation between linear gap/Hilbert and optimized product-level gap/Hilbert.
Run from proposal directory containing the two previous companions.
"""
import runpy
from pathlib import Path
p=Path(__file__).resolve().parent
m=runpy.run_path(str(p/'chatgpt-2026-12-30-wall-II-joint-hilbert.py'))
g=runpy.run_path(str(p/'chatgpt-2026-12-30-wall-II-denominator-grid.py'))
F=m['F']; t0=F('.300');t1=F('.301');y=F('.320');eta=F('.04')
a=y-t0;L=F('.07946');b=a/eta
x=F('.4');z=F('.04');mass=F('.15');assert z==x*x/4 and x*eta<=y-t1
C=[[b*b/2,b**3/3],[b**3/3,b**4/4]]
Y=[x-b,z-b*b/2]; Ci=m['invmat'](C)
den=1+sum(Y[i]*Ci[i][j]*Y[j] for i in range(2) for j in range(2))
lamlo,lamhi=g['logb'](L/a)
llo,lhi=g['logb'](L/(2*a))
Glo=1+lamlo+llo*llo/2
assert t1+2*a+2*L<F(1,2)
assert mass*den*(1+lamhi)<1
assert mass*den*Glo>1
print('x,z,m',x,z,mass,'rank denominator',den,'old cap lower',float(1/(den*(1+lamhi))),
      'new elementary cap upper',float(1/(den*Glo)),flush=True)
lo,hi,_=g['denom'](L,[(a,L)],512)
print('optimized cap bracket',float(1/(den*hi)),float(1/(den*lo)),flush=True)
assert 1/(den*lo)<F('.137')
# Check OLD local tests from the previous common witness family:
cdf=m['tinycdf'](t0,t1,eta,x,y); assert mass<cdf
assert mass<m['tinycdf'](t0,t1,eta,x)
assert mass<m['local_cap'](t0,F('.300'),y)
assert mass*x<m['weighted_continuum'](t0,t1,F('.300'),y,eta)
rlo,rhi=m['continuum_bound'](t0,t1,y,eta,True)
u=[F(1),x-1];a0,b0,c0=rlo
A0=[[a0,b0],[b0,c0]]
Aa=[[A0[i][j]-mass*u[i]*u[j] for j in range(2)] for i in range(2)]
assert Aa[0][0]>0 and Aa[1][1]>0 and Aa[0][0]*Aa[1][1]>Aa[0][1]**2
print('old CDF lower cap',float(cdf),'old local count',float(m['local_cap'](t0,F('.300'),y)),
      'old Rstar residual det',float(Aa[0][0]*Aa[1][1]-Aa[0][1]**2),flush=True)

# Joint threshold-conditioned Hilbert cone, where tiny cutoff is shrunk
# further by delta*eta. The same point now has mass 0.13; it passes even
# the *optimal* previous unthresholded gap/Hilbert cone (lower cap).
delta=x; mass2=F('.13')
assert mass2<1/(den*hi)
a2=min(a,delta*eta,eta); b2=a2/eta; L2=F('.08346')
assert t1+2*a2+2*L2<F(1,2)
assert a2==delta*eta<=a<=eta<=L2
C2=[[b2*b2/2,b2**3/3],[b2**3/3,b2**4/4]]
Y2=[x-b2,z-b2*b2/2];C2i=m['invmat'](C2)
den2=1+sum(Y2[i]*C2i[i][j]*Y2[j] for i in range(2) for j in range(2))
lamlo2,lamhi2=g['logb'](L2/a2);llo2,lhi2=g['logb'](L2/(2*a2))
Glo2=1+lamlo2+llo2*llo2/2
assert mass2*den2*Glo2>1
print('threshold cone rank denominator',den2,'new elementary cap upper',float(1/(den2*Glo2)),flush=True)
lo2,hi2,_=g['denom'](L2,[(a2,L2)],512)
print('joint threshold optimum cap bracket',float(1/(den2*hi2)),float(1/(den2*lo2)),flush=True)
assert 1/(den2*lo2)<F('.095')

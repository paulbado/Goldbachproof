# What a given sieve level theta for the weighted pair multiset would give (kappa = 2/theta), at K=5/3 and across the band.
# Reuses setup() from weighted_pair_kernel.py (PR #11).  Levels tested: 1/2 (BV-type), 66/107 and 5/8 (Lichtman,
# arXiv:2309.08522, primes with triply well-factorable weights; 5/8 under Selberg's eigenvalue conjecture) -- these are
# levels for PRIMES, used here only as an optimistic benchmark; no transfer to the pair multiset is claimed.
import os
from scipy.optimize import brentq, minimize_scalar
exec(open(os.path.join(os.path.dirname(__file__),'weighted_pair_kernel.py')).read().split('for K in')[0])
def kstar(K):
    S,J=setup(K)
    r=minimize_scalar(lambda r:S(r)+2*J(r),bounds=(1/K,1/(K-1)+0.5),method='bounded',options={'xatol':1e-4}).x
    return (1-S(r))/J(r)
S,J=setup(5/3); s,j=S(1.3355),J(1.3355)
for th in [0.5,66/107,5/8]:
    k=2/th
    print(f"theta={th:.4f} kappa={k:.4f} cost@K=5/3: {s+k*j:.4f}  closes for K >= {brentq(lambda K:kstar(K)-k,5/3,1.99,xtol=1e-3):.3f}")

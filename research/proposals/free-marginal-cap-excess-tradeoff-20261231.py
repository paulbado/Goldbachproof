import runpy
from pathlib import Path
globals().update(runpy.run_path(str(Path(__file__).with_name("free-marginal-coarse-verifier-20261231.py"))))
gap=Q(t,T)*A0-loss-q0hi
assert gap>Q(2561,10**6)
assert gap/Q(t,T)>Q(1829,10**5)
assert (q0hi+Q(127,100)*loss)/Q(t,T)<Q(861,1000)
assert (Q(t,T)*A0-q0hi)/loss>Q(12749,10000)
print("cap inflation threshold lower",float((Q(t,T)*A0-q0hi)/loss))

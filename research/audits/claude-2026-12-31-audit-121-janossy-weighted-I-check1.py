"""Claude audit check 1 (PR #121, 2026-12-31 12:00 UTC run).
Independent float recomputation of the Janossy count and weighted-I certificates
(8b6e24c/c24e666, 684e5e0/35cb686, 9c91b51/31265fd).
The two dual polynomials below are copied verbatim (as data) from
research/proposals/full-shape-janossy-refined-20261231.py and
research/proposals/weighted-I-janossy-uniform-20261231.py.
Method differs from the notes: PD(w) exact-count probabilities are computed from the
Janossy density prod(1/x_i) * rho((w-sum x)/0.05) (rho = Dickman), with no Newton inversion.
"""
DUAL_COUNT = [[['BV', [0, 0, 0, 0, 1, 0, 0, 0, 0, 0]], 10000000000000000], [['BV', [0, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 10000000000000002], [['BV', [0, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 6546656254201638], [['BV', [0, 0, 1, 1, 0, 0, 0, 0, 0, 0]], -7860278919776729], [['BV', [0, 0, 2, 0, 0, 0, 0, 0, 0, 0]], -1546656254201638], [['BV', [0, 1, 0, 0, 1, 0, 0, 0, 0, 0]], -7653682956749936], [['BV', [0, 1, 0, 1, 0, 0, 0, 0, 0, 0]], -7139721080218719], [['BV', [0, 1, 1, 0, 0, 0, 0, 0, 0, 0]], 3453343745798362], [['BV', [0, 2, 0, 0, 0, 0, 0, 0, 0, 0]], 5000000000000000], [['BV', [1, 0, 0, 0, 1, 0, 0, 0, 0, 0]], -6088235406334203], [['BV', [1, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 3453343745798360], [['BV', [1, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 7415419562151806], [['BV', [0, 3, 0, 0, 0, 0, 0, 0, 0, 0]], -2010055343208623], [['BV', [1, 1, 1, 0, 0, 0, 0, 0, 0, 0]], -9759288343137288], [['BV', [1, 2, 0, 0, 0, 0, 0, 0, 0, 0]], -7415419562151806], [['BV', [2, 0, 0, 1, 0, 0, 0, 0, 0, 0]], -4137946785951262], [['BV', [2, 0, 1, 0, 0, 0, 0, 0, 0, 0]], -1726671872899180], [['BV', [2, 1, 0, 0, 0, 0, 0, 0, 0, 0]], -2415419562151807], [['BV', [3, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 1666666666666667], [['BV', [3, 1, 0, 0, 0, 0, 0, 0, 0, 0]], -1292290218924096], [['BV', [4, 0, 0, 0, 0, 0, 0, 0, 0, 0]], -1250000000000000], [['BTref', [0, 0, 0, 2, 0, 0, 0, 0, 0, 0]], 273994461783968], [['partialBV', [0, 0, 1, 0, 1, 0, 0, 0, 0, 0]], 2694109422051166], [['BTref', [0, 1, 2, 0, 0, 0, 0, 0, 0, 0]], 1072936027659878], [['BTref', [0, 2, 0, 1, 0, 0, 0, 0, 0, 0]], 1127264562400281], [['BTref', [0, 2, 1, 0, 0, 0, 0, 0, 0, 0]], 1581183736849347], [['BTref', [1, 0, 1, 1, 0, 0, 0, 0, 0, 0]], 1728465281249578], [['partialBV', [1, 0, 2, 0, 0, 0, 0, 0, 0, 0]], 324426450874714], [['BTref', [1, 1, 0, 0, 1, 0, 0, 0, 0, 0]], 3115088217386555], [['BTref', [1, 1, 0, 1, 0, 0, 0, 0, 0, 0]], 2193676369099478], [['BTref', [2, 0, 0, 0, 1, 0, 0, 0, 0, 0]], 1088235406334202], [['BTref', [0, 0, 2, 2, 0, 0, 0, 0, 0, 0]], 817670192818954], [['BTref', [0, 0, 3, 0, 1, 0, 0, 0, 0, 0]], 32351570341854], [['BTref', [0, 0, 3, 1, 0, 0, 0, 0, 0, 0]], 536800920322516], [['BTref', [0, 0, 4, 0, 0, 0, 0, 0, 0, 0]], 38797651040814], [['BTref', [0, 1, 1, 0, 2, 0, 0, 0, 0, 0]], 185076117721564], [['BTref', [0, 1, 1, 1, 1, 0, 0, 0, 0, 0]], 686768449894690], [['BTref', [0, 1, 1, 2, 0, 0, 0, 0, 0, 0]], 559338871547848], [['BTref', [0, 1, 2, 1, 0, 0, 0, 0, 0, 0]], 226700278215769], [['BTref', [0, 2, 0, 0, 2, 0, 0, 0, 0, 0]], 641606241295057], [['BTref', [0, 2, 0, 1, 1, 0, 0, 0, 0, 0]], 180946069212476], [['BTref', [0, 2, 0, 2, 0, 0, 0, 0, 0, 0]], 25643863956448], [['BTref', [0, 3, 0, 0, 1, 0, 0, 0, 0, 0]], 334124121480765], [['BTref', [0, 4, 0, 0, 0, 0, 0, 0, 0, 0]], 197971956213384], [['BTref', [1, 0, 0, 1, 2, 0, 0, 0, 0, 0]], 45533772803733], [['BTref', [1, 0, 0, 2, 1, 0, 0, 0, 0, 0]], 2287570477690], [['BTref', [1, 0, 1, 0, 2, 0, 0, 0, 0, 0]], 222650185245810], [['BTref', [1, 3, 0, 0, 0, 0, 0, 0, 0, 0]], 2000977606874321], [['BTref', [2, 0, 0, 0, 2, 0, 0, 0, 0, 0]], -104], [['BTref', [2, 1, 1, 0, 0, 0, 0, 0, 0, 0]], 4102566782036572], [['BTref', [2, 2, 0, 0, 0, 0, 0, 0, 0, 0]], 2389376236908566], [['BTref', [3, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 1879209102009142], [['partialBV', [3, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 228106144012097], [['BTref', [0, 3, 0, 2, 0, 0, 0, 0, 0, 0]], 32199685567219], [['BTref', [0, 4, 0, 0, 1, 0, 0, 0, 0, 0]], 42230444515126], [['BTref', [1, 1, 2, 0, 1, 0, 0, 0, 0, 0]], 249853767241721], [['BTref', [1, 1, 2, 1, 0, 0, 0, 0, 0, 0]], 404264906625705], [['BTref', [1, 2, 1, 0, 1, 0, 0, 0, 0, 0]], 354140132162059], [['BTref', [1, 2, 1, 1, 0, 0, 0, 0, 0, 0]], 188873442535733], [['BTref', [1, 3, 0, 0, 0, 1, 0, 0, 0, 0]], 27], [['BTref', [2, 0, 0, 3, 0, 0, 0, 0, 0, 0]], 43180216912577], [['BTref', [2, 0, 1, 1, 1, 0, 0, 0, 0, 0]], 112546598748603], [['BTref', [2, 0, 1, 2, 0, 0, 0, 0, 0, 0]], 79090833767575], [['BTref', [2, 0, 2, 0, 1, 0, 0, 0, 0, 0]], 125422051940170], [['partialBV', [2, 3, 0, 0, 0, 0, 0, 0, 0, 0]], 458257146512860], [['BTref', [3, 0, 0, 0, 2, 0, 0, 0, 0, 0]], 2287570477795], [['partialBV', [3, 1, 1, 0, 0, 0, 0, 0, 0, 0]], 502108860901254], [['partialBV', [4, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 266305466322928], [['BTref', [4, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 214808412021275], [['BTref', [4, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 888645214879050], [['BTref', [5, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 416666666666684], [['BTref', [0, 6, 0, 0, 0, 0, 0, 0, 0, 0]], 27689912428079], [['BTref', [3, 0, 2, 1, 0, 0, 0, 0, 0, 0]], 2862320719511], [['BTref', [3, 0, 3, 0, 0, 0, 0, 0, 0, 0]], 49290266650130], [['BTref', [4, 0, 2, 0, 0, 0, 0, 0, 0, 0]], 14985084846147], [['BTref', [5, 0, 0, 0, 0, 1, 0, 0, 0, 0]], -4], [['partialBV', [5, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 148905993481367], [['partialBV', [6, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 69444444444449], [['partialBV', [6, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 926459290625], [['BTref', [7, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 1422974621144], [['BTref', [7, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 935117687518], [['BTref', [8, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 2049247601079], [['BTref', [8, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 443302771322]]
DUAL_WEIGHTED = [[['BV', [0, 0, 0, 0, 1, 0, 0, 0, 0, 0]], 13465666666666666], [['BV', [0, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 13830600000000000], [['BV', [0, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 8617225769531172], [['BV', [0, 0, 1, 1, 0, 0, 0, 0, 0, 0]], -10504698512568830], [['BV', [0, 0, 2, 0, 0, 0, 0, 0, 0, 0]], -2106525769531172], [['BV', [0, 1, 0, 0, 1, 0, 0, 0, 0, 0]], -10312723787692484], [['BV', [0, 1, 0, 1, 0, 0, 0, 0, 0, 0]], -9934673146096558], [['BV', [0, 1, 1, 0, 0, 0, 0, 0, 0, 0]], 4634240897135494], [['BV', [0, 2, 0, 0, 0, 0, 0, 0, 0, 0]], 6812166666666667], [['BV', [1, 0, 0, 0, 1, 0, 0, 0, 0, 0]], -8220203703703712], [['BV', [1, 0, 0, 1, 0, 0, 0, 0, 0, 0]], -610866666666665], [['BV', [1, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 4999174230468827], [['BV', [1, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 9939537170382770], [['BV', [0, 3, 0, 0, 0, 0, 0, 0, 0, 0]], -2810813697926794], [['BV', [1, 1, 1, 0, 0, 0, 0, 0, 0, 0]], -13464371749134810], [['BV', [1, 2, 0, 0, 0, 0, 0, 0, 0, 0]], -10054570503716102], [['BV', [2, 0, 0, 1, 0, 0, 0, 0, 0, 0]], -5171043623260426], [['BV', [2, 0, 1, 0, 0, 0, 0, 0, 0, 0]], -2729653781901079], [['BV', [2, 1, 0, 0, 0, 0, 0, 0, 0, 0]], -3155137170382770], [['BV', [3, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 2270722222222223], [['BV', [3, 1, 0, 0, 0, 0, 0, 0, 0, 0]], -1896609192586393], [['BV', [4, 0, 0, 0, 0, 0, 0, 0, 0, 0]], -1702711111111111], [['BTref', [0, 0, 0, 2, 0, 0, 0, 0, 0, 0]], 407678193225089], [['partialBV', [0, 0, 1, 0, 1, 0, 0, 0, 0, 0]], 3732419988530518], [['BTref', [0, 1, 2, 0, 0, 0, 0, 0, 0, 0]], 1510904468008703], [['BTref', [0, 2, 0, 1, 0, 0, 0, 0, 0, 0]], 1627132369343303], [['BTref', [0, 2, 1, 0, 0, 0, 0, 0, 0, 0]], 2321926874799899], [['BTref', [1, 0, 1, 1, 0, 0, 0, 0, 0, 0]], 2435239878976657], [['partialBV', [1, 0, 2, 0, 0, 0, 0, 0, 0, 0]], 411089986997201], [['BTref', [1, 1, 0, 0, 1, 0, 0, 0, 0, 0]], 4330887974794986], [['BTref', [1, 1, 0, 1, 0, 0, 0, 0, 0, 0]], 3142517892314296], [['BTref', [2, 0, 0, 0, 1, 0, 0, 0, 0, 0]], 1487370370370374], [['BTref', [0, 0, 2, 1, 1, 0, 0, 0, 0, 0]], 2149185385575], [['BTref', [0, 0, 2, 2, 0, 0, 0, 0, 0, 0]], 1033097192079667], [['BTref', [0, 0, 3, 0, 1, 0, 0, 0, 0, 0]], 59925960951176], [['BTref', [0, 0, 3, 1, 0, 0, 0, 0, 0, 0]], 745162141050027], [['BTref', [0, 0, 4, 0, 0, 0, 0, 0, 0, 0]], 46404534221873], [['BTref', [0, 1, 0, 3, 0, 0, 0, 0, 0, 0]], 2826945777991], [['BTref', [0, 1, 1, 0, 2, 0, 0, 0, 0, 0]], 303990853707996], [['BTref', [0, 1, 1, 1, 1, 0, 0, 0, 0, 0]], 891583675300828], [['BTref', [0, 1, 1, 2, 0, 0, 0, 0, 0, 0]], 685302912551840], [['BTref', [0, 1, 2, 1, 0, 0, 0, 0, 0, 0]], 490814615636263], [['BTref', [0, 2, 0, 0, 2, 0, 0, 0, 0, 0]], 824523103867617], [['BTref', [0, 2, 0, 1, 1, 0, 0, 0, 0, 0]], 265136678926740], [['BTref', [0, 2, 0, 2, 0, 0, 0, 0, 0, 0]], 7412339445418], [['BTref', [0, 3, 0, 0, 1, 0, 0, 0, 0, 0]], 467627871553026], [['BTref', [0, 4, 0, 0, 0, 0, 0, 0, 0, 0]], 297546724049092], [['BTref', [1, 0, 0, 1, 2, 0, 0, 0, 0, 0]], 63075617283951], [['BTref', [1, 0, 1, 0, 2, 0, 0, 0, 0, 0]], 304854281501071], [['BTref', [1, 3, 0, 0, 0, 0, 0, 0, 0, 0]], 2732495157520082], [['BTref', [2, 1, 1, 0, 0, 0, 0, 0, 0, 0]], 5745932834132057], [['BTref', [2, 2, 0, 0, 0, 0, 0, 0, 0, 0]], 3111503837049437], [['BTref', [3, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 2346523183648834], [['partialBV', [3, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 124484084526082], [['BTref', [0, 3, 0, 2, 0, 0, 0, 0, 0, 0]], 48728797146451], [['BTref', [0, 4, 0, 0, 1, 0, 0, 0, 0, 0]], 56168013624979], [['BTref', [1, 1, 2, 0, 1, 0, 0, 0, 0, 0]], 305830101801475], [['BTref', [1, 1, 2, 1, 0, 0, 0, 0, 0, 0]], 476361223431482], [['BTref', [1, 2, 1, 0, 1, 0, 0, 0, 0, 0]], 445808549288165], [['BTref', [1, 2, 1, 1, 0, 0, 0, 0, 0, 0]], 213369208829301], [['BTref', [2, 0, 0, 3, 0, 0, 0, 0, 0, 0]], 60640243157169], [['BTref', [2, 0, 1, 1, 1, 0, 0, 0, 0, 0]], 156050012668175], [['BTref', [2, 0, 1, 2, 0, 0, 0, 0, 0, 0]], 86803588792840], [['BTref', [2, 0, 2, 0, 1, 0, 0, 0, 0, 0]], 172283443105395], [['partialBV', [2, 3, 0, 0, 0, 0, 0, 0, 0, 0]], 562959104782783], [['partialBV', [3, 1, 1, 0, 0, 0, 0, 0, 0, 0]], 709378982618049], [['BTref', [3, 2, 0, 0, 0, 0, 0, 0, 0, 0]], 108135964559897], [['partialBV', [4, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 330122007048961], [['BTref', [4, 0, 1, 0, 0, 0, 0, 0, 0, 0]], 250578235172385], [['BTref', [4, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 1261616283582052], [['BTref', [5, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 567350000000000], [['BTref', [0, 6, 0, 0, 0, 0, 0, 0, 0, 0]], 35855309852142], [['BTref', [3, 0, 2, 1, 0, 0, 0, 0, 0, 0]], 638930910288], [['BTref', [3, 0, 3, 0, 0, 0, 0, 0, 0, 0]], 63681273196443], [['BTref', [4, 0, 2, 0, 0, 0, 0, 0, 0, 0]], 21180093929519], [['partialBV', [5, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 201602874324341], [['partialBV', [6, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 94448148148148], [['BTref', [7, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 1538930429702], [['BTref', [7, 0, 0, 1, 0, 0, 0, 0, 0, 0]], 1160911665976], [['BTref', [8, 0, 0, 0, 0, 0, 0, 0, 0, 0]], 3150421422150], [['BTref', [8, 1, 0, 0, 0, 0, 0, 0, 0, 0]], 117699598200]]
import sys
from fractions import Fraction as Q
from math import log, prod, factorial
import numpy as np
from scipy.signal import fftconvolve

EDGES = [Q(s) for s in ['.05', '.10', '.15', '.20', '.25', '.30', '.374', '.40', '.45', '.49', '.50']]
NB = 10
K0 = Q(5, 3); HH = Q(1, 2); A_ = Q(379, 1500); B_ = Q(223, 600)
DEN = 10 ** 16


def pats(m):
    out = []
    def rec(n, s):
        i = len(n)
        if i == NB:
            out.append(tuple(n)); return
        for k in range(int(s // EDGES[i]) + 1):
            rec(n + (k,), s - k * EDGES[i])
    rec((), m)
    return out


def ff(n, m):
    return prod(prod(range(nj - mj + 1, nj + 1)) if mj <= nj else 0 for nj, mj in zip(n, m))


def terms_of(dual):
    # same sign conventions as the notes: BV signed; BTref/partialBV clipped >= 0; partialBV enters with minus
    return [(k[0], tuple(k[1]), v if k[0] == 'BV' else max(0, v)) for k, v in dual]


def poly(terms, n):
    return sum(v * ff(n, m) * (-1 if kind == 'partialBV' else 1) for kind, m, v in terms)


ok = True
def check(cond, msg):
    global ok
    print(('PASS ' if cond else 'FAIL ') + msg)
    ok = ok and cond

# ---------- 1. exact combinatorics ----------
S44 = pats(B_); C = pats(K0); C42 = pats(Q(42, 25)); S45 = pats(Q(42, 25) - Q('1.295'))
check(len(S44) == 44 and len(C) == 34055 and len(C42) == 35373 and len(S45) == 45,
      'pattern counts 44 / 34055 / 35373 / 45: %d %d %d %d' % (len(S44), len(C), len(C42), len(S45)))
check(set(pats(B_ + Q(39, 40000))) == set(S44) and set(pats(K0 + Q(39, 40000))) == set(C),
      'pattern sets unchanged up to K0+39/40000 and b+39/40000')
TC = terms_of(DUAL_COUNT); TW = terms_of(DUAL_WEIGHTED)
check(len(TC) == 83 and len(TW) == 81, 'term counts 83 / 81')
etaC = max(Q(0), max(-Q(poly(TC, n), DEN) for n in C42))
etaW = max(Q(0), max(-Q(poly(TW, n), DEN) for n in C))
print('eta count  = %.7e (note 3.826666e-10)' % float(etaC))
print('eta weight = %.4e (note 1.704e-13)' % float(etaW))
check(abs(float(etaC) - 3.826666e-10) < 1e-15 and abs(float(etaW) - 1.704e-13) < 1e-17, 'eta values')
# eta over the K0 set equals the eta over the 42/25 set for the count dual
etaC0 = max(Q(0), max(-Q(poly(TC, n), DEN) for n in C))
check(etaC0 == etaC, 'count eta same on K=5/3 and K=42/25 pattern sets')

# ---------- 2. float grid for reciprocal-product measures ----------
h = 1e-5
NG = int(round(1 / h))
edges_f = [float(e) for e in EDGES]
binarr = []
for l, r in zip(edges_f, edges_f[1:]):
    i0, i1 = int(round(l / h)), int(round(r / h))
    x = np.arange(i0, i1) * h
    binarr.append((i0, np.log((x + h) / x)))   # exact cell masses of dx/x

cache = {}
def tup(u):
    """ordered-tuple measure prod dx_i/x_i, as array over index i: sum in [ (s0+i)h, (s0+i+k)h )."""
    if u in cache: return cache[u]
    if len(u) == 1:
        r = binarr[u[0]]
    else:
        s0, z = tup(u[:-1]); s1, w = binarr[u[-1]]
        z2 = fftconvolve(z, w)
        z2[z2 < 0] = 0
        z2 = z2[:NG - s0 - s1 + 5] if NG - s0 - s1 + 5 > 0 else z2[:1]
        r = (s0 + s1, z2)
    cache[u] = r
    return r

def centres(u):
    s0, z = tup(u)
    return (s0 + np.arange(len(z)) + len(u) / 2) * h, z

def expand(m):
    return tuple(i for i, j in enumerate(m) for _ in range(j))

def EP(terms):
    tot = 0.0
    for kind, m, v in terms:
        c = v / DEN
        if kind == 'BV':
            val = prod(log(edges_f[i + 1] / edges_f[i]) ** k for i, k in enumerate(m))
            tot += c * val
        elif kind == 'partialBV':
            s, z = centres(expand(m)); tot -= c * z[s < 0.5].sum()
        else:
            s, z = centres(expand(m))
            psi = np.where(s < 0.5, 1.0, 2 / np.maximum(1 - s, 1e-12))
            assert s[z > 0].max() < 1
            tot += c * (z * psi).sum()
    return tot

EPC = EP(TC); EPW = EP(TW)
print('E P count   = %.8f (note certified upper .6220037037)' % EPC)
print('E P weighted= %.8f (note certified upper .8360406232)' % EPW)

# ---------- 3. Dickman rho and PD(w) exact count law ----------
du = 1e-4
U = np.arange(0, 9 + du / 2, du)
rho = np.ones_like(U)
j1 = int(round(1 / du))
for j in range(j1 + 1, len(U)):
    # u rho'(u) = -rho(u-1): trapezoid
    f0 = rho[j - 1 - j1] / U[j - 1]; f1 = rho[j - j1] / U[j]
    rho[j] = rho[j - 1] - du * (f0 + f1) / 2
check(abs(rho[2 * j1] - (1 - log(2))) < 1e-7, 'Dickman rho(2)=1-log2: %.9f' % rho[2 * j1])
def rho_f(u):
    return np.interp(u, U, rho)

EPS = 0.05
WI = np.arange(int(round(0.2400 / h)), int(round(0.3760 / h)) + 1, 2)   # w = WI*h
wgrid = WI * h
def pn(n):
    if sum(n) == 0:
        return rho_f(wgrid / EPS)
    k = sum(n)
    s0, z = tup(expand(n))
    fac = prod(factorial(j) for j in n)
    z = z[:int(round(0.3760 / h)) - s0 + 2] / fac
    jj = np.arange(0, int(round(0.3760 / h)) + 2)
    x = (jj - k / 2) * h
    kap = np.where(x > 0, rho_f(np.maximum(x, 0) / EPS), 0.0)
    cv = fftconvolve(z, kap)
    idx = WI - s0
    out = np.where((idx >= 0) & (idx < len(cv)), cv[np.clip(idx, 0, len(cv) - 1)], 0.0)
    return out

PN = {n: pn(n) for n in S44}
tot = sum(PN.values())
mask = (wgrid >= float(A_) - 1e-9) & (wgrid <= float(B_) + 0.001)
check(np.abs(tot[mask] - 1).max() < 2e-4, 'sum_n p_n(w) = 1 on [a,b+.001]: max dev %.2e' % np.abs(tot[mask] - 1).max())

def integ(f, lo, hi):
    sel = (wgrid >= lo - 1e-12) & (wgrid <= hi + 1e-12)
    x = wgrid[sel]; y = f[sel]
    # correct for end mismatch with linear pieces
    return np.trapezoid(y, x) + y[0] * (x[0] - lo) + y[-1] * (hi - x[-1])

Hw = 2 / (0.5 - wgrid)
# count dual deficit
dC = {n: max(0.0, 1 - poly(TC, n) / DEN - float(etaC)) for n in S44}
lossC = integ(Hw * sum(PN[n] * dC[n] for n in S44), float(A_), float(B_))
totC = EPC + float(etaC) + lossC
print('count: loss %.6f (note upper .2381976 coarse / .2353839 signed; lower .2341629)  total %.6f' % (lossC, totC))
check(totC < 0.857388 and totC < 1000 / 1161, 'count total below .857388 and 1000/1161')
for J in (21, 38, 39):
    u = J / 40000
    l = integ(Hw * sum(PN[n] * dC[n] for n in S44), float(A_) + u, float(B_) + u)
    print('  shift u=%d/40000: true count bound %.6f' % (J, EPC + float(etaC) + l))
# old height-strip extension (37d1b13): tail on [b,b+1/15000] with d<=1
print('  tail bound 2/1924 = %.7f' % (2 / 1924))

# weighted dual
AW = {n: poly(TW, n) / DEN + float(etaW) for n in S44}
for dK, note in ((0.0, 1.1652807207), (1e-4, 1.1661562442)):
    K = 5 / 3 + dK
    integrand = Hw * sum(PN[n] * np.maximum(0, K - wgrid - AW[n]) for n in S44)
    lw = integ(integrand, float(A_) + dK, float(B_) + dK)
    tw = EPW + float(etaW) + lw
    print('weighted dK=%.4f: loss %.6f total %.6f (note certified %.10f); K-1/2-total = %.6f' % (dK, lw, tw, note, K - 0.5 - tw))
    check(tw < note, 'weighted true value below certified bound at dK=%g' % dK)

# trivial bound and ratio checks quoted in the notes
check(abs(0.857388 * 1.414 - 1.21235) < 1e-5, 'crude count*1.414 = 1.21235')
print('ALL PASS' if ok else 'SOME FAIL')
sys.exit(0 if ok else 1)

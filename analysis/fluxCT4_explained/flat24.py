import sys
sys.path.insert(0, "/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts")
import mpmath as mp
import direct_gp as dg
from fractions import Fraction

for dps, r in ((80, 6), (200, 40), (300, 80), (400, 160)):
    mp.mp.dps = dps
    h, l = mp.mpf(1), mp.mpf(r)
    data = [(False, True, mp.mpf(mm), mp.mpf(rr) + mp.mpf(1)/2) for mm in (-1, 0, 1) for rr in (-2, -1, 0, 1)] + \
           [(True, False, mp.mpf(k) + mp.mpf(1)/2, mp.mpf(n)) for n in (-1, 0, 1) for k in (-2, -1, 0, 1)]
    w = dg.gp_weights((False, False, 0, 0), data, h, l)
    xw = [w[4*a:4*a + 4] for a in range(3)]
    print(f"ell/dx = {r:4d}: own line {[round(v, 6) for v in xw[1]]}  side lines {[round(v, 6) for v in xw[0]]}")
print("as fractions (from ell/dx = 160):", [str(Fraction(v).limit_denominator(2000)) for v in xw[1]], [str(Fraction(v).limit_denominator(2000)) for v in xw[0]])

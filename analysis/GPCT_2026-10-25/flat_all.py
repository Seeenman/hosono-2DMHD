# Flat-limit (ell/dx -> infinity) weights of the GPCT corner EMF reconstruction stencils
import sys
import io
import contextlib
from fractions import Fraction
from math import lcm
sys.path.insert(0, "/home/seanriedel/.claude/jobs/741766b7/tmp/ct4")
with contextlib.redirect_stdout(io.StringIO()):
    import direct_gp as dg
import mpmath as mp

STENCILS = {2: (0, 1), 4: (1, 1), 6: (1, 2), 8: (2, 2)}


def weights(L, R, ratio, dps):
    mp.mp.dps = dps
    xf = [(m, r) for m in range(-L, L + 1) for r in range(-R, R)]
    data = [(False, True, mp.mpf(m), mp.mpf(r) + mp.mpf(1)/2) for m, r in xf] + \
           [(True, False, mp.mpf(r) + mp.mpf(1)/2, mp.mpf(m)) for m, r in xf]
    w = dg.gp_weights((False, False, 0, 0), data, mp.mpf(1), mp.mpf(ratio))
    return xf, w[:len(xf)]


for p, (L, R) in STENCILS.items():
    xf, w1 = weights(L, R, 400, 700)
    _, w2 = weights(L, R, 800, 900)
    change = max(abs(a - b) for a, b in zip(w1, w2))
    fr = [Fraction(float(v)).limit_denominator(100000) for v in w2]
    den = lcm(*[f.denominator for f in fr])
    nums = {f: int(fr[i]*den) for i, f in enumerate(xf)}
    print(f"GPCT-{p}: change between ell/dx 400 and 800 = {change:.1e}, common denominator {den}")
    for m in range(-L, L + 1):
        print(f"   x faces on line {m:+d} (rows {-R}..{R-1}): " + " ".join(f"{nums[(m, r)]:4d}" for r in range(-R, R)))
    print(f"   sum of x-face weights = {sum(nums.values())}/{den}")

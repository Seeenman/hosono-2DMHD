# Compare the corner weights printed by the Fortran GPCT_init with an mpmath computation
import re
import sys
import io
import contextlib
sys.path.insert(0, "/home/seanriedel/.claude/jobs/741766b7/tmp/ct4")
with contextlib.redirect_stdout(io.StringIO()):
    import direct_gp as dg
import mpmath as mp

mp.mp.dps = 80
root = sys.argv[1]
half = {2: (0, 1), 4: (1, 1), 6: (1, 2), 8: (2, 2)}
ell_over_dx = float(sys.argv[2]) if len(sys.argv) > 2 else 6.0
for p, (L, R) in half.items():
    log = open(f"{root}/w{p}/run.log").read()
    block = log.split("x face weights (m, r, weight):")[1].split("face EMF")[0]
    fortran = {(int(a), int(b)): float(c) for a, b, c in re.findall(r"(-?\d+)\s+(-?\d+)\s+(\S+)", block)}
    xf = [(m, r) for m in range(-L, L + 1) for r in range(-R, R)]
    yf = [(r, m) for m, r in xf]
    h, l = mp.mpf(1), mp.mpf(ell_over_dx)
    data = [(False, True, mp.mpf(m)*h, (mp.mpf(r) + mp.mpf(1)/2)*h) for m, r in xf] + \
           [(True, False, (mp.mpf(k) + mp.mpf(1)/2)*h, mp.mpf(n)*h) for k, n in yf]
    w = dg.gp_weights((False, False, 0, 0), data, h, l)
    err = max(abs(fortran[f] - w[i]) for i, f in enumerate(xf))
    radius = re.search(r"MOOD update radius:\s+(\d+)", log).group(1)
    guard = re.search(r"guard cells needed:\s+(\d+)", log).group(1)
    print(f"order {p}: {2*len(xf)} faces, max |Fortran - mpmath| = {err:.1e}, guard cells {guard}, MOOD update radius {radius}")

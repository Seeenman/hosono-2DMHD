# Accuracy of the GP-MOOD reconstruction prediction vectors (cell averages on the diamond
# stencil -> point values at the face quadrature points): direct quad precision Cholesky
# (GP_init) and GP_sqExpPredVect, against mpmath at high precision.
import os
import subprocess
import sys
import io
import contextlib
import numpy as np
import mpmath as mp
sys.path.insert(0, "/home/seanriedel/.claude/jobs/741766b7/tmp/ct4")
with contextlib.redirect_stdout(io.StringIO()):
    import direct_gp as dg

D = "/home/seanriedel/.claude/jobs/741766b7/tmp/gpcheck"
PAR = """grid_Nx = 64
grid_Ny = 64
grid_xBeg = 0.0
grid_xEnd = 1.0
grid_yBeg = 0.0
grid_yEnd = 1.0
GP_maxRadius = 3
GP_ell = {ell}
"""


def stencil(rr):
    return [(i, j) for i in range(-rr, rr + 1) for j in range(-rr, rr + 1) if abs(i) + abs(j) <= rr]


def read_dump(path):
    out = {}
    lines = open(path).read().split("\n")
    k = 0
    while k + 2 < len(lines) and lines[k].strip():
        head = lines[k].split()
        rr, face, q = int(head[0]), int(head[1]), int(head[2])
        target = (mp.mpf(head[3]), mp.mpf(head[4]))
        direct = np.array([float(v) for v in lines[k + 1].split()])
        stable = np.array([float(v) for v in lines[k + 2].split()])
        out[(rr, face, q)] = (target, direct, stable)
        k += 3
    return out


print("max error of the reconstruction prediction vectors against mpmath (all faces and quadrature points)")
for ratio, dps in ((6, 80), (24, 150), (48, 200), (96, 260), (200, 340), (500, 450)):
    par = os.path.join(D, f"r{ratio}.par")
    open(par, "w").write(PAR.format(ell=repr(ratio/64)))
    rc = subprocess.call([os.path.join(D, "dump_gp.ex"), par, os.path.join(D, f"r{ratio}.txt")],
                         stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if rc != 0:
        print(f"  ell/dx = {ratio}: dump_gp failed (exit {rc}), i.e. the direct solve broke down")
        continue
    dump = read_dump(os.path.join(D, f"r{ratio}.txt"))
    mp.mp.dps = dps
    err = {}
    for (rr, face, q), (target, direct, stable) in dump.items():
        data = [(True, True, mp.mpf(i), mp.mpf(j)) for i, j in stencil(rr)]
        w = dg.gp_weights((False, False, target[0], target[1]), data, mp.mpf(1), mp.mpf(ratio))
        w = np.array(w)
        ed, es = err.get(rr, (0.0, 0.0))
        err[rr] = (max(ed, np.abs(direct - w).max()), max(es, np.abs(stable - w).max()))
    print(f"  ell/dx = {ratio:4d}: " + "   ".join(f"R{rr} direct {e[0]:.1e}, series+QR {e[1]:.1e}" for rr, e in sorted(err.items())))

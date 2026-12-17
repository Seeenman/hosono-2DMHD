# CP Alfven convergence of GPCT-4/6/8 with SSPRK(10,4) and Richardson extrapolation in time.
# Each resolution runs at cfl c and c/2 with c = 0.4 (32/N)^0.6, so dt ~ dx^1.6 and the
# extrapolated solution's leftover dt^5 time error falls like dx^8.
import json
import os
import sys
T = "/home/seanriedel/.claude/jobs/741766b7/tmp"
W = "/home/seanriedel/repos/hosono-2DMHD/.claude/worktrees/GPCT-impl"
ROOT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"
os.makedirs(ROOT, exist_ok=True)
NS = [int(n) for n in sys.argv[1].split(",")] if len(sys.argv) > 1 else [32, 64, 128, 256]
ORDERS = [int(p) for p in sys.argv[2].split(",")] if len(sys.argv) > 2 else [4, 6, 8]
tag = sys.argv[3] if len(sys.argv) > 3 else "rich"


def cfl(nx):
    return round(0.4*(32/nx)**0.6, 12)


runs = []
# biggest runs first so the pool finishes together
for nx in sorted(NS, reverse=True):
    for p in ORDERS:
        for half in (False, True):
            c = cfl(nx)/2 if half else cfl(nx)
            runs.append({"name": f"CPAlfvenWave2d-GPCT{p}-ssprk104-{'half' if half else 'full'}-Nx_{nx}-Ny_{nx//2}",
                         "problem": "CPAlfvenWave2d",
                         "set": {"sim_GPCTorder": p, "GP_maxRadius": 3, "grid_Nx": nx, "grid_Ny": nx//2, "sim_cfl": c,
                                 "sim_timeIntegrator": "'ssprk104'", "sim_outputFreqTime": 1.0}})
json.dump({"exe": W + "/_build_gpct_rel/hosono-2DMHD.ex", "par_dir": W + "/par", "root": ROOT, "runs": runs},
          open(f"{T}/batch_{tag}.json", "w"), indent=1)
print(len(runs), [r["set"]["sim_cfl"] for r in runs[:2]])

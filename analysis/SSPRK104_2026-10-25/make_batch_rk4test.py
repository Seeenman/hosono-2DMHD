# Quick checks of SSPRK(10,4) on the CP Alfven wave, GPCT-6, R3, N = 32
import json
import os
T = "/home/seanriedel/.claude/jobs/741766b7/tmp"
W = "/home/seanriedel/repos/hosono-2DMHD/.claude/worktrees/GPCT-impl"
ROOT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"
os.makedirs(ROOT, exist_ok=True)
runs = []


def add(ti, cfl, nx=32, p=6):
    runs.append({"name": f"CPAlfvenWave2d-GPCT{p}-{ti}-cfl_{cfl:g}-Nx_{nx}-Ny_{nx//2}", "problem": "CPAlfvenWave2d",
                 "set": {"sim_GPCTorder": p, "GP_maxRadius": 3, "grid_Nx": nx, "grid_Ny": nx//2, "sim_cfl": cfl,
                         "sim_timeIntegrator": f"'{ti}'", "sim_outputFreqTime": 1.0}})


add("rk3", 0.4)
for c in (0.4, 0.2, 0.1, 0.05, 0.025, 1.2, 2.4, 3.0):
    add("ssprk104", c)
json.dump({"exe": W + "/_build_gpct_rel/hosono-2DMHD.ex", "par_dir": W + "/par", "root": ROOT, "runs": runs},
          open(f"{T}/batch_rk4test.json", "w"), indent=1)
print(len(runs))

# Field loop 256x128 with SSPRK(10,4): GPCT-4 and GPCT-8 at cfl 0.8 (GPCT-6 is done), and GPCT-6 at cfl 0.4
# to check that cfl 0.8 is converged in time
import json
T = "/home/seanriedel/.claude/jobs/741766b7/tmp"
W = "/home/seanriedel/repos/hosono-2DMHD/.claude/worktrees/GPCT-impl"
ROOT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"
runs = []
for p, cfl in ((4, 0.8), (8, 0.8), (6, 0.4)):
    name = f"fieldLoop2d-GPCT{p}-ssprk104-Nx_256-Ny_128" + ("" if cfl == 0.8 else f"-cfl_{cfl:g}")
    runs.append({"name": name, "problem": "fieldLoop2d",
                 "set": {"sim_GPCTorder": p, "grid_Nx": 256, "grid_Ny": 128, "sim_cfl": cfl,
                         "sim_timeIntegrator": "'ssprk104'"}})
json.dump({"exe": W + "/_build_gpct_rel/hosono-2DMHD.ex", "par_dir": W + "/par", "root": ROOT, "runs": runs},
          open(f"{T}/batch_fl104.json", "w"), indent=1)

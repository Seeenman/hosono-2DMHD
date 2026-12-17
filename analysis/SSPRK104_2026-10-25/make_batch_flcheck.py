# Field loop check: GPCT-6 at 256x128 with SSPRK(10,4) at the RK3 run's cfl (0.8), to see how much of the
# RK3 field loop result is time error
import json
T = "/home/seanriedel/.claude/jobs/741766b7/tmp"
W = "/home/seanriedel/repos/hosono-2DMHD/.claude/worktrees/GPCT-impl"
ROOT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"
runs = [{"name": "fieldLoop2d-GPCT6-ssprk104-Nx_256-Ny_128", "problem": "fieldLoop2d",
         "set": {"sim_GPCTorder": 6, "grid_Nx": 256, "grid_Ny": 128, "sim_timeIntegrator": "'ssprk104'"}}]
json.dump({"exe": W + "/_build_gpct_rel/hosono-2DMHD.ex", "par_dir": W + "/par", "root": ROOT, "runs": runs},
          open(f"{T}/batch_flcheck.json", "w"), indent=1)

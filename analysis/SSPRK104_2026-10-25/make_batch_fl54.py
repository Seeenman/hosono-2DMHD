# Field loop 256x128 with SSPRK(5,4) at cfl 0.8, GPCT-4/6/8 (the integrator used throughout the paper)
import json
T = "/home/seanriedel/.claude/jobs/741766b7/tmp"
W = "/home/seanriedel/repos/hosono-2DMHD/.claude/worktrees/GPCT-impl"
ROOT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"
runs = [{"name": f"fieldLoop2d-GPCT{p}-ssprk54-Nx_256-Ny_128", "problem": "fieldLoop2d",
         "set": {"sim_GPCTorder": p, "grid_Nx": 256, "grid_Ny": 128, "sim_cfl": 0.8, "sim_timeIntegrator": "'ssprk54'"}}
        for p in (4, 6, 8)]
json.dump({"exe": W + "/_build_gpct_rel/hosono-2DMHD.ex", "par_dir": W + "/par", "root": ROOT, "runs": runs},
          open(f"{T}/batch_fl54.json", "w"), indent=1)

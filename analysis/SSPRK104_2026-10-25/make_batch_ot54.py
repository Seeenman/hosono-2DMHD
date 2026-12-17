# Orszag-Tang 400^2 with SSPRK(5,4), GPCT-4/6/8, separate runs to tmax 0.5 and 1.0 (outputs land just past
# nominal times otherwise); everything else as in the RK3 runs of _simulations/GPCT_2026-10-25
import json
T = "/home/seanriedel/.claude/jobs/741766b7/tmp"
W = "/home/seanriedel/repos/hosono-2DMHD/.claude/worktrees/GPCT-impl"
ROOT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"
runs = []
for tmax, freq in ((1.0, 0.1), (0.5, 0.5)):
    for p in (8, 6, 4):
        runs.append({"name": f"Orszag-Tang_vortex2d-GPCT{p}-ssprk54-Nx_400-Ny_400-tmax_{tmax:.1f}",
                     "problem": "Orszag-Tang_vortex2d",
                     "set": {"sim_GPCTorder": p, "grid_Nx": 400, "grid_Ny": 400, "sim_cfl": 0.8, "sim_tmax": tmax,
                             "sim_outputFreqTime": freq, "GP_maxRadius": 3, "sim_timeIntegrator": "'ssprk54'"}})
json.dump({"exe": W + "/_build_gpct_rel/hosono-2DMHD.ex", "par_dir": W + "/par", "root": ROOT, "runs": runs},
          open(f"{T}/batch_ot54.json", "w"), indent=1)

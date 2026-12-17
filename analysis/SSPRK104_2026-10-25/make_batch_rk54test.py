# Checks of SSPRK(5,4) on the CP Alfven wave, GPCT-6, R3, N = 32: time order, and that rk3 and ssprk104
# are bitwise unchanged by the new build
import json
T = "/home/seanriedel/.claude/jobs/741766b7/tmp"
W = "/home/seanriedel/repos/hosono-2DMHD/.claude/worktrees/GPCT-impl"
ROOT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"
runs = []


def add(ti, cfl, tag=""):
    runs.append({"name": f"CPAlfvenWave2d-GPCT6-{ti}-cfl_{cfl:g}-Nx_32-Ny_16{tag}", "problem": "CPAlfvenWave2d",
                 "set": {"sim_GPCTorder": 6, "GP_maxRadius": 3, "grid_Nx": 32, "grid_Ny": 16, "sim_cfl": cfl,
                         "sim_timeIntegrator": f"'{ti}'", "sim_outputFreqTime": 1.0}})


for c in (0.4, 0.2, 0.1, 0.05, 0.025):
    add("ssprk54", c)
add("rk3", 0.4, "-newbuild")
add("ssprk104", 0.4, "-newbuild")
json.dump({"exe": W + "/_build_gpct_rel/hosono-2DMHD.ex", "par_dir": W + "/par", "root": ROOT, "runs": runs},
          open(f"{T}/batch_rk54test.json", "w"), indent=1)

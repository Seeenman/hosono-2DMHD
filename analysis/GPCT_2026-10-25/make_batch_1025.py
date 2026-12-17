import json

W = "/home/seanriedel/repos/hosono-2DMHD/.claude/worktrees/GPCT-impl"
ROOT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/GPCT_2026-10-25"
b = {"exe": W + "/_build_gpct_rel/hosono-2DMHD.ex", "par_dir": W + "/par", "root": ROOT, "runs": []}
orders = (4, 6, 8)
# longest first, so the pool stays busy
for p in orders:
    b["runs"].append({"name": f"Orszag-Tang_vortex2d-GPCT{p}-Nx_400-Ny_400-tmax_1.0", "problem": "Orszag-Tang_vortex2d",
                      "set": {"sim_GPCTorder": p, "grid_Nx": 400, "grid_Ny": 400, "sim_tmax": 1.0, "sim_outputFreqTime": 0.1}})
for p in orders:
    b["runs"].append({"name": f"Orszag-Tang_vortex2d-GPCT{p}-Nx_400-Ny_400-tmax_0.5", "problem": "Orszag-Tang_vortex2d",
                      "set": {"sim_GPCTorder": p, "grid_Nx": 400, "grid_Ny": 400, "sim_tmax": 0.5, "sim_outputFreqTime": 0.5}})
# CP Alfven wave: dt ~ dx^(p/3) so that RK3's time error stays below the spatial error of GPCT-p
for nx in (256, 128, 64, 32):
    for p in orders:
        cfl = 0.4*(32/nx)**((p - 3)/3)
        b["runs"].append({"name": f"CPAlfvenWave2d-GPCT{p}-R3-Nx_{nx}-Ny_{nx//2}", "problem": "CPAlfvenWave2d",
                          "set": {"sim_GPCTorder": p, "GP_maxRadius": 3, "grid_Nx": nx, "grid_Ny": nx//2,
                                  "sim_cfl": round(cfl, 8), "sim_outputFreqTime": 1.0}})
for p in orders:
    b["runs"].append({"name": f"fieldLoop2d-GPCT{p}-Nx_256-Ny_128", "problem": "fieldLoop2d",
                      "set": {"sim_GPCTorder": p, "grid_Nx": 256, "grid_Ny": 128}})
json.dump(b, open("/home/seanriedel/.claude/jobs/741766b7/tmp/batch_1025.json", "w"), indent=1)
print(len(b["runs"]), "runs")
for r in b["runs"]:
    print(" ", r["name"], r["set"].get("sim_cfl", ""))

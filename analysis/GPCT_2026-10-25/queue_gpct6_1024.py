# Wait until the 512x256 Alfven batches have exited, then run GPCT-6 at 1024x512 on all 12 threads
import json
import subprocess
import time

T = "/home/seanriedel/.claude/jobs/741766b7/tmp"
W = "/home/seanriedel/repos/hosono-2DMHD/.claude/worktrees/GPCT-impl"
ROOT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/GPCT_2026-10-25"


def running(tag):
    return subprocess.call(["pgrep", "-f", tag], stdout=subprocess.DEVNULL) == 0


while running("batch_alf512_a.json") or running("batch_alf512_b.json"):
    time.sleep(60)

nx, p = 1024, 6
batch = {"exe": W + "/_build_gpct_rel/hosono-2DMHD.ex", "par_dir": W + "/par", "root": ROOT,
         "runs": [{"name": f"CPAlfvenWave2d-GPCT{p}-R3-Nx_{nx}-Ny_{nx//2}", "problem": "CPAlfvenWave2d", "threads": 12,
                   "set": {"sim_GPCTorder": p, "GP_maxRadius": 3, "grid_Nx": nx, "grid_Ny": nx//2,
                           "sim_cfl": round(0.4*(32/nx)**((p - 3)/3), 10), "sim_outputFreqTime": 1.0}}]}
json.dump(batch, open(f"{T}/batch_alf1024_gpct6.json", "w"), indent=1)
print(time.strftime("%Y-%m-%d %H:%M"), "starting GPCT-6 at 1024x512", flush=True)
subprocess.call(["/home/seanriedel/.pyenv/versions/3.14.0/bin/python3", f"{T}/gpct_runs.py", f"{T}/batch_alf1024_gpct6.json", "--jobs", "1"])
print(time.strftime("%Y-%m-%d %H:%M"), "finished", flush=True)

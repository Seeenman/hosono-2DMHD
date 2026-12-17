# Higher resolution CP Alfven wave runs for the GPCT convergence plot, with threads set per run
import json

T = "/home/seanriedel/.claude/jobs/741766b7/tmp"
# let gpct_runs.py take a per-run thread count
p = f"{T}/gpct_runs.py"
s = open(p).read()
x = """    env = dict(os.environ, OMP_NUM_THREADS=str(threads))"""
if x in s:
    s = s.replace(x, """    env = dict(os.environ, OMP_NUM_THREADS=str(run.get("threads", threads)))""")
    s = s.replace("""#              "runs": [{"name": ..., "problem": ..., "set": {"key": value, ...}}, ...]}""",
                  """#              "runs": [{"name": ..., "problem": ..., "set": {"key": value, ...}, "threads": optional}, ...]}""")
    open(p, "w").write(s)

W = "/home/seanriedel/repos/hosono-2DMHD/.claude/worktrees/GPCT-impl"
ROOT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/GPCT_2026-10-25"
base = {"exe": W + "/_build_gpct_rel/hosono-2DMHD.ex", "par_dir": W + "/par", "root": ROOT}


def run(order, nx, threads):
    cfl = 0.4*(32/nx)**((order - 3)/3)       # dt ~ dx^(order/3)
    return {"name": f"CPAlfvenWave2d-GPCT{order}-R3-Nx_{nx}-Ny_{nx//2}", "problem": "CPAlfvenWave2d", "threads": threads,
            "set": {"sim_GPCTorder": order, "GP_maxRadius": 3, "grid_Nx": nx, "grid_Ny": nx//2,
                    "sim_cfl": round(cfl, 10), "sim_outputFreqTime": 1.0}}


a = [run(8, 512, 8)]
b = [run(4, 512, 4), run(6, 512, 4), run(4, 1024, 4)]
json.dump(dict(base, runs=a), open(f"{T}/batch_alf512_a.json", "w"), indent=1)
json.dump(dict(base, runs=b), open(f"{T}/batch_alf512_b.json", "w"), indent=1)
for r in a + b:
    print(r["name"], "cfl", r["set"]["sim_cfl"], "threads", r["threads"])

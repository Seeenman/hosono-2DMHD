# Set up and run batches of hosono-2DMHD runs for the GPCT tests.
# usage: python3 gpct_runs.py <batch.json> [--jobs J] [--threads T]
# batch.json: {"root": dir, "exe": path, "par_dir": dir,
#              "runs": [{"name": ..., "problem": ..., "set": {"key": value, ...}, "threads": optional}, ...]}
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor


def write_par(src, dst, name, settings):
    s = open(src).read()
    settings = dict(settings)
    settings["sim_dataFileBaseName"] = f"'data/{name}'"
    for key, val in settings.items():
        pat = re.compile(rf"^{re.escape(key)}\s*=.*$", re.M)
        if pat.search(s):
            s = pat.sub(f"{key} = {val}", s)
        else:
            s += f"\n{key} = {val}\n"
    open(dst, "w").write(s)


def run_one(cfg, run, threads):
    d = os.path.join(cfg["root"], run["name"])
    os.makedirs(os.path.join(d, "data"), exist_ok=True)
    par = os.path.join(d, run["name"] + ".par")
    write_par(os.path.join(cfg["par_dir"], run["problem"] + "_default.par"), par, run["name"], run.get("set", {}))
    env = dict(os.environ, OMP_NUM_THREADS=str(run.get("threads", threads)))
    t0 = time.time()
    with open(os.path.join(d, "run.log"), "w") as log:
        rc = subprocess.call([os.path.abspath(cfg["exe"]), os.path.basename(par)], cwd=d, stdout=log, stderr=subprocess.STDOUT, env=env)
    dt = time.time() - t0
    open(os.path.join(d, "time.txt"), "w").write(f"{dt:.1f} s, exit {rc}\n")
    return run["name"], rc, dt


if __name__ == "__main__":
    cfg = json.load(open(sys.argv[1]))
    jobs = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 1
    threads = int(sys.argv[sys.argv.index("--threads") + 1]) if "--threads" in sys.argv else 4
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for name, rc, dt in pool.map(lambda r: run_one(cfg, r, threads), cfg["runs"]):
            print(f"{name:60s} exit {rc}  {dt:8.1f} s", flush=True)

# L1 error of By after one period against the time step, for every finished CP Alfven run
import glob, os, h5py, numpy as np
R = "/home/seanriedel/repos/hosono-2DMHD/_simulations/GPCT_2026-10-25"
for p in (4, 6, 8):
    for nx in (32, 64, 128, 256, 512, 1024):
        d = f"{R}/CPAlfvenWave2d-GPCT{p}-R3-Nx_{nx}-Ny_{nx//2}"
        fs = sorted(glob.glob(f"{d}/data/*_[0-9][0-9][0-9][0-9][0-9].h5"))
        if len(fs) < 2: continue
        with h5py.File(fs[0]) as a, h5py.File(fs[-1]) as b:
            if abs(b["time"][0] - 1) > 1e-12: continue
            e = np.abs(b["magy"][()] - a["magy"][()]).mean()
        dt = [float(l.split()[2]) for l in open(f"{d}/run.log") if len(l.split()) == 3 and l.split()[0].isdigit()]
        print(f"GPCT-{p} N={nx:5d} dt={np.median(dt):.4e} err={e:.3e} err/dt^3={e/np.median(dt)**3:.4e}")

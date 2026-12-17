# SSPRK(10,4) checks: final time, L1 error of By after one period, and the time order from successive halvings of cfl
import glob
import h5py
import numpy as np

ROOT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"


def last(name):
    fs = sorted(glob.glob(f"{ROOT}/{name}/data/*_[0-9][0-9][0-9][0-9][0-9].h5"))
    with h5py.File(fs[0]) as a, h5py.File(fs[-1]) as b:
        return float(b["time"][0]), a["magy"][()], b["magy"][()], b["divb"][()]


sols = {}
for d in sorted(glob.glob(f"{ROOT}/CPAlfvenWave2d-GPCT6-*-Nx_32-Ny_16")):
    name = d.split("/")[-1]
    t, b0, b1, dv = last(name)
    steps = sum(1 for l in open(f"{d}/run.log") if len(l.split()) == 3 and l.split()[0].isdigit())
    print(f"{name:52s} t={t:.6f} steps={steps:5d} err={np.abs(b1 - b0).mean():.4e} max|divB|={np.abs(dv).max():.1e}")
    sols[name] = b1
print("\nSSPRK(10,4) time order from successive cfl halvings (L1 of the difference of By)")
cfls = [0.4, 0.2, 0.1, 0.05, 0.025]
B = [sols[f"CPAlfvenWave2d-GPCT6-ssprk104-cfl_{c:g}-Nx_32-Ny_16"] for c in cfls]
d = [np.abs(B[i] - B[i + 1]).mean() for i in range(len(B) - 1)]
for i in range(len(d)):
    print(f"  |B({cfls[i]:g}) - B({cfls[i + 1]:g})| = {d[i]:.3e}" + (f"  rate {np.log2(d[i - 1]/d[i]):.2f}" if i else ""))
rk3 = sols["CPAlfvenWave2d-GPCT6-rk3-cfl_0.4-Nx_32-Ny_16"]
print(f"\nRK3 at cfl 0.4 vs SSPRK(10,4) at cfl 0.025: {np.abs(rk3 - B[-1]).mean():.3e}")
for c in (0.4, 1.2, 2.4, 3.0):
    print(f"SSPRK(10,4) at cfl {c:g} vs cfl 0.025: {np.abs(sols[f'CPAlfvenWave2d-GPCT6-ssprk104-cfl_{c:g}-Nx_32-Ny_16'] - B[-1]).mean():.3e}")

# SSPRK(5,4) checks: time order from successive cfl halvings, agreement with SSPRK(10,4) at small dt,
# and bitwise regression of rk3 and ssprk104
import glob
import h5py
import numpy as np

ROOT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"


def final(name):
    fs = sorted(glob.glob(f"{ROOT}/{name}/data/*_[0-9][0-9][0-9][0-9][0-9].h5"))
    with h5py.File(fs[0]) as a, h5py.File(fs[-1]) as b:
        assert abs(b["time"][0] - 1) < 1e-12
        return a["magy"][()], {k: b[k][()] for k in ("dens", "magx", "magy", "magz", "velx", "vely", "ener")}


cfls = [0.4, 0.2, 0.1, 0.05, 0.025]
B = [final(f"CPAlfvenWave2d-GPCT6-ssprk54-cfl_{c:g}-Nx_32-Ny_16")[1]["magy"] for c in cfls]
d = [np.abs(B[i] - B[i + 1]).mean() for i in range(len(B) - 1)]
print("SSPRK(5,4) time order from successive cfl halvings (L1 of the By difference)")
for i in range(len(d)):
    print(f"  |B({cfls[i]:g}) - B({cfls[i + 1]:g})| = {d[i]:.3e}" + (f"  rate {np.log2(d[i - 1]/d[i]):.2f}" if i else ""))
b0, ref104 = final("CPAlfvenWave2d-GPCT6-ssprk104-cfl_0.025-Nx_32-Ny_16")
print(f"SSPRK(5,4) vs SSPRK(10,4), both at cfl 0.025: {np.abs(B[-1] - ref104['magy']).mean():.2e}")
for c in (0.4, 0.2):
    print(f"time error at cfl {c:g}: SSPRK(5,4) {np.abs(final(f'CPAlfvenWave2d-GPCT6-ssprk54-cfl_{c:g}-Nx_32-Ny_16')[1]['magy'] - ref104['magy']).mean():.2e}"
          f", SSPRK(10,4) {np.abs(final(f'CPAlfvenWave2d-GPCT6-ssprk104-cfl_{c:g}-Nx_32-Ny_16')[1]['magy'] - ref104['magy']).mean():.2e}")
for ti in ("rk3", "ssprk104"):
    old = final(f"CPAlfvenWave2d-GPCT6-{ti}-cfl_0.4-Nx_32-Ny_16")[1]
    new = final(f"CPAlfvenWave2d-GPCT6-{ti}-cfl_0.4-Nx_32-Ny_16-newbuild")[1]
    print(f"{ti}: max |new build - old build| over all fields = {max(np.abs(new[k] - old[k]).max() for k in old)}")

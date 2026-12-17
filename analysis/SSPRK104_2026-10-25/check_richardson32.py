# Richardson in time with SSPRK(10,4) at N = 32: how close (16 B(c/2) - B(c))/15 gets to the time-converged solution
import glob
import h5py
import numpy as np

ROOT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"


def By(c):
    fs = sorted(glob.glob(f"{ROOT}/CPAlfvenWave2d-GPCT6-ssprk104-cfl_{c:g}-Nx_32-Ny_16/data/*_[0-9][0-9][0-9][0-9][0-9].h5"))
    with h5py.File(fs[0]) as a, h5py.File(fs[-1]) as b:
        return a["magy"][()], b["magy"][()]


b0, ref = By(0.025)
print(f"spatial error (cfl 0.025): {np.abs(ref - b0).mean():.4e}")
for c, h in ((0.4, 0.2), (0.2, 0.1), (0.1, 0.05)):
    _, bc = By(c); _, bh = By(h)
    rich = (16*bh - bc)/15
    print(f"cfl {c:g}/{h:g}: time error of B({h:g}) {np.abs(bh - ref).mean():.3e}, of Richardson {np.abs(rich - ref).mean():.3e}, "
          f"Richardson error vs exact {np.abs(rich - b0).mean():.4e}")

# Field loop GPCT-6 at 256x128, t = 2: SSPRK(10,4) at cfl 0.4 against 0.8
import glob
import h5py
import numpy as np

A0 = 1e-3
S = "/home/seanriedel/repos/hosono-2DMHD/_simulations"
runs = {"SSPRK cfl 0.4": f"{S}/SSPRK104_2026-10-25/fieldLoop2d-GPCT6-ssprk104-Nx_256-Ny_128-cfl_0.4",
        "SSPRK cfl 0.8": f"{S}/SSPRK104_2026-10-25/fieldLoop2d-GPCT6-ssprk104-Nx_256-Ny_128"}
B = {}
for name, d in runs.items():
    fs = sorted(glob.glob(f"{d}/data/*_[0-9][0-9][0-9][0-9][0-9].h5"))
    with h5py.File(fs[0]) as a, h5py.File(fs[-1]) as b:
        bx0, by0 = a["magx"][()], a["magy"][()]
        bx, by, t = b["magx"][()], b["magy"][()], float(b["time"][0])
        dv = max(np.abs(h5py.File(f)["divb"][()]).max() for f in fs)*(2/256)/A0
    B[name] = (bx, by)
    print(f"{name:12s} t={t:g}  E/E0 {(bx**2 + by**2).sum()/(bx0**2 + by0**2).sum():.5f}  "
          f"max|B|/A0 {np.hypot(bx, by).max()/A0:.4f}  L1/A0 {np.hypot(bx - bx0, by - by0).mean()/A0:.5f}  "
          f"max|divB|dx/A0 {dv:.1e}")
(b1x, b1y), (b2x, b2y) = B.values()
print(f"L1 of the difference between the two/A0: {np.hypot(b1x - b2x, b1y - b2y).mean()/A0:.2e}")

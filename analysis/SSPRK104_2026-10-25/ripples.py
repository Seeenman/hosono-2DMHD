# Field loop ripples at t = 2 for each integrator and cfl: mean |B| in the wake outside the loop (0.33 < r < 0.6)
# and the rms of |B| about its mean inside the loop (0.03 < r < 0.25), both over A0
import glob
import os
import h5py
import numpy as np

S = "/home/seanriedel/repos/hosono-2DMHD/_simulations"
A0 = 1e-3
cases = {"RK3, cfl 0.8": "GPCT_2026-10-25/fieldLoop2d-GPCT{p}-Nx_256-Ny_128",
         "SSPRK(10,4), cfl 0.8": "SSPRK104_2026-10-25/fieldLoop2d-GPCT{p}-ssprk104-Nx_256-Ny_128",
         "SSPRK(10,4), cfl 0.4": "SSPRK104_2026-10-25/fieldLoop2d-GPCT{p}-ssprk104-Nx_256-Ny_128-cfl_0.4"}
x = -1 + (np.arange(256) + 0.5)*2/256
y = -0.5 + (np.arange(128) + 0.5)/128
X, Y = np.meshgrid(x, y)
r = np.hypot(X, Y)
wake, inner = (r > 0.33) & (r < 0.6), (r > 0.03) & (r < 0.25)
print(f"{'':24s}" + "".join(f"{'GPCT-%d' % p:>26s}" for p in (4, 6, 8)))
print(f"{'':24s}" + "   wake    inner rms   L1" * 3)
ref = {}
for name, pat in cases.items():
    row = f"{name:24s}"
    for p in (4, 6, 8):
        d = os.path.join(S, pat.format(p=p))
        fs = sorted(glob.glob(f"{d}/data/*_[0-9][0-9][0-9][0-9][0-9].h5"))
        if not fs:
            row += f"{'-':>26s}"; continue
        with h5py.File(fs[0]) as a, h5py.File(fs[-1]) as b:
            b0 = np.hypot(a["magx"][()], a["magy"][()])/A0
            bm = np.hypot(b["magx"][()], b["magy"][()])/A0
            l1 = np.hypot(b["magx"][()] - a["magx"][()], b["magy"][()] - a["magy"][()]).mean()/A0
        row += f"  {bm[wake].mean():.2e}  {bm[inner].std():.2e}  {l1:.4f}"
    print(row)

# Did MOOD lower the order anywhere? Lowest 'scheme' (GP radius per cell) over the outputs of a few runs
import glob
import h5py
import numpy as np

S = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"
for run in ("CPAlfvenWave2d-GPCT8-ssprk104-half-Nx_128-Ny_64", "fieldLoop2d-GPCT6-ssprk54-Nx_256-Ny_128",
            "Orszag-Tang_vortex2d-GPCT6-ssprk54-Nx_400-Ny_400-tmax_1.0"):
    fs = sorted(glob.glob(f"{S}/{run}/data/*_[0-9][0-9][0-9][0-9][0-9].h5"))[1:]
    lo, frac = 9, 0.0
    for f in fs:
        with h5py.File(f) as h:
            s = h["scheme"][()]
        lo = min(lo, s.min()); frac = max(frac, (s < 3).mean())
    print(f"{run}: lowest radius {lo}, largest fraction of cells below radius 3 in an output {frac:.4f}")

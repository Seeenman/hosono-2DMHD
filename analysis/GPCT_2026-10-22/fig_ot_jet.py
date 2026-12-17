# Orszag-Tang density for GPCT-2/4/6/8 in the style of the literature: jet with 30 black contour lines
import glob
import os
import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

W = "/home/seanriedel/repos/hosono-2DMHD/.claude/worktrees/GPCT-impl/_simulations/GPCT_2026-10-22"


def files(run):
    return sorted(glob.glob(os.path.join(run, "data", "*_[0-9][0-9][0-9][0-9][0-9].h5")))


for tsel in (0.5, 1.0):
    data = {}
    for p in (2, 4, 6, 8):
        best = None
        for f in files(f"{W}/Orszag-Tang_vortex2d/Orszag-Tang_vortex2d-GPCT{p}-Nx_256-Ny_256"):
            with h5py.File(f, "r") as d:
                dt = abs(d["time"][0] - tsel)
                if best is None or dt < best[0]:
                    best = (dt, d["dens"][()], d["nx"][0], d["ny"][0])
        data[p] = best[1:]
    vmin = min(v[0].min() for v in data.values()); vmax = max(v[0].max() for v in data.values())
    levels = np.linspace(vmin, vmax, 30)
    fig, axes = plt.subplots(1, 4, figsize=(17, 4.6), layout="constrained")
    for ax, p in zip(axes, (2, 4, 6, 8)):
        rho, nx, ny = data[p]
        x = (np.arange(nx) + 0.5)/nx; y = (np.arange(ny) + 0.5)/ny
        m = ax.pcolormesh(x, y, rho, cmap="jet", vmin=vmin, vmax=vmax, shading="auto")
        ax.contour(x, y, rho, levels=levels, colors="k", linewidths=0.5)
        ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(f"GPCT-{p}", fontsize=12)
    fig.colorbar(m, ax=axes, shrink=0.9, label="density")
    fig.suptitle(f"Orszag–Tang vortex, 256 × 256, density at t = {tsel:g} (30 contour lines)", fontsize=13)
    fig.savefig(f"{W}/gpct_orszag_tang_density_t{tsel:g}.png", dpi=150)
print("done")

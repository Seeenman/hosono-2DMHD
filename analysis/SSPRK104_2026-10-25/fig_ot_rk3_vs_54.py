# Orszag-Tang 400^2, GPCT-6: RK3 against SSPRK(5,4) (both cfl 0.8), density and |difference| at t = 0.5 and 1
import glob
import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S = "/home/seanriedel/repos/hosono-2DMHD/_simulations"
OUT = f"{S}/SSPRK104_2026-10-25/gpct6_orszag_tang_400_rk3_vs_ssprk54"
plt.rcParams.update({"figure.facecolor": "white", "savefig.facecolor": "white", "font.size": 11, "mathtext.fontset": "cm"})


def rho(d):
    f = sorted(glob.glob(f"{d}/data/*_[0-9][0-9][0-9][0-9][0-9].h5"))[-1]
    with h5py.File(f) as h:
        return h["dens"][()], float(h["time"][0])


fig, axes = plt.subplots(2, 3, figsize=(15.5, 10.2), layout="constrained")
for row, t in enumerate((0.5, 1.0)):
    r3, _ = rho(f"{S}/GPCT_2026-10-25/Orszag-Tang_vortex2d-GPCT6-Nx_400-Ny_400-tmax_{t:.1f}")
    r4, _ = rho(f"{S}/SSPRK104_2026-10-25/Orszag-Tang_vortex2d-GPCT6-ssprk54-Nx_400-Ny_400-tmax_{t:.1f}")
    x = (np.arange(400) + 0.5)/400
    vmin, vmax = min(r3.min(), r4.min()), max(r3.max(), r4.max())
    for col, (name, r) in enumerate((("RK3", r3), ("SSPRK(5,4)", r4))):
        m = axes[row, col].pcolormesh(x, x, r, cmap="jet", vmin=vmin, vmax=vmax, shading="auto", rasterized=True)
        axes[row, col].set_title(f"{name}, t = {t:g}", fontsize=18)
    cb = fig.colorbar(m, ax=axes[row, :2], shrink=0.95); cb.set_label("density", fontsize=16)
    d = np.abs(r3 - r4)
    md = axes[row, 2].pcolormesh(x, x, d, cmap="jet", vmin=0, vmax=np.percentile(d, 99.5), shading="auto", rasterized=True)
    axes[row, 2].set_title(f"|RK3 − SSPRK(5,4)|, t = {t:g}", fontsize=18)
    cb = fig.colorbar(md, ax=axes[row, 2], shrink=0.95); cb.set_label("|density difference|", fontsize=16)
    for ax in axes[row]:
        ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
fig.suptitle("Orszag–Tang vortex, 400 × 400, GPCT-6, cfl 0.8: RK3 against SSPRK(5,4)", fontsize=21)
fig.savefig(OUT + ".png", dpi=150)
fig.savefig(OUT + ".pdf", dpi=300)
print("saved")

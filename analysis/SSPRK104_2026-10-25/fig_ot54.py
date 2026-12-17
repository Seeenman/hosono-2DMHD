# Orszag-Tang 400^2 with SSPRK(5,4): density at t = 0.5 and 1 for GPCT-4/6/8 (with and without 30 contour lines),
# and how far the old RK3 runs are from these
import glob
import os
import re
import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S = "/home/seanriedel/repos/hosono-2DMHD/_simulations"
R = f"{S}/SSPRK104_2026-10-25"
ORDERS = (4, 6, 8)
plt.rcParams.update({"figure.facecolor": "white", "savefig.facecolor": "white", "font.size": 11,
                     "axes.titlesize": 12, "mathtext.fontset": "cm"})


def files(run):
    return sorted(glob.glob(os.path.join(run, "data", "*_[0-9][0-9][0-9][0-9][0-9].h5")))


def load(f, *keys):
    with h5py.File(f, "r") as d:
        return [d[k][()] for k in keys]


def gp_ell(run):
    par = glob.glob(os.path.join(run, "*.par"))[0]
    return float(re.search(r"^GP_ell\s*=\s*([0-9.eE+-]+)", open(par).read(), re.M).group(1))


def ell_text(ell, dx):
    return f"$\\ell = {ell:g}$ ({ell/dx:g}$\\,\\Delta x$)"


def run(p, tsel, new=True):
    return (f"{R}/Orszag-Tang_vortex2d-GPCT{p}-ssprk54-Nx_400-Ny_400-tmax_{tsel:.1f}" if new
            else f"{S}/GPCT_2026-10-25/Orszag-Tang_vortex2d-GPCT{p}-Nx_400-Ny_400-tmax_{tsel:.1f}")


ot, old = {}, {}
for tsel in (0.5, 1.0):
    for p in ORDERS:
        fs = files(run(p, tsel))
        rho, t, nx = load(fs[-1], "dens", "time", "nx")
        ot[(tsel, p)] = (rho, float(t[0]), int(nx[0]))
        old[(tsel, p)] = load(files(run(p, tsel, new=False))[-1], "dens")[0]
        dmax = max(np.abs(load(f, "divb")[0]).max() for f in fs)
        print(f"t = {tsel}  GPCT-{p}: t_final {float(t[0]):.6f}  max|divB| {dmax:.1e}  "
              f"L1 |rho_RK3 - rho_SSPRK54| {np.abs(old[(tsel, p)] - rho).mean():.3e}")
    print(f"t = {tsel}  for scale, L1 |rho_GPCT4 - rho_GPCT8| (SSPRK54) {np.abs(ot[(tsel, 4)][0] - ot[(tsel, 8)][0]).mean():.3e}")

ELL = gp_ell(run(4, 1.0))
for contours in (True, False):
    fig, axes = plt.subplots(2, 3, figsize=(15.5, 10.2), layout="constrained")
    for row, tsel in enumerate((0.5, 1.0)):
        vmin = min(ot[(tsel, p)][0].min() for p in ORDERS); vmax = max(ot[(tsel, p)][0].max() for p in ORDERS)
        levels = np.linspace(vmin, vmax, 30)
        for col, p in enumerate(ORDERS):
            rho, t, nx = ot[(tsel, p)]
            x = (np.arange(nx) + 0.5)/nx
            ax = axes[row, col]
            m = ax.pcolormesh(x, x, rho, cmap="jet", vmin=vmin, vmax=vmax, shading="auto", rasterized=True)
            if contours:
                ax.contour(x, x, rho, levels=levels, colors="k", linewidths=0.45)
            ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
            ax.set_title(f"GPCT-{p}, t = {t:g}", fontsize=18)
        cb = fig.colorbar(m, ax=axes[row, :], shrink=0.95)
        cb.set_label("density", fontsize=17); cb.ax.tick_params(labelsize=14)
    extra = " (30 contour lines)" if contours else ""
    fig.suptitle(f"Orszag–Tang vortex, 400 × 400, {ell_text(ELL, 1/400)}, SSPRK(5,4), density{extra}", fontsize=21)
    out = f"{R}/gpct468_orszag_tang_400_ssprk54{'_contours' if contours else ''}"
    fig.savefig(out + ".png", dpi=150)
    fig.savefig(out + ".pdf", dpi=300)
print("done")

# GPCT-4/6/8 comparison figures: field loop 256x128, Orszag-Tang 400^2 at t = 0.5 and 1, CP Alfven convergence
import glob
import os
import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = "/home/seanriedel/repos/hosono-2DMHD/_simulations/GPCT_2026-10-25"
ORDERS = (4, 6, 8)
COL = {4: "#eb6834", 6: "#1baf7a", 8: "#e87ba4"}
MK = {4: "s", 6: "D", 8: "^"}
SURF, INK, INK2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
plt.rcParams.update({"figure.facecolor": "white", "savefig.facecolor": "white", "font.size": 11,
                     "axes.titlesize": 12, "mathtext.fontset": "cm", "legend.frameon": False})


def files(run):
    return sorted(glob.glob(os.path.join(run, "data", "*_[0-9][0-9][0-9][0-9][0-9].h5")))


def load(f, *keys):
    with h5py.File(f, "r") as d:
        return [d[k][()] for k in keys]


def gp_ell(run):
    # GP_ell from the run's parameter file
    import re
    par = glob.glob(os.path.join(run, "*.par"))[0]
    return float(re.search(r"^GP_ell\s*=\s*([0-9.eE+-]+)", open(par).read(), re.M).group(1))


def ell_text(ell, dx):
    return f"$\\ell = {ell:g}$ ({ell/dx:g}$\\,\\Delta x$)"


def style_lines(ax):
    ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


# ---------------------------------------------------------------- 1. field loop
A0 = 1e-3
fl = {p: files(f"{R}/fieldLoop2d-GPCT{p}-Nx_256-Ny_128") for p in ORDERS}
fig, axes = plt.subplots(2, 2, figsize=(13.5, 7.6), layout="constrained")
panels = [("initial condition", fl[4][0])] + [(f"GPCT-{p}", fl[p][-1]) for p in ORDERS]
for ax, (name, f) in zip(axes.flat, panels):
    bx, by, t = load(f, "magx", "magy", "time")
    m = ax.imshow(np.hypot(bx, by)/A0, origin="lower", extent=[-1, 1, -0.5, 0.5], cmap="jet", vmin=0, vmax=1.25,
                  interpolation="nearest")
    ax.set_title(name if name.startswith("initial") else f"{name}, t = {float(t[0]):g}", fontsize=17)
    ax.set_xticks([-1, -0.5, 0, 0.5, 1]); ax.set_yticks([-0.5, 0, 0.5])
    ax.tick_params(labelsize=13)
cb = fig.colorbar(m, ax=axes, shrink=0.9, aspect=25)
cb.set_label("$|B|/A_0$", fontsize=17); cb.ax.tick_params(labelsize=13)
ELL_FL = gp_ell(f"{R}/fieldLoop2d-GPCT4-Nx_256-Ny_128")
fig.suptitle(f"Field loop advection, 256 × 128, {ell_text(ELL_FL, 2/256)}, after two crossings of the domain", fontsize=20)
fig.savefig(f"{R}/gpct468_fieldloop_256x128.png", dpi=150)
fig.savefig(f"{R}/gpct468_fieldloop_256x128.pdf", dpi=300)

fig, ax = plt.subplots(figsize=(7.5, 4.6), layout="constrained")
rows = []
for p in ORDERS:
    E, ts = [], []
    for f in fl[p]:
        bx, by, t = load(f, "magx", "magy", "time")
        E.append((bx**2 + by**2).sum()); ts.append(float(t[0]))
    E = np.array(E)/E[0]
    ax.plot(ts, E, color=COL[p], marker=MK[p], ms=5, lw=2, label=f"GPCT-{p}")
    bx0, by0 = load(fl[p][0], "magx", "magy"); bx1, by1, d1 = load(fl[p][-1], "magx", "magy", "divb")
    dmax = max(np.abs(load(f, "divb")[0]).max() for f in fl[p])*(2/256)/A0
    rows.append((p, E[-1], np.hypot(bx1, by1).max()/A0, np.hypot(bx1 - bx0, by1 - by0).mean()/A0, dmax))
ax.set_xlabel("t"); ax.set_ylabel("$E_B(t)/E_B(0)$")
ax.set_title(f"Field loop, 256 × 128, {ell_text(ELL_FL, 2/256)}: magnetic energy")
style_lines(ax); ax.legend(loc="lower left")
fig.savefig(f"{R}/gpct468_fieldloop_energy.png", dpi=150)
fig.savefig(f"{R}/gpct468_fieldloop_energy.pdf")
print("field loop at t = 2: order, E_B/E_B0, max|B|/A0, L1/A0, max|divB| dx/A0")
for r in rows:
    print("  GPCT-%d  %.4f  %.3f  %.4f  %.1e" % r)

# ---------------------------------------------------------------- 2. Orszag-Tang
ot = {}
for tsel in (0.5, 1.0):
    for p in ORDERS:
        fs = files(f"{R}/Orszag-Tang_vortex2d-GPCT{p}-Nx_400-Ny_400-tmax_{tsel:.1f}")
        rho, t, nx = load(fs[-1], "dens", "time", "nx")
        ot[(tsel, p)] = (rho, float(t[0]), int(nx[0]))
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
    ELL_OT = gp_ell(f"{R}/Orszag-Tang_vortex2d-GPCT4-Nx_400-Ny_400-tmax_1.0")
    fig.suptitle(f"Orszag–Tang vortex, 400 × 400, {ell_text(ELL_OT, 1/400)}, density{extra}", fontsize=21)
    fig.savefig(f"{R}/gpct468_orszag_tang_400{'_contours' if contours else ''}.png", dpi=150)
    fig.savefig(f"{R}/gpct468_orszag_tang_400{'_contours' if contours else ''}.pdf", dpi=300)

print("done")

# Field loop 256x128 with SSPRK(5,4): |B| maps (2x2) and magnetic energy, with the RK3 runs dashed for comparison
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
COL = {4: "#eb6834", 6: "#1baf7a", 8: "#e87ba4"}
MK = {4: "s", 6: "D", 8: "^"}
GRID = "#e1e0d9"
A0 = 1e-3
plt.rcParams.update({"figure.facecolor": "white", "savefig.facecolor": "white", "font.size": 11,
                     "axes.titlesize": 12, "mathtext.fontset": "cm", "legend.frameon": False})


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


new = {p: files(f"{R}/fieldLoop2d-GPCT{p}-ssprk54-Nx_256-Ny_128") for p in ORDERS}
old = {p: files(f"{S}/GPCT_2026-10-25/fieldLoop2d-GPCT{p}-Nx_256-Ny_128") for p in ORDERS}
ELL = gp_ell(f"{R}/fieldLoop2d-GPCT6-ssprk54-Nx_256-Ny_128")

fig, axes = plt.subplots(2, 2, figsize=(13.5, 7.6), layout="constrained")
panels = [("initial condition", new[4][0])] + [(f"GPCT-{p}", new[p][-1]) for p in ORDERS]
for ax, (name, f) in zip(axes.flat, panels):
    bx, by, t = load(f, "magx", "magy", "time")
    m = ax.imshow(np.hypot(bx, by)/A0, origin="lower", extent=[-1, 1, -0.5, 0.5], cmap="jet", vmin=0, vmax=1.25,
                  interpolation="nearest")
    ax.set_title(name if name.startswith("initial") else f"{name}, t = {float(t[0]):g}", fontsize=17)
    ax.set_xticks([-1, -0.5, 0, 0.5, 1]); ax.set_yticks([-0.5, 0, 0.5])
    ax.tick_params(labelsize=13)
cb = fig.colorbar(m, ax=axes, shrink=0.9, aspect=25)
cb.set_label("$|B|/A_0$", fontsize=17); cb.ax.tick_params(labelsize=13)
fig.suptitle(f"Field loop advection, 256 × 128, {ell_text(ELL, 2/256)}, SSPRK(5,4), after two crossings of the domain",
             fontsize=19)
fig.savefig(f"{R}/gpct468_fieldloop_256x128_ssprk54.png", dpi=150)
fig.savefig(f"{R}/gpct468_fieldloop_256x128_ssprk54.pdf", dpi=300)


def energy(fs):
    E, ts = [], []
    for f in fs:
        bx, by, t = load(f, "magx", "magy", "time")
        E.append((bx**2 + by**2).sum()); ts.append(float(t[0]))
    return np.array(ts), np.array(E)/E[0]


fig, ax = plt.subplots(figsize=(8.2, 5.0), layout="constrained")
print("field loop at t = 2: integrator, order, E_B/E_B0, max|B|/A0, L1/A0, max|divB| dx/A0")
for p in ORDERS:
    for label, fs, ls, mk in (("SSPRK(5,4)", new[p], "-", MK[p]), ("RK3", old[p], "--", None)):
        ts, E = energy(fs)
        ax.plot(ts, E, color=COL[p], ls=ls, marker=mk, ms=5, lw=2 if ls == "-" else 1.4,
                label=f"GPCT-{p}, {label}")
        bx0, by0 = load(fs[0], "magx", "magy"); bx1, by1 = load(fs[-1], "magx", "magy")
        dmax = max(np.abs(load(f, "divb")[0]).max() for f in fs)*(2/256)/A0
        print(f"  {label:12s} GPCT-{p}  {E[-1]:.4f}  {np.hypot(bx1, by1).max()/A0:.3f}  "
              f"{np.hypot(bx1 - bx0, by1 - by0).mean()/A0:.4f}  {dmax:.1e}")
ax.set_xlabel("t", fontsize=13); ax.set_ylabel("$E_B(t)/E_B(0)$", fontsize=13)
ax.set_title(f"Field loop, 256 × 128, {ell_text(ELL, 2/256)}, cfl 0.8: magnetic energy\n"
             "solid: SSPRK(5,4), dashed: RK3", fontsize=13)
ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.legend(loc="lower left", ncol=2, fontsize=10)
fig.savefig(f"{R}/gpct468_fieldloop_energy_ssprk54.png", dpi=150)
fig.savefig(f"{R}/gpct468_fieldloop_energy_ssprk54.pdf")

# SSPRK(5,4) against SSPRK(10,4), both cfl 0.8: both should be converged in time, so they should agree closely
for p in ORDERS:
    f104 = files(f"{R}/fieldLoop2d-GPCT{p}-ssprk104-Nx_256-Ny_128")[-1]
    a = load(new[p][-1], "magx", "magy"); b = load(f104, "magx", "magy")
    print(f"GPCT-{p}: L1 |B_SSPRK54 - B_SSPRK104|/A0 = {np.hypot(a[0] - b[0], a[1] - b[1]).mean()/A0:.2e}")
print("done")

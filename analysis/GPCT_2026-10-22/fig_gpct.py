# Figures for the GPCT test runs
import glob
import os
import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

W = "/home/seanriedel/repos/hosono-2DMHD/.claude/worktrees/GPCT-impl/_simulations/GPCT_2026-10-22"
BLUE, ORANGE, GREEN, AMBER, PINK = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"
SURF, INK, INK2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
SEQ = LinearSegmentedColormap.from_list("seq_blue", ["#f4f8fd", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5",
                                                      "#256abf", "#184f95", "#0d366b"])
COL = {2: BLUE, 4: ORANGE, 6: GREEN, 8: PINK}
MK = {2: "o", 4: "s", 6: "D", 8: "^"}
plt.rcParams.update({"figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "text.color": INK, "axes.labelcolor": INK2, "axes.titlecolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.edgecolor": AXIS, "font.size": 10, "axes.titlesize": 11,
    "lines.linewidth": 2.0, "legend.frameon": False, "mathtext.fontset": "cm"})


def files(run):
    return sorted(glob.glob(os.path.join(run, "data", "*_[0-9][0-9][0-9][0-9][0-9].h5")))


def load(f, *keys):
    with h5py.File(f, "r") as d:
        return [d[k][()] for k in keys]


# 1. Alfven convergence and divergence
fig, axes = plt.subplots(1, 3, figsize=(17, 5.0), layout="constrained")
Ns = np.array([32, 64, 128, 256])
for p in (2, 4, 6, 8):
    er, eb, dd, n = [], [], [], []
    for nx in Ns:
        fs = files(f"{W}/CPAlfvenWave2d/CPAlfvenWave2d-GPCT{p}-R3-Nx_{nx}-Ny_{nx//2}")
        if len(fs) < 2:
            continue
        r0, b0, d0 = load(fs[0], "dens", "magy", "divb"); r1, b1, d1, t = load(fs[-1], "dens", "magy", "divb", "time")
        if abs(float(t[0]) - 1) > 1e-9:
            continue
        er.append(np.abs(r1 - r0).mean()); eb.append(np.abs(b1 - b0).mean()); dd.append(np.abs(d1 - d0).max()); n.append(nx)
    kw = dict(color=COL[p], marker=MK[p], ms=8, mec=SURF, mew=1.5, label=f"GPCT-{p}")
    axes[0].loglog(n, er, **kw); axes[1].loglog(n, eb, **kw); axes[2].semilogy(n, dd, **kw)
for slope, y0, lab in ((2, 1e-2, "slope 2"), (4, 6e-5, "slope 4"), (6, 6e-6, "slope 6"), (8, 2e-7, "slope 8")):
    axes[0].loglog(Ns, y0*(Ns/32.0)**-slope, color=MUTED, lw=1, ls="--")
    axes[0].text(270, y0*(256/32.0)**-slope, lab, color=INK2, fontsize=9, va="center")
for slope, y0, lab in ((2, 3e-3, "slope 2"), (4, 1.2e-4, "slope 4"), (6, 1.5e-6, "slope 6")):
    axes[1].loglog(Ns, y0*(Ns/32.0)**-slope, color=MUTED, lw=1, ls="--")
    axes[1].text(270, y0*(256/32.0)**-slope, lab, color=INK2, fontsize=9, va="center")
axes[0].set_title("L1 error of $\\rho$ (spatial error only)\nGPCT-8 hits round off at 256")
axes[0].set_ylabel("L1 error of $\\rho$")
axes[1].set_title("L1 error of $B_y$: GPCT-6 and 8 coincide because\nRK3's time error, $O(dt^3) = O(dx^6)$, dominates")
axes[1].set_ylabel("L1 error of $B_y$")
axes[2].set_title("Change of the preserved divergence since t = 0, max over\nall outputs: round off, since |B|/dx is about 100 at 256")
axes[2].set_ylabel("max $|D(t) - D(0)|$")
for ax in axes:
    ax.set_xticks(Ns, [str(v) for v in Ns]); ax.minorticks_off()
    ax.set_xlabel("$N_x$ ($N_y = N_x/2$)")
    ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
for ax in axes[:2]:
    ax.set_xlim(28, 380)
    ax.legend(loc="lower left", fontsize=9.5)
axes[2].set_ylim(1e-17, 1e-11)
axes[2].legend(loc="upper left", fontsize=9.5, ncol=2)
fig.suptitle("CP Alfv\u00e9n wave after one period: 7th-order reconstruction, $\\ell = 0.42$ fixed, $dt \\propto dx^2$", fontsize=12)
fig.savefig(f"{W}/gpct_alfven_convergence.png", dpi=150)

# 2. field loop |B| at t = 2, 256 x 128
fig, axes = plt.subplots(1, 5, figsize=(17, 3.6), layout="constrained")
runs = [(0, None)] + [(p, f"{W}/fieldLoop2d/fieldLoop2d-GPCT{p}-Nx_256-Ny_128") for p in (2, 4, 6, 8)]
for ax, (p, run) in zip(axes, runs):
    fs = files(run if run else f"{W}/fieldLoop2d/fieldLoop2d-GPCT4-Nx_256-Ny_128")
    bx, by, t = load(fs[0] if p == 0 else fs[-1], "magx", "magy", "time")
    m = ax.imshow(np.hypot(bx, by)/1e-3, origin="lower", extent=[-1, 1, -0.5, 0.5], cmap=SEQ, vmin=0, vmax=1.2)
    ax.set_xlim(-0.45, 0.45); ax.set_ylim(-0.4, 0.4)
    ax.set_title("initial condition" if p == 0 else f"GPCT-{p}, t = {float(t[0]):.0f}")
    ax.set_xticks([]); ax.set_yticks([])
fig.colorbar(m, ax=axes, shrink=0.9, label="$|B|/A_0$")
fig.suptitle("Field loop, 256 × 128, after two crossings of the domain", fontsize=12)
fig.savefig(f"{W}/gpct_fieldloop_maps.png", dpi=150)

# 3. Orszag-Tang density at t = 1, 256^2
fig, axes = plt.subplots(1, 4, figsize=(16, 4.4), layout="constrained")
ot = {p: files(f"{W}/Orszag-Tang_vortex2d/Orszag-Tang_vortex2d-GPCT{p}-Nx_256-Ny_256") for p in (2, 4, 6, 8)}
lims = [load(fs[-1], "dens")[0] for fs in ot.values() if fs]
vmin, vmax = min(r.min() for r in lims), max(r.max() for r in lims)
for ax, p in zip(axes, (2, 4, 6, 8)):
    fs = ot[p]
    if not fs:
        continue
    rho, t = load(fs[-1], "dens", "time")
    m = ax.imshow(rho, origin="lower", extent=[0, 1, 0, 1], cmap=SEQ, vmin=vmin, vmax=vmax)
    ax.set_title(f"GPCT-{p}, t = {float(t[0]):.2f}")
    ax.set_xticks([]); ax.set_yticks([])
fig.colorbar(m, ax=axes, shrink=0.9, label="density")
fig.suptitle("Orszag–Tang vortex, 256 × 256", fontsize=12)
fig.savefig(f"{W}/gpct_orszag_tang_density.png", dpi=150)
print("done")

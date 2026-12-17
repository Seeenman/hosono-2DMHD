# Poster versions of the GPCT figures: made at their printed width (7 in) with 18 pt text, 20 pt titles and
# 16 pt ticks, so LaTeX doesn't rescale them. Overwrites the PDFs and PNGs of the same names.
# usage: python3 fig_poster.py [conv] [ot] [flmap] [flE]   (no argument = all)
import glob
import os
import re
import sys
import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import LogLocator, MaxNLocator
sys.path.insert(0, "/home/seanriedel/.claude/jobs/741766b7/tmp")
from rich_conv import errors

S = "/home/seanriedel/repos/hosono-2DMHD/_simulations"
R = f"{S}/SSPRK104_2026-10-25"
ORDERS = (4, 6, 8)
COL = {4: "#eb6834", 6: "#1baf7a", 8: "#e87ba4"}
MK = {4: "s", 6: "D", 8: "^"}
INK2, GRID = "#52514e", "#e1e0d9"
W = 7.0                 # printed width in inches
TITLE, SUB, TICK = 20, 16, 16
TITLE_H = 0.8           # height of the title strip in inches
plt.rcParams.update({"figure.facecolor": "white", "savefig.facecolor": "white", "font.size": 18,
                     "axes.titlesize": 18, "axes.labelsize": 18, "xtick.labelsize": TICK, "ytick.labelsize": TICK,
                     "legend.fontsize": 16, "mathtext.fontset": "cm", "legend.frameon": False})
only = sys.argv[1:]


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


def figure(h, main, sub):
    # a W x h figure with a title strip on top; returns (figure, subfigure for the plots)
    fig = plt.figure(figsize=(W, h), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.03, h_pad=0.03, wspace=0.02, hspace=0.02)
    top, body = fig.subfigures(2, 1, height_ratios=[TITLE_H, h - TITLE_H])
    top.text(0.5, 0.95, main, ha="center", va="top", fontsize=TITLE)
    top.text(0.5, 0.06, sub, ha="center", va="bottom", fontsize=SUB, color=INK2)
    return fig, body


def save(fig, name):
    fig.savefig(f"{R}/{name}.png", dpi=200)
    fig.savefig(f"{R}/{name}.pdf", dpi=300)
    plt.close(fig)
    print("saved", name)


def lines_style(ax):
    ax.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


# ---------------------------------------------------------------- CP Alfven spatial convergence (B_y)
if not only or "conv" in only:
    NOISE = 0.1
    fig, body = figure(6.6, "CP Alfvén wave: spatial error",
                       "7th-order recon., $\\ell = 0.42$, SSPRK(5,4) + Richardson")
    ax = body.subplots()
    allN = set()
    for p in ORDERS:
        e = errors(p, "ssprk54")
        ns = np.array(sorted(e)); allN |= set(ns)
        r = np.array([e[n]["magy"][0] for n in ns])
        ok = np.array([e[n]["magy"][3] < NOISE for n in ns])
        rate = -np.polyfit(np.log(ns[ok][-3:]), np.log(r[ok][-3:]), 1)[0]
        ax.loglog(ns[ok], r[ok], color=COL[p], marker=MK[p], ms=10, mec="white", mew=1.4, lw=2.6,
                  label=f"GPCT-{p}: rate {rate:.2f}")
        if (~ok).any():
            first = np.argmax(~ok)
            ax.loglog(ns[first - 1:], r[first - 1:], color=COL[p], lw=1.6, ls=":")
            ax.loglog(ns[~ok], r[~ok], ls="none", marker=MK[p], ms=10, mfc="white", mec=COL[p], mew=2)
    allN = sorted(allN)
    ax.set_xticks(allN, [str(n) for n in allN]); ax.minorticks_off()
    ax.set_xlim(allN[0]*0.9, allN[-1]*1.12)
    ax.set_xlabel("$N_x$  ($N_y = N_x/2$)"); ax.set_ylabel("L1 error of $B_y$")
    ax.yaxis.set_major_locator(LogLocator(numticks=6))
    lines_style(ax)
    h, l = ax.get_legend_handles_labels()
    h.append(Line2D([], [], ls="none", marker="o", ms=10, mfc="white", mec=INK2, mew=2)); l.append("round-off floor")
    ax.legend(h, l, loc="lower left", handletextpad=0.4, borderaxespad=0.2)
    save(fig, "gpct468_alfven_spatial_convergence")

# ---------------------------------------------------------------- Orszag-Tang 400^2, SSPRK(5,4)
if not only or "ot" in only:
    ot = {}
    for t in (0.5, 1.0):
        for p in ORDERS:
            rho, nx = load(files(f"{R}/Orszag-Tang_vortex2d-GPCT{p}-ssprk54-Nx_400-Ny_400-tmax_{t:.1f}")[-1], "dens", "nx")
            ot[(t, p)] = (rho, int(nx[0]))
    ELL = gp_ell(f"{R}/Orszag-Tang_vortex2d-GPCT4-ssprk54-Nx_400-Ny_400-tmax_1.0")
    for contours in (False, True):
        fig, body = figure(5.25, "Orszag–Tang vortex, density",
                           f"400 × 400, {ell_text(ELL, 1/400)}, SSPRK(5,4)" + (", 30 contours" if contours else ""))
        axes = body.subplots(2, 3)
        for row, t in enumerate((0.5, 1.0)):
            vmin = min(ot[(t, p)][0].min() for p in ORDERS); vmax = max(ot[(t, p)][0].max() for p in ORDERS)
            for col, p in enumerate(ORDERS):
                rho, nx = ot[(t, p)]
                x = (np.arange(nx) + 0.5)/nx
                ax = axes[row, col]
                m = ax.pcolormesh(x, x, rho, cmap="jet", vmin=vmin, vmax=vmax, shading="auto", rasterized=True)
                if contours:
                    ax.contour(x, x, rho, levels=np.linspace(vmin, vmax, 30), colors="k", linewidths=0.3)
                ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
                if row == 0:
                    ax.set_title(f"GPCT-{p}", fontsize=18, pad=4)
            axes[row, 0].set_ylabel(f"t = {t:g}", fontsize=18)
            cb = body.colorbar(m, ax=axes[row, :], shrink=0.98, aspect=10, pad=0.02)
            cb.locator = MaxNLocator(4); cb.update_ticks(); cb.ax.tick_params(labelsize=TICK)
            cb.set_label("density", fontsize=16)
        save(fig, "gpct468_orszag_tang_400_ssprk54" + ("_contours" if contours else ""))

# ---------------------------------------------------------------- field loop maps, SSPRK(5,4)
A0 = 1e-3
new = {p: files(f"{R}/fieldLoop2d-GPCT{p}-ssprk54-Nx_256-Ny_128") for p in ORDERS}
old = {p: files(f"{S}/GPCT_2026-10-25/fieldLoop2d-GPCT{p}-Nx_256-Ny_128") for p in ORDERS}
ELL_FL = gp_ell(f"{R}/fieldLoop2d-GPCT6-ssprk54-Nx_256-Ny_128")
if not only or "flmap" in only:
    fig, body = figure(4.45, "Field loop, $|B|$ at t = 2", f"256 × 128, {ell_text(ELL_FL, 2/256)}, SSPRK(5,4)")
    axes = body.subplots(2, 2)
    panels = [("initial", new[4][0])] + [(f"GPCT-{p}", new[p][-1]) for p in ORDERS]
    for ax, (name, f) in zip(axes.flat, panels):
        bx, by = load(f, "magx", "magy")
        m = ax.imshow(np.hypot(bx, by)/A0, origin="lower", extent=[-1, 1, -0.5, 0.5], cmap="jet", vmin=0, vmax=1.25,
                      interpolation="nearest")
        ax.set_title(name, fontsize=18, pad=4)
        ax.set_xticks([-0.5, 0, 0.5]); ax.set_yticks([-0.5, 0.5])
    for ax in axes[0]:
        ax.set_xticklabels([])
    for ax in axes[:, 1]:
        ax.set_yticklabels([])
    cb = body.colorbar(m, ax=axes, shrink=0.9, aspect=16, pad=0.02, ticks=[0, 0.5, 1.0])
    cb.set_label("$|B|/A_0$", fontsize=18); cb.ax.tick_params(labelsize=TICK)
    save(fig, "gpct468_fieldloop_256x128_ssprk54")

# ---------------------------------------------------------------- field loop magnetic energy
if not only or "flE" in only:
    def energy(fs):
        E, ts = [], []
        for f in fs:
            bx, by, t = load(f, "magx", "magy", "time")
            E.append((bx**2 + by**2).sum()); ts.append(float(t[0]))
        return np.array(ts), np.array(E)/E[0]

    fig, body = figure(5.6, "Field loop, magnetic energy", f"256 × 128, {ell_text(ELL_FL, 2/256)}, SSPRK(5,4)")
    ax = body.subplots()
    for p in ORDERS:
        ts, E = energy(new[p]); ax.plot(ts, E, color=COL[p], marker=MK[p], ms=7, lw=2.6, label=f"GPCT-{p}")
    ax.set_xlabel("t"); ax.set_ylabel("$E_B(t)/E_B(0)$")
    ax.yaxis.set_major_locator(MaxNLocator(5))
    lines_style(ax)
    ax.legend(loc="upper right", handlelength=1.6)
    save(fig, "gpct468_fieldloop_energy_ssprk54")

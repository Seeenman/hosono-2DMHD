# Figures: spatial convergence of GPCT-4/6/8 on the CP Alfven wave (SSPRK(10,4) + Richardson in time).
# Points whose error is mostly grid-scale noise (round off) are drawn hollow and left out of the rates.
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, "/home/seanriedel/.claude/jobs/741766b7/tmp")
from rich_conv import errors, ORDERS

OUT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25/gpct468_alfven_spatial_convergence"
COL = {4: "#eb6834", 6: "#1baf7a", 8: "#e87ba4"}
MK = {4: "s", 6: "D", 8: "^"}
INK2, GRID = "#52514e", "#e1e0d9"
NOISE = 0.1   # high-k power fraction above which a point counts as round off
LABEL = {"magy": "$B_y$", "vely": "$v_y$", "magz": "$B_z$", "dens": "$\\rho$"}
plt.rcParams.update({"figure.facecolor": "white", "savefig.facecolor": "white", "font.size": 12,
                     "axes.titlesize": 14, "mathtext.fontset": "cm", "legend.frameon": False})
E = {p: errors(p) for p in ORDERS}


def fit_rate(ns, r):
    # least-squares slope over the finest three resolved points
    x, y = np.log(ns[-3:]), np.log(r[-3:])
    return -np.polyfit(x, y, 1)[0]


def panel(ax, var, legend_fs=11):
    allN = set()
    for p in ORDERS:
        e = E[p]
        ns = np.array(sorted(e)); allN |= set(ns)
        r = np.array([e[n][var][0] for n in ns])
        ok = np.array([e[n][var][3] < NOISE for n in ns])
        rate = fit_rate(ns[ok], r[ok])
        ax.loglog(ns[ok], r[ok], color=COL[p], marker=MK[p], ms=8, mec="white", mew=1.3, lw=2.2,
                  label=f"GPCT-{p}: rate {rate:.2f}")
        if (~ok).any():
            first = np.argmax(~ok)
            ax.loglog(ns[first - 1:], r[first - 1:], color=COL[p], lw=1.2, ls=":")
            ax.loglog(ns[~ok], r[~ok], ls="none", marker=MK[p], ms=8, mfc="white", mec=COL[p], mew=1.6)
    allN = sorted(allN)
    ax.set_xticks(allN, [str(n) for n in allN]); ax.minorticks_off()
    ax.set_xlim(allN[0]*0.9, allN[-1]*1.12)
    ax.set_xlabel("$N_x$ ($N_y = N_x/2$)", fontsize=13)
    ax.set_ylabel(f"L1 error of {LABEL[var]} after one period", fontsize=13)
    ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(loc="lower left", fontsize=legend_fs)


SUB = ("rate = least-squares slope over the finest three resolved points; "
       "hollow markers: over 10% of the error is grid-scale round-off noise")
fig, ax = plt.subplots(figsize=(8.6, 6.4), layout="constrained")
panel(ax, "magy")
ax.set_title("Circularly polarized Alfvén wave, spatial error of $B_y$\n"
             "7th-order reconstruction, $\\ell = 0.42$ fixed, SSPRK(10,4) + Richardson in time")
fig.text(0.5, -0.01, SUB, ha="center", va="top", fontsize=10, color=INK2)
fig.savefig(OUT + ".png", dpi=150, bbox_inches="tight")
fig.savefig(OUT + ".pdf", bbox_inches="tight")

fig, axes = plt.subplots(2, 2, figsize=(14, 11), layout="constrained")
for ax, var in zip(axes.flat, ("magy", "vely", "magz", "dens")):
    panel(ax, var)
    ax.set_title(LABEL[var], fontsize=16)
fig.suptitle("Circularly polarized Alfvén wave, spatial error: 7th-order reconstruction, $\\ell = 0.42$ fixed, "
             "SSPRK(10,4) + Richardson in time", fontsize=16)
fig.text(0.5, -0.005, SUB, ha="center", va="top", fontsize=11, color=INK2)
fig.savefig(OUT + "_all.png", dpi=150, bbox_inches="tight")
fig.savefig(OUT + "_all.pdf", bbox_inches="tight")
print("saved", OUT)

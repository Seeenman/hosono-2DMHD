import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained"
BLUE, ORANGE, GREEN, AMBER, PINK = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"
SURF, INK, INK2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
plt.rcParams.update({"figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "text.color": INK, "axes.labelcolor": INK2, "axes.titlecolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.edgecolor": AXIS, "font.size": 10, "axes.titlesize": 11,
    "lines.linewidth": 2.0, "legend.frameon": False, "mathtext.fontset": "cm"})

fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.6), layout="constrained", gridspec_kw={"width_ratios": [1.1, 1, 1]})
ax = axes[0]
for x in range(-3, 4):
    ax.plot([x, x], [-2.7, 2.7], color=GRID, lw=0.9, zorder=0)
for y in range(-3, 4):
    ax.plot([-2.7, 2.7], [y, y], color=GRID, lw=0.9, zorder=0)
own, side = [-1, 43, 43, -1], [1, -7, -7, 1]
for mm in (-1, 0, 1):
    wts = own if mm == 0 else side
    for k, r in enumerate((-2, -1, 0, 1)):
        lw = 1.2 + 5*abs(wts[k])/43
        ax.plot([mm, mm], [r + 0.08, r + 0.92], color=BLUE, lw=lw, solid_capstyle="butt")
        ax.text(mm + 0.08, r + 0.5, f"{wts[k]}", color=BLUE, fontsize=8.5, fontweight="bold", va="center", ha="left")
        ax.plot([r + 0.08, r + 0.92], [mm, mm], color=ORANGE, lw=lw, solid_capstyle="butt")
        ax.text(r + 0.5, mm - 0.09, f"{wts[k]}", color=ORANGE, fontsize=8.5, fontweight="bold", va="top", ha="center")
ax.plot([0], [0], "*", color=INK, ms=16, mec=SURF, zorder=6)
ax.set_xlim(-2.7, 2.7); ax.set_ylim(-2.7, 2.7); ax.set_aspect("equal")
ax.set_xticks([]); ax.set_yticks([])
for s in ax.spines.values():
    s.set_visible(False)
ax.set_title("Step 1 as a 2D GP fit: 24 Riemann fluxes → corner value\n"
             "weights × 1/120 (flat limit); blue x faces, orange y faces")

ax = axes[1]
Ns = np.array([16, 32, 64, 128])
for e, name, c, mk in [([4.3e-03, 2.6e-04, 1.6e-05, 1.0e-06], "8-face cross + 4-point step 2 (now)", BLUE, "o"),
                       ([3.9e-05, 6.0e-07, 9.4e-09, 1.5e-10], "24 faces + 6-point step 2", GREEN, "s"),
                       ([1.7e-05, 6.4e-08, 2.5e-10, 9.5e-13], "40 faces + 8-point step 2", ORANGE, "D")]:
    ax.loglog(Ns, e, color=c, marker=mk, ms=8, mec=SURF, mew=1.5, label=name)
for p, y0, lab in [(4, 2.0e-3, "slope 4"), (6, 1.2e-5, "slope 6"), (8, 4e-6, "slope 8")]:
    ax.loglog(Ns, y0*(Ns/16.0)**-p, color=MUTED, lw=1, ls="--")
    ax.text(136, y0*(128/16.0)**-p, lab, color=INK2, fontsize=9, va="center")
ax.set_title("Both steps on exact face averages of a smooth $E_z$\n(GP weights, $\\ell$ fixed)")
ax.set_ylabel("max error of the new face averages")
ax.legend(loc="lower left", fontsize=9)
ax.set_xlim(13, 200)

ax = axes[2]
for e, name, c, mk in [([8.27e-01, 7.18e-02, 4.60e-03, 2.89e-04], "CT4 (now)", BLUE, "o"),
                       ([2.43e-01, 3.83e-03, 5.12e-05, 7.36e-07], "CT6: 24-face fit + 6-point step 2", GREEN, "s")]:
    ax.loglog(Ns, e, color=c, marker=mk, ms=8, mec=SURF, mew=1.5, label=name)
ax.loglog(Ns[1:], 4.6e-3*(Ns[1:]/64.0)**-4*1.6, color=MUTED, lw=1, ls="--")
ax.loglog(Ns[1:], 5.12e-5*(Ns[1:]/64.0)**-6*0.6, color=MUTED, lw=1, ls="--")
ax.text(70, 4.6e-3*(70/64)**-4*2.6, "slope 4", color=INK2, fontsize=9)
ax.text(70, 5.12e-5*(70/64)**-6*0.25, "slope 6", color=INK2, fontsize=9)
ax.set_title("Whole linear model: 7th-order reconstruction, HLL,\nsmooth field, two crossings, $dt \\propto dx^2$")
ax.set_ylabel("mean error of $B$")
ax.legend(loc="lower left", fontsize=9)
for ax in axes[1:]:
    ax.set_xticks(Ns, [str(n) for n in Ns]); ax.minorticks_off()
    ax.set_xlabel("cells per side, $N$")
    ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
fig.savefig(f"{OUT}/fluxCT6_gp_corner_fit.png", dpi=150)
print("done")

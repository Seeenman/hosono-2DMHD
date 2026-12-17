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

d = np.load("/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts/spectral.npz")
th = d["th"]; ppw = 2*np.pi/th
fig, axes = plt.subplots(1, 2, figsize=(12, 4.9), layout="constrained")
ax = axes[0]
for key, name, c in [("polynomial", "polynomial", BLUE), ("GP_ellodx_=_12", "GP, $\\ell/\\Delta = 12$", PINK),
                     ("GP_ellodx_=_6", "GP, $\\ell/\\Delta = 6$ (default)", ORANGE), ("GP_ellodx_=_3", "GP, $\\ell/\\Delta = 3$", AMBER)]:
    ax.loglog(ppw, np.abs(d[key][0]), color=c, label=name)
ax.set_xlim(100, 3); ax.set_ylim(1e-7, 0.5)
ax.set_xticks([100, 40, 20, 10, 6, 4, 3], ["100", "40", "20", "10", "6", "4", "3"]); ax.minorticks_off()
ax.set_xlabel("cells per wavelength (finer to the left)"); ax.set_ylabel("|relative error| of step 1, $W$")
ax.set_title("Step 1 error by wavelength. The dips are where\na GP stencil is exact; step 2 ($A$) looks the same")
ax.legend(loc="lower left", fontsize=9.5)

Ns = np.array([16, 32, 64, 128])
errs = {"polynomial": [8.40e-01, 1.09e-01, 6.88e-03, 4.29e-04],
        "GP, $\\ell/\\Delta = 6$ fixed": [8.13e-01, 5.62e-02, 8.63e-03, 3.48e-03],
        "GP, $\\ell = 0.25$ fixed": [7.58e-01, 7.87e-02, 4.77e-03, 2.93e-04]}
ax = axes[1]
for (name, e), c, mk in zip(errs.items(), [BLUE, ORANGE, GREEN], ["o", "D", "s"]):
    ax.loglog(Ns, e, color=c, marker=mk, ms=8, mec=SURF, mew=1.5, label=name)
ref = 6.9e-3*(Ns/64.0)**-4
ax.loglog(Ns[1:], ref[1:]*0.6, color=MUTED, lw=1, ls="--"); ax.text(40, 6.9e-3*(40/64)**-4*0.25, "slope 4", color=INK2, fontsize=9)
ax.set_xticks(Ns, [str(n) for n in Ns]); ax.minorticks_off()
ax.set_xlabel("cells per side, $N$"); ax.set_ylabel("mean error of $B$ after two crossings")
ax.set_title("Whole scheme (linear model): smooth field advected\nby $\\mathbf{v} = (1, 0.5)$, 5th-order reconstruction, HLL")
ax.legend(loc="lower left", fontsize=9.5)
for ax in axes:
    ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
fig.savefig(f"{OUT}/fluxCT4_gp_vs_poly.png", dpi=150)
print("done")

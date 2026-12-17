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

fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.0), layout="constrained")
ax = axes[0]
r = np.array([6, 24, 48, 96])
for name, cK, cB, c, mk in [("GPCT-4", [6.7e9, 4.5e14, 1.1e17, 2.9e19], [1.9e9, 1.2e14, 3.2e16, 8.1e18], BLUE, "o"),
                            ("GPCT-6", [6.4e13, 1.1e21, 4.5e24, 1.9e28], [1.1e13, 1.8e20, 7.4e23, 3.0e27], GREEN, "s")]:
    ax.loglog(r, cK, color=c, marker=mk, ms=8, mec=SURF, mew=1.5, label=f"{name}: GP matrix $K$")
    ax.loglog(r, cB, color=c, marker=mk, ms=7, mec=SURF, mew=1.5, ls="--", label=f"{name}: LGP bordered matrix")
ax.axhline(1e34, color=ORANGE, lw=1.2, ls=":")
ax.text(95, 2e34, "1/(quad precision round off), about $10^{34}$", color=ORANGE, fontsize=9, va="bottom", ha="right")
ax.set_xticks(r, [str(v) for v in r]); ax.minorticks_off()
ax.set_ylim(1e8, 1e38)
ax.set_xlabel("$\\ell/\\Delta$"); ax.set_ylabel("condition number")
ax.set_title("Conditioning of the corner EMF reconstruction systems")
ax.legend(loc="lower right", fontsize=9, handlelength=3)

ax = axes[1]
Ns = np.array([16, 32, 64, 128, 256, 512])
for name, e, c, mk, ls in [("GPCT-4, plain GP", [2.6e-03, 5.8e-07, 4.4e-05, 1.4e-05, 3.7e-06, 9.3e-07], BLUE, "o", "-"),
                           ("GPCT-4, LGP ($M = 3$)", [3.4e-03, 2.3e-04, 1.5e-05, 9.2e-07, 5.7e-08, 3.6e-09], BLUE, "o", "--"),
                           ("GPCT-6, plain GP", [1.3e-04, 6.9e-07, 8.6e-07, 3.3e-07, 9.2e-08, 2.4e-08], GREEN, "s", "-"),
                           ("GPCT-6, LGP ($M = 5$)", [2.6e-04, 4.6e-06, 7.3e-08, 1.1e-09, 1.8e-11, 2.8e-13], GREEN, "s", "--")]:
    ax.loglog(Ns, e, color=c, marker=mk, ms=8, mec=SURF, mew=1.5, ls=ls, label=name)
for slope, y0, lab in ((2, 1.3e-5, "slope 2"), (4, 1.0e-5, "slope 4"), (6, 1.2e-7, "slope 6")):
    ax.loglog(Ns[2:], y0*(Ns[2:]/64.0)**-slope, color=MUTED, lw=1, ls=":")
    ax.text(560, y0*(512/64.0)**-slope, lab, color=INK2, fontsize=9, va="center")
ax.set_xticks(Ns, [str(v) for v in Ns]); ax.minorticks_off()
ax.set_xlim(13, 800)
ax.set_xlabel("cells per side, $N$"); ax.set_ylabel("max error of the corner $E_z$")
ax.set_title("Corner value from exact face averages, $\\ell/\\Delta = 6$ held fixed")
ax.legend(loc="lower left", fontsize=9, handlelength=3)
for ax in axes:
    ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
fig.savefig(f"{OUT}/gp_weights_conditioning_lgp.png", dpi=150)
print("done")

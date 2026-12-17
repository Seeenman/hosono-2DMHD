# GPCT corner EMF reconstruction stencils with their flat-limit weights, one figure each and all four side by side
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/GPCT_2026-10-25"
BLUE, ORANGE = "#2a78d6", "#eb6834"
SURF, INK, GRID = "#fcfcfb", "#0b0b0b", "#e1e0d9"
plt.rcParams.update({"figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "text.color": INK, "axes.titlecolor": INK, "font.size": 11, "axes.titlesize": 12, "mathtext.fontset": "cm"})

# flat-limit weights of the x faces, numerators over den, by line m (rows -R..R-1 along each line);
# the y faces are the same set rotated by 90 degrees
STENCILS = {
    2: (4, {0: [1, 1]}),
    4: (24, {-1: [-1, -1], 0: [8, 8], 1: [-1, -1]}),
    6: (120, {-1: [1, -7, -7, 1], 0: [-1, 43, 43, -1], 1: [1, -7, -7, 1]}),
    8: (1680, {-2: [-3, -3, -3, -3], -1: [32, -128, -128, 32], 0: [-8, 632, 632, -8],
               1: [32, -128, -128, 32], 2: [-3, -3, -3, -3]}),
}
EXT = 2.7


def draw(ax, p, fs, weights=True):
    # weights=False draws the stencil alone: no numbers, every face the same width
    den, lines = STENCILS[p]
    wmax = max(abs(w) for ws in lines.values() for w in ws)
    nfaces = 2*sum(len(ws) for ws in lines.values())
    for x in range(-3, 4):
        ax.plot([x, x], [-EXT, EXT], color=GRID, lw=0.9, zorder=0)
        ax.plot([-EXT, EXT], [x, x], color=GRID, lw=0.9, zorder=0)
    for m, ws in lines.items():
        R = len(ws)//2
        for k, r in enumerate(range(-R, R)):
            w = ws[k]
            lw = 1.4 + 6*abs(w)/wmax if weights else 4.0
            ax.plot([m, m], [r + 0.08, r + 0.92], color=BLUE, lw=lw, solid_capstyle="butt")
            ax.plot([r + 0.08, r + 0.92], [m, m], color=ORANGE, lw=lw, solid_capstyle="butt")
            if weights:
                ax.text(m + 0.09, r + 0.5, f"{w}", color=BLUE, fontsize=fs, fontweight="bold", va="center", ha="left")
                ax.text(r + 0.5, m - 0.1, f"{w}", color=ORANGE, fontsize=fs, fontweight="bold", va="top", ha="center")
    ax.plot([0], [0], "*", color=INK, ms=18, mec=SURF, zorder=6)
    ax.set_xlim(-EXT, EXT); ax.set_ylim(-EXT, EXT); ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    return den, nfaces


for weights, tag in ((True, ""), (False, "_noweights")):
    # one figure per order
    for p in STENCILS:
        fig, ax = plt.subplots(figsize=(8.6, 8.2), layout="constrained")
        den, nfaces = draw(ax, p, 10.5, weights)
        second = (f"weights \u00d7 1/{den} (flat limit, $\\ell \\to \\infty$); " if weights else "") + "blue x faces, orange y faces"
        ax.set_title(f"GPCT-{p} corner EMF reconstruction: {nfaces} Riemann fluxes \u2192 corner value $E_z$\n" + second,
                     fontsize=15.5)
        fig.savefig(f"{OUT}/gpct{p}_corner_emf_stencil{tag}.png", dpi=200)
        fig.savefig(f"{OUT}/gpct{p}_corner_emf_stencil{tag}.pdf")
        plt.close(fig)

    # all four side by side, on the same scale
    fig, axes = plt.subplots(1, 4, figsize=(22, 6.3), layout="constrained")
    for ax, p in zip(axes, STENCILS):
        den, nfaces = draw(ax, p, 9.5, weights)
        ax.set_title(f"GPCT-{p}: {nfaces} Riemann fluxes" + (f", weights \u00d7 1/{den}" if weights else ""), fontsize=17)
    fig.suptitle("GPCT corner EMF reconstruction stencils: Riemann fluxes \u2192 $E_z$ at the corner (star)"
                 + (", flat-limit weights ($\\ell \\to \\infty$)" if weights else "") + "; blue x faces, orange y faces", fontsize=19)
    fig.savefig(f"{OUT}/gpct_corner_emf_stencils_2468{tag}.png", dpi=200)
    fig.savefig(f"{OUT}/gpct_corner_emf_stencils_2468{tag}.pdf")
    plt.close(fig)
print("done")

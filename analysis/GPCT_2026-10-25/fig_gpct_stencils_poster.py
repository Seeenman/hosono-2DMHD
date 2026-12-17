# Poster versions of the GPCT corner EMF reconstruction stencils: 7 in wide, 18 pt text, 20 pt titles, 16 pt weights
# and key. One figure per order (with and without the flat-limit weights) and all four in a 2x2 (without weights).
# Overwrites the figures of the same names in _simulations/GPCT_2026-10-25.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/GPCT_2026-10-25"
BLUE, ORANGE = "#2a78d6", "#eb6834"
SURF, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e1e0d9"
W, TITLE, SUB = 7.0, 20, 16
plt.rcParams.update({"figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
                     "text.color": INK, "axes.titlecolor": INK, "font.size": 18, "axes.titlesize": 18,
                     "legend.fontsize": 16, "mathtext.fontset": "cm", "legend.frameon": False})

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


def draw(ax, p, fs=16, weights=True, lw_scale=1.0, star_ms=None):
    # weights=False draws the stencil alone: no numbers, every face the same width
    den, lines = STENCILS[p]
    wmax = max(abs(w) for ws in lines.values() for w in ws)
    nfaces = 2*sum(len(ws) for ws in lines.values())
    for x in range(-3, 4):
        ax.plot([x, x], [-EXT, EXT], color=GRID, lw=1.0, zorder=0)
        ax.plot([-EXT, EXT], [x, x], color=GRID, lw=1.0, zorder=0)
    for m, ws in lines.items():
        R = len(ws)//2
        for k, r in enumerate(range(-R, R)):
            w = ws[k]
            lw = (1.6 + 7*abs(w)/wmax if weights else 4.5)*lw_scale
            ax.plot([m, m], [r + 0.08, r + 0.92], color=BLUE, lw=lw, solid_capstyle="butt")
            ax.plot([r + 0.08, r + 0.92], [m, m], color=ORANGE, lw=lw, solid_capstyle="butt")
            if weights:
                ax.text(m + 0.08, r + 0.5, f"{w}", color=BLUE, fontsize=fs, fontweight="bold", va="center", ha="left")
                ax.text(r + 0.5, m - 0.08, f"{w}", color=ORANGE, fontsize=fs, fontweight="bold", va="top", ha="center")
    ax.plot([0], [0], "*", color=INK, ms=star_ms or 22*lw_scale, mec=SURF, zorder=6)
    ax.set_xlim(-EXT, EXT); ax.set_ylim(-EXT, EXT); ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    return den, nfaces


def key(fig_or_sub, lw=4.5, ms=18):
    h = [Line2D([], [], color=BLUE, lw=lw), Line2D([], [], color=ORANGE, lw=lw),
         Line2D([], [], ls="none", marker="*", color=INK, ms=ms, mec=SURF)]
    fig_or_sub.legend(h, ["x faces", "y faces", "corner"], loc="outside lower center", ncol=3, handlelength=1.6,
                      columnspacing=1.4)


def figure(h, title_h, lines):
    # a W x h figure with a title strip of title_h inches holding lines [(text, size, color), ...]
    fig = plt.figure(figsize=(W, h), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.03, h_pad=0.03, wspace=0.04, hspace=0.04)
    top, body = fig.subfigures(2, 1, height_ratios=[title_h, h - title_h])
    y = 0.97
    for text, size, color in lines:
        top.text(0.5, y, text, ha="center", va="top", fontsize=size, color=color)
        y -= size*1.3/72/title_h
    return fig, body


def save(fig, name):
    fig.savefig(f"{OUT}/{name}.png", dpi=200)
    fig.savefig(f"{OUT}/{name}.pdf")
    plt.close(fig)
    print("saved", name)


def single():
    for weights, tag in ((True, ""), (False, "_noweights")):
        for p in STENCILS:
            den, lines = STENCILS[p]
            nf = 2*sum(len(ws) for ws in lines.values())
            rows = [(f"GPCT-{p} corner EMF reconstruction", TITLE, INK),
                    (f"{nf} Riemann fluxes → corner value $E_z$", SUB, INK2)]
            if weights:
                rows.append((f"weights × 1/{den}, flat limit ($\\ell \\to \\infty$)", SUB, INK2))
            fig, body = figure(8.0 if weights else 7.7, 1.15 if weights else 0.85, rows)
            ax = body.subplots()
            draw(ax, p, 16, weights)
            key(body)
            save(fig, f"gpct{p}_corner_emf_stencil{tag}")


def grid():
    # all four in a 2x2 on the same scale, without weights (16 pt weights don't fit at this size)
    fig, body = figure(7.9, 0.85, [("GPCT corner EMF reconstruction stencils", TITLE, INK),
                                    ("Riemann fluxes → $E_z$ at the corner (star)", SUB, INK2)])
    axes = body.subplots(2, 2)
    for ax, p in zip(axes.flat, STENCILS):
        den, nf = draw(ax, p, weights=False, lw_scale=0.75)
        ax.set_title(f"GPCT-{p}: {nf} fluxes", fontsize=18, pad=2)
    key(body, lw=3.4, ms=15)
    save(fig, "gpct_corner_emf_stencils_2468_noweights")


def strip():
    # all four in one row on the same scale, without weights
    fig, body = figure(3.55, 0.85, [("GPCT corner EMF reconstruction stencils", TITLE, INK),
                                     ("Riemann fluxes → $E_z$ at the corner (star)", SUB, INK2)])
    axes = body.subplots(1, 4)
    for ax, p in zip(axes, STENCILS):
        den, nf = draw(ax, p, weights=False, lw_scale=0.42, star_ms=14)
        ax.set_title(f"GPCT-{p}\n{nf} fluxes", fontsize=16, pad=1, linespacing=1.1)
    key(body, lw=3.0, ms=13)
    save(fig, "gpct_corner_emf_stencils_2468_noweights_strip")


if __name__ == "__main__":
    import sys
    for name in (sys.argv[1:] or ["single", "grid", "strip"]):
        {"single": single, "grid": grid, "strip": strip}[name]()

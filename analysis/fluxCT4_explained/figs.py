# Explanatory figures for the 4th-order flux-CT scheme (fluxCorrectionsCT4 in src/FLICDdivB.f90)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

OUT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained"
BLUE, ORANGE, GREEN, AMBER, PINK = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"
SURF, INK, INK2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
POS, NEG = "#f4a99a", "#9ec5f4"
plt.rcParams.update({"figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "text.color": INK, "axes.labelcolor": INK2, "axes.titlecolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.edgecolor": AXIS, "font.size": 10, "axes.titlesize": 11,
    "lines.linewidth": 2.0, "legend.frameon": False, "mathtext.fontset": "cm"})


def lab(o, base):
    # index label like i-1/2 for an offset o (half-integers allowed) from index base
    if o == 0:
        return f"${base}$"
    s = "+" if o > 0 else "-"
    a = abs(o)
    if a == int(a):
        return f"${base}{s}{int(a)}$"
    n = int(2*a)
    return f"${base}{s}{n}/2$"


def grid_axes(ax, x0, x1, y0, y1, ticks=True):
    for x in range(int(np.floor(x0)), int(np.ceil(x1)) + 1):
        ax.plot([x, x], [y0, y1], color=GRID, lw=0.9, zorder=0)
    for y in range(int(np.floor(y0)), int(np.ceil(y1)) + 1):
        ax.plot([x0, x1], [y, y], color=GRID, lw=0.9, zorder=0)
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); ax.set_aspect("equal")
    for s in ax.spines.values():
        s.set_visible(False)
    if ticks:
        # the origin is the corner (i-1/2, j-1/2); cell centers are at half integers
        xs = [x + 0.5 for x in range(int(np.ceil(x0)), int(np.floor(x1)))]
        ys = [y + 0.5 for y in range(int(np.ceil(y0)), int(np.floor(y1)))]
        ax.set_xticks(xs, [lab(x - 0.5, "i") for x in xs], fontsize=8)
        ax.set_yticks(ys, [lab(y - 0.5, "j") for y in ys], fontsize=8)
        ax.tick_params(length=0)
    else:
        ax.set_xticks([]); ax.set_yticks([])


# ---------------------------------------------------------------- figure 1: the two 1D operations
f = lambda x: 0.85 + 0.35*np.sin(1.1*x + 0.4) + 0.08*x
xx = np.linspace(-2.2, 2.2, 400)
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3), layout="constrained")
ax = axes[0]
ax.plot(xx, f(xx), color=MUTED, lw=1.5, label="$E_z$ along a line of faces")
wts = ["-1/12", "7/12", "7/12", "-1/12"]
for k, (a, b) in enumerate([(-2, -1), (-1, 0), (0, 1), (1, 2)]):
    xs = np.linspace(a, b, 200); avg = f(xs).mean()
    ax.add_patch(Rectangle((a, 0), b - a, avg, facecolor=BLUE, alpha=0.13, lw=0))
    ax.plot([a, b], [avg, avg], color=BLUE, lw=3, solid_capstyle="butt", label="face averages (raw Riemann fluxes)" if k == 0 else None)
    ax.text((a + b)/2, 0.06, wts[k], ha="center", fontsize=11, color=INK)
p = (-f(-1.5 - np.linspace(-.5, .5, 2001)).mean()*0 + 0)  # placeholder
fa = [f(np.linspace(a, b, 2001)).mean() for a, b in [(-2, -1), (-1, 0), (0, 1), (1, 2)]]
pt = (-fa[0] + 7*fa[1] + 7*fa[2] - fa[3])/12
ax.plot([0], [pt], "o", color=ORANGE, ms=9, mec=SURF, mew=2, zorder=5, label="value at the corner (shared end)")
ax.set_xticks([-2, -1, 0, 1, 2], ["$-2h$", "$-h$", "corner", "$h$", "$2h$"])
ax.set_title("Step 1: four face averages $\\rightarrow$ the point value at the corner\n"
             "$E_z(0) = (-\\bar E_{-3/2} + 7\\bar E_{-1/2} + 7\\bar E_{1/2} - \\bar E_{3/2})/12 + O(h^4)$")
ax.set_ylim(0, 1.5); ax.set_xlim(-2.3, 2.3)
ax.legend(loc="upper left", fontsize=9)

ax = axes[1]
ax.plot(xx, f(xx), color=MUTED, lw=1.5, label="$E_z$ along a line of faces")
xs = np.linspace(-0.5, 0.5, 2001); avg = f(xs).mean()
ax.add_patch(Rectangle((-0.5, 0), 1, avg, facecolor=GREEN, alpha=0.15, lw=0))
ax.plot([-0.5, 0.5], [avg, avg], color=GREEN, lw=3, solid_capstyle="butt", label="average over the face (new flux)")
wts = ["-1/24", "13/24", "13/24", "-1/24"]
for k, x in enumerate([-1.5, -0.5, 0.5, 1.5]):
    ax.plot([x], [f(x)], "o", color=ORANGE, ms=9, mec=SURF, mew=2, zorder=5, label="corner values from step 1" if k == 0 else None)
    ax.plot([x, x], [0, f(x)], color=ORANGE, lw=0.8, ls=":")
    ax.text(x, 0.06, wts[k], ha="center", fontsize=11, color=INK)
ax.set_xticks([-1.5, -0.5, 0.5, 1.5], ["$-3h/2$", "$-h/2$", "$h/2$", "$3h/2$"])
ax.set_title("Step 2: four corner values $\\rightarrow$ the average over a face\n"
             "$\\langle E_z\\rangle = (-E_{-3/2} + 13E_{-1/2} + 13E_{1/2} - E_{3/2})/24 + O(h^4)$")
ax.set_ylim(0, 1.5); ax.set_xlim(-2.3, 2.3)
ax.legend(loc="upper left", fontsize=9)
for ax in axes:
    ax.grid(True, axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    ax.set_yticks([])
fig.suptitle("The two 1D operations in flux-CT4 (polynomial limit of the GP weights)", fontsize=12.5)
fig.savefig(f"{OUT}/fluxCT4_1d_operations.png", dpi=150)

# ---------------------------------------------------------------- figure 2: where the operations happen
fig, axes = plt.subplots(1, 3, figsize=(15, 5.6), layout="constrained")
ax = axes[0]
grid_axes(ax, -2.6, 2.6, -2.6, 2.6)
w1 = ["-1/12", "7/12", "7/12", "-1/12"]
for k, (a, b) in enumerate([(-2, -1), (-1, 0), (0, 1), (1, 2)]):
    ax.plot([0, 0], [a + 0.06, b - 0.06], color=BLUE, lw=5, solid_capstyle="butt")
    ax.text(0.12, (a + b)/2, w1[k], color=BLUE, fontsize=9.5, va="center", ha="left", fontweight="bold")
    ax.plot([a + 0.06, b - 0.06], [0, 0], color=ORANGE, lw=5, solid_capstyle="butt")
    ax.text((a + b)/2, -0.14, w1[k], color=ORANGE, fontsize=9.5, va="top", ha="center", fontweight="bold")
ax.plot([0], [0], "*", color=INK, ms=17, mec=SURF, zorder=6)
ax.text(-2.5, 2.4, "x faces at $x_{i-1/2}$,\ninterpolated in $y$:\n$E_z \\approx -F^x(B_y)$",
        color=BLUE, fontsize=9, va="top")
ax.text(-2.5, -0.95, "y faces at $y_{j-1/2}$,\ninterpolated in $x$:\n$E_z \\approx G^y(B_x)$",
        color=ORANGE, fontsize=9, va="top")
ax.set_title("Step 1: two pointwise estimates at the corner\n$(x_{i-1/2}, y_{j-1/2})$ (star), then their mean")

ax = axes[1]
grid_axes(ax, -2.6, 2.6, -2.6, 2.6)
# a y face at (i, j-3/2) and its 4 corners along x
yf = -1
ax.plot([0.06, 0.94], [yf, yf], color=GREEN, lw=6, solid_capstyle="butt")
for k, x in enumerate([-1, 0, 1, 2]):
    ax.plot([x], [yf], "o", color=ORANGE, ms=9, mec=SURF, mew=1.5, zorder=5)
    ax.text(x, yf - 0.16, ["-1/24", "13/24", "13/24", "-1/24"][k], ha="center", va="top", fontsize=9.5, color=GREEN, fontweight="bold")
ax.text(0.5, yf + 0.13, "$\\langle E_z\\rangle \\to G^y(B_x)$", ha="center", va="bottom", fontsize=10, color=GREEN)
# an x face at (i-5/2, j) and its 4 corners along y
xf = -2
ax.plot([xf, xf], [0.06, 0.94], color=PINK, lw=6, solid_capstyle="butt")
for k, y in enumerate([-1, 0, 1, 2]):
    ax.plot([xf], [y], "o", color=ORANGE, ms=9, mec=SURF, mew=1.5, zorder=5)
    ax.text(xf + 0.14, y, ["-1/24", "13/24", "13/24", "-1/24"][k], ha="left", va="center", fontsize=9.5, color=PINK, fontweight="bold")
ax.text(xf + 0.14, 0.5, "$-\\langle E_z\\rangle \\to F^x(B_y)$", ha="left", va="center", fontsize=10, color=PINK)
ax.set_title("Step 2: average the corner values (dots)\nalong each face to get its new flux")

ax = axes[2]
grid_axes(ax, -1.1, 2.1, -1.1, 2.1, ticks=False)
ax.add_patch(Rectangle((0, 0), 1, 1, facecolor=GRID, alpha=0.6, lw=0))
ax.text(0.5, 0.5, "$\\bar B_x,\\ \\bar B_y$\ncell $(i,j)$", ha="center", va="center", fontsize=11)
for y, s in [(0, "j-1/2"), (1, "j+1/2")]:
    ax.plot([0.04, 0.96], [y, y], color=GREEN, lw=6, solid_capstyle="butt")
    ax.text(0.5, y + (0.1 if y == 1 else -0.1), f"$\\langle E_z\\rangle_{{i,{s}}}$", ha="center",
            va="bottom" if y == 1 else "top", color=GREEN, fontsize=11)
for x, s in [(0, "i-1/2"), (1, "i+1/2")]:
    ax.plot([x, x], [0.04, 0.96], color=PINK, lw=6, solid_capstyle="butt")
    ax.text(x + (0.08 if x == 1 else -0.08), 0.5, f"$\\langle E_z\\rangle_{{{s},j}}$", ha="left" if x == 1 else "right",
            va="center", color=PINK, fontsize=11)
for x in (0, 1):
    for y in (0, 1):
        ax.plot([x], [y], "o", color=ORANGE, ms=8, mec=SURF, mew=1.5, zorder=5)
ax.text(0.5, -0.62, "$\\frac{d\\bar B_x}{dt} = -\\frac{\\langle E_z\\rangle_{i,j+1/2} - \\langle E_z\\rangle_{i,j-1/2}}{\\Delta y}$",
        ha="center", va="center", fontsize=13, color=INK)
ax.text(0.5, 1.68, "$\\frac{d\\bar B_y}{dt} = \\frac{\\langle E_z\\rangle_{i+1/2,j} - \\langle E_z\\rangle_{i-1/2,j}}{\\Delta x}$",
        ha="center", va="center", fontsize=13, color=INK)
ax.set_title("The usual finite volume update with the new fluxes\n(exact for cell averages: Faraday's law + Stokes)")
fig.suptitle("Flux-CT4 on the grid. Origin = corner $(x_{i-1/2}, y_{j-1/2})$; tick labels are cell indices", fontsize=12.5)
fig.savefig(f"{OUT}/fluxCT4_stencils.png", dpi=150)

# ---------------------------------------------------------------- figure 3: footprint and preserved divergence
fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.6), layout="constrained",
                         gridspec_kw={"width_ratios": [1.45, 1, 1]})
ax = axes[0]
grid_axes(ax, -3.3, 4.3, -2.6, 2.6)
row = [1, -20, 71, 184, 71, -20, 1]
for k, wgt in enumerate(row):
    a = k - 3
    ax.plot([a + 0.06, a + 0.94], [0, 0], color=ORANGE, lw=1.2 + 6*abs(wgt)/184, solid_capstyle="butt")
    ax.text(a + 0.5, -0.12, f"{wgt}", ha="center", va="top", fontsize=9, color=ORANGE, fontweight="bold")
ax.plot([0.06, 0.94], [0, 0], color=INK, lw=1.0, ls="--", solid_capstyle="butt", zorder=4)
aw, ww = [-1, 13, 13, -1], [-1, 7, 7, -1]
for ci, x in enumerate([-1, 0, 1, 2]):
    for ri, (lo, hi) in enumerate([(-2, -1), (-1, 0), (0, 1), (1, 2)]):
        wgt = aw[ci]*ww[ri]
        ax.plot([x, x], [lo + 0.06, hi - 0.06], color=BLUE, lw=1.2 + 6*abs(wgt)/91, solid_capstyle="butt")
        ax.text(x + 0.09, (lo + hi)/2, f"{wgt}", ha="left", va="center", fontsize=9, color=BLUE, fontweight="bold")
ax.annotate("new flux $G^y(B_x)$ here", xy=(0.5, 0.02), xytext=(1.7, 2.3), fontsize=10, color=INK,
            arrowprops=dict(arrowstyle="->", color=INK2, lw=1))
ax.set_title("Raw fluxes behind ONE new flux (weights $\\times\\,1/576$ on the $E_z$ estimates)\n"
             "orange: y faces in its row, sum 1/2;  blue: x faces around it, sum 1/2")

ax = axes[1]
grid_axes(ax, -2.6, 2.6, -2.6, 2.6)
for ci, x in enumerate([-0.5, 0.5]):
    for ri, y in enumerate([-1.5, -0.5, 0.5, 1.5]):
        wgt = (1 if ci == 1 else -1)*aw[ri]
        ax.add_patch(Rectangle((x - 0.5 + 0.04, y - 0.5 + 0.04), 0.92, 0.92, facecolor=POS if wgt > 0 else NEG, lw=0))
        ax.text(x, y, f"{wgt:+d}", ha="center", va="center", fontsize=11, color=INK)
ax.plot([0], [0], "*", color=INK, ms=15, mec=SURF, zorder=6)
ax.set_title("Preserved divergence at the star, $\\bar B_x$ part\n(weights $\\times\\,1/(24\\,\\Delta x)$)")
ax = axes[2]
grid_axes(ax, -2.6, 2.6, -2.6, 2.6)
for ri, y in enumerate([-0.5, 0.5]):
    for ci, x in enumerate([-1.5, -0.5, 0.5, 1.5]):
        wgt = (1 if ri == 1 else -1)*aw[ci]
        ax.add_patch(Rectangle((x - 0.5 + 0.04, y - 0.5 + 0.04), 0.92, 0.92, facecolor=POS if wgt > 0 else NEG, lw=0))
        ax.text(x, y, f"{wgt:+d}", ha="center", va="center", fontsize=11, color=INK)
ax.plot([0], [0], "*", color=INK, ms=15, mec=SURF, zorder=6)
ax.set_title("Preserved divergence at the star, $\\bar B_y$ part\n(weights $\\times\\,1/(24\\,\\Delta y)$)")
fig.suptitle("Stencil footprint of a corrected flux, and the corner divergence flux-CT4 keeps at round off", fontsize=12.5)
fig.savefig(f"{OUT}/fluxCT4_footprint_and_divergence.png", dpi=150)

# ---------------------------------------------------------------- figure 4: order of the operators
d = np.load("/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts/order.npz")
Ns = d["Ns"]
fig, ax = plt.subplots(figsize=(7.6, 5.2), layout="constrained")
series = [("polynomial", "polynomial weights", BLUE, "o"),
          ("GP,_ell_=_0.25_fixed", "GP weights, $\\ell = 0.25$ fixed", GREEN, "s"),
          ("GP,_ell/dx_=_6_fixed", "GP weights, $\\ell/\\Delta = 6$ fixed", ORANGE, "D")]
for key, name, c, m in series:
    ec, ef = d[key]
    ax.loglog(Ns, ec, color=c, marker=m, ms=8, mec=SURF, mew=1.5, label=name)
ref = 6e-3*(Ns/16.0)**-4
ax.loglog(Ns, ref, color=MUTED, lw=1, ls="--"); ax.text(Ns[3]*1.05, ref[3]*1.4, "slope 4", color=INK2, fontsize=9)
ref2 = 2.5e-4*(Ns/64.0)**-2
ax.loglog(Ns[2:], ref2[2:], color=MUTED, lw=1, ls=":"); ax.text(Ns[4], ref2[4]*1.6, "slope 2", color=INK2, fontsize=9)
ax.set_xlabel("cells per side, $N$"); ax.set_ylabel("max error of the corner $E_z$")
ax.set_xticks(Ns, [str(n) for n in Ns]); ax.minorticks_off()
ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
for s in ["top", "right"]:
    ax.spines[s].set_visible(False)
ax.legend(loc="lower left", fontsize=9.5)
ax.set_title("Step 1 alone, given exact face averages of $E_z = \\sin(2\\pi x+1)\\cos(4\\pi y+0.3)$\n"
             "(the face averages from step 2 converge the same way)", fontsize=10.5)
fig.savefig(f"{OUT}/fluxCT4_operator_order.png", dpi=150)
print("done")

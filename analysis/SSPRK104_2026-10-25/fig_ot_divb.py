# Poster figures: RMS and max of |div B| against time for Orszag-Tang 400^2 with SSPRK(5,4), GPCT-4/6/8 (each
# method's own corner divergence, the one it preserves). 7 in wide, 18 pt text, 20 pt title, 16 pt ticks.
# usage: python3 fig_ot_divb.py [rms] [max]   (no argument = both)
import glob
import re
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator
sys.path.insert(0, "/home/seanriedel/.claude/jobs/741766b7/tmp")
from ot_divb_rms import series, S

COL = {4: "#eb6834", 6: "#1baf7a", 8: "#e87ba4"}
MK = {4: "s", 6: "D", 8: "^"}
INK2, GRID = "#52514e", "#e1e0d9"
W, TITLE, SUB, TICK, TITLE_H = 7.0, 20, 16, 16, 0.8
plt.rcParams.update({"figure.facecolor": "white", "savefig.facecolor": "white", "font.size": 18,
                     "axes.labelsize": 18, "xtick.labelsize": TICK, "ytick.labelsize": TICK,
                     "legend.fontsize": 16, "mathtext.fontset": "cm", "legend.frameon": False})

par = glob.glob(f"{S}/Orszag-Tang_vortex2d-GPCT4-ssprk54-Nx_400-Ny_400-tmax_1.0/*.par")[0]
ell = float(re.search(r"^GP_ell\s*=\s*([0-9.eE+-]+)", open(par).read(), re.M).group(1))
DIV = "\\nabla\\cdot\\mathbf{B}"
WHICH = {"rms": (1, f"RMS of ${DIV}$", "rms"),
         "max": (2, f"max $|{DIV}|$", "max")}

for name in (sys.argv[1:] or ["rms", "max"]):
    col, label, tag = WHICH[name]
    h = 5.4
    fig = plt.figure(figsize=(W, h), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.03, h_pad=0.03)
    top, body = fig.subfigures(2, 1, height_ratios=[TITLE_H, h - TITLE_H])
    top.text(0.5, 0.95, f"Orszag–Tang vortex: {label}", ha="center", va="top", fontsize=TITLE)
    top.text(0.5, 0.06, f"400 × 400, $\\ell = {ell:g}$ ({ell*400:g}$\\,\\Delta x$), SSPRK(5,4)",
             ha="center", va="bottom", fontsize=SUB, color=INK2)
    ax = body.subplots()
    # the three curves are close, so nest them (wide to narrow) to keep all three visible
    LW, MS = {4: 5.0, 6: 3.2, 8: 1.6}, {4: 14, 6: 10, 8: 6.5}
    for p in (4, 6, 8):
        s = series(p)
        t, y = s[0], s[col]
        ok = t > 0          # t = 0 is exactly zero
        ax.semilogy(t[ok], y[ok], color=COL[p], marker=MK[p], ms=MS[p], mec="white", mew=1.0, lw=LW[p], label=f"GPCT-{p}")
    ax.text(0.03, 0.06, f"${DIV} = 0$ exactly at t = 0", transform=ax.transAxes, fontsize=16, color=INK2)
    ax.set_xlim(0, 1.03); ax.set_ylim(1e-14, 1e-10)
    ax.yaxis.set_major_locator(LogLocator(numticks=5))
    ax.set_xlabel("t"); ax.set_ylabel(label)
    ax.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.legend(loc="upper left", ncol=3, handlelength=1.4, columnspacing=1.0)
    out = f"{S}/gpct468_orszag_tang_400_ssprk54_divb_{tag}"
    fig.savefig(out + ".png", dpi=200)
    fig.savefig(out + ".pdf", dpi=300)
    plt.close(fig)
    print("saved", out)

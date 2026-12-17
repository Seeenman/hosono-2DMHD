# CP Alfven wave convergence of GPCT-4/6/8, using every resolution that has finished (32 up to 1024)
import glob
import os
import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = "/home/seanriedel/repos/hosono-2DMHD/_simulations/GPCT_2026-10-25"
ORDERS = (4, 6, 8)
COL = {4: "#eb6834", 6: "#1baf7a", 8: "#e87ba4"}
MK = {4: "s", 6: "D", 8: "^"}
INK2, GRID = "#52514e", "#e1e0d9"
plt.rcParams.update({"figure.facecolor": "white", "savefig.facecolor": "white", "font.size": 11,
                     "axes.titlesize": 12, "mathtext.fontset": "cm", "legend.frameon": False})


def files(run):
    return sorted(glob.glob(os.path.join(run, "data", "*_[0-9][0-9][0-9][0-9][0-9].h5")))


def load(f, *keys):
    with h5py.File(f, "r") as d:
        return [d[k][()] for k in keys]


ALL_N = [32, 64, 128, 256, 512, 1024]
fig, ax = plt.subplots(figsize=(8.4, 6.0), layout="constrained")
print("CP Alfven wave, L1 error of By after one period")
for p in ORDERS:
    ns, e = [], []
    for nx in ALL_N:
        fs = files(f"{R}/CPAlfvenWave2d-GPCT{p}-R3-Nx_{nx}-Ny_{nx//2}")
        if len(fs) < 2:
            continue
        b0 = load(fs[0], "magy")[0]; b1, t = load(fs[-1], "magy", "time")
        if abs(float(t[0]) - 1.0) > 1e-12:
            continue
        ns.append(nx); e.append(np.abs(b1 - b0).mean())
    ns, e = np.array(ns), np.array(e)
    rates = np.log2(e[:-1]/e[1:])
    ax.loglog(ns, e, color=COL[p], marker=MK[p], ms=9, mec="white", mew=1.5, lw=2.2,
              label=f"GPCT-{p}: rates " + ", ".join(f"{r:.2f}" for r in rates))
    print(f"  GPCT-{p}: N {list(ns)}  By " + " ".join(f"{x:.2e}" for x in e) + "  rates " + " ".join(f"{r:.2f}" for r in rates))
    ref = e[1]*(ns/ns[1])**-p
    ax.loglog(ns, ref*1.8, color=COL[p], lw=1, ls="--")
    ax.text(ns[-1]*1.06, ref[-1]*1.8, f"slope {p}", color=INK2, fontsize=10, va="center")
ax.set_xticks(ALL_N, [str(n) for n in ALL_N]); ax.minorticks_off()
ax.set_xlim(28, 1400)
ax.set_xlabel("$N_x$ ($N_y = N_x/2$)"); ax.set_ylabel("L1 error of $B_y$ after one period")
ax.set_title("Circularly polarized Alfvén wave: 7th-order reconstruction,\n"
             "$\\ell = 0.42$ fixed, $dt \\propto dx^{p/3}$ for GPCT-$p$")
ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.legend(loc="lower left")
fig.savefig(f"{R}/gpct468_alfven_convergence.png", dpi=150)
fig.savefig(f"{R}/gpct468_alfven_convergence.pdf")
print("done")

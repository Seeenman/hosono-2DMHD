# Analysis of the GPCT test runs: field loop, CP Alfven wave convergence, Orszag-Tang
import glob
import os
import sys
import h5py
import numpy as np

W = "/home/seanriedel/repos/hosono-2DMHD/.claude/worktrees/GPCT-impl/_simulations/GPCT_2026-10-22"
OLD = "/home/seanriedel/repos/hosono-2DMHD/_simulations/fieldLoop2d_2026-10-20"


def files(run):
    return sorted(glob.glob(os.path.join(run, "data", "*_[0-9][0-9][0-9][0-9][0-9].h5")))


def load(f, *keys):
    with h5py.File(f, "r") as d:
        return [d[k][()] for k in keys]


def walltime(run):
    p = os.path.join(run, "time.txt")
    if not os.path.exists(p):
        return "?"
    s = open(p).read()
    for line in s.splitlines():
        if line.startswith("real"):
            return line.split()[1]
    return s.split(",")[0]


def field_loop():
    A0 = 1e-3
    rows = []
    cases = [(f"GPCT-{p}", f"{W}/fieldLoop2d/fieldLoop2d-GPCT{p}-Nx_{nx}-Ny_{nx//2}", nx)
             for nx in (128, 256) for p in (2, 4, 6, 8)]
    cases += [("old flux-CT2", f"{OLD}/fieldLoop2d-FLICDorder_2", 128), ("old flux-CT4", f"{OLD}/fieldLoop2d", 128),
              ("old flux-CT2", f"{OLD}/fieldLoop2d-FLICDorder_2-Nx_256-Ny_128", 256),
              ("old flux-CT4", f"{OLD}/fieldLoop2d-Nx_256-Ny_128", 256)]
    print("field loop at t = 2 (A0 = 1e-3)")
    print(f"  {'scheme':14s} {'grid':8s} {'E_B/E_B0':>9s} {'max|B|/A0':>10s} {'L1/A0':>9s} {'max|divB| dx/A0, all t':>24s} {'wall':>8s}")
    finals = {}
    for name, run, nx in cases:
        fs = files(run)
        if len(fs) < 2:
            print(f"  {name:14s} {nx}x{nx//2}: missing ({len(fs)} files)")
            continue
        bx0, by0 = load(fs[0], "magx", "magy")
        t, bx, by = load(fs[-1], "time", "magx", "magy")
        dx = 2.0/nx
        dmax = max(np.abs(load(f, "divb")[0]).max() for f in fs)*dx/A0
        e = (bx**2 + by**2).sum()/(bx0**2 + by0**2).sum()
        print(f"  {name:14s} {nx}x{nx//2:<5d} {e:9.4f} {np.hypot(bx, by).max()/A0:10.3f} {np.hypot(bx - bx0, by - by0).mean()/A0:9.4f}"
              f" {dmax:24.1e} {walltime(run):>8s}   t={float(t[0]):.3f}")
        finals[(name, nx)] = (bx, by)
    for nx in (128, 256):
        if ("GPCT-2", nx) in finals and ("old flux-CT2", nx) in finals:
            a, b = finals[("GPCT-2", nx)], finals[("old flux-CT2", nx)]
            print(f"  GPCT-2 vs old flux-CT2 at {nx}: max |B difference|/A0 = {max(np.abs(a[0]-b[0]).max(), np.abs(a[1]-b[1]).max())/1e-3:.1e}")


def alfven():
    print("\nCP Alfven wave, 7th-order reconstruction, ell = 0.42 fixed, dt ~ dx^2: L1 error of By and of rho after one period")
    for p in (2, 4, 6, 8):
        eb, er, dv, ns = [], [], [], []
        for nx in (32, 64, 128, 256):
            run = f"{W}/CPAlfvenWave2d/CPAlfvenWave2d-GPCT{p}-R3-Nx_{nx}-Ny_{nx//2}"
            fs = files(run)
            if len(fs) < 2:
                continue
            by0, r0 = load(fs[0], "magy", "dens")
            by1, r1, t, d1 = load(fs[-1], "magy", "dens", "time", "divb")
            if abs(float(t[0]) - 1.0) > 1e-9:
                continue
            eb.append(np.abs(by1 - by0).mean()); er.append(np.abs(r1 - r0).mean()); ns.append(nx)
            dv.append(max(np.abs(load(f, "divb")[0]).max() for f in fs))
        if not ns:
            print(f"  GPCT-{p}: no finished runs")
            continue
        eb, er = np.array(eb), np.array(er)
        rb = " ".join(f"{x:.2f}" for x in np.log2(eb[:-1]/eb[1:]))
        rr = " ".join(f"{x:.2f}" for x in np.log2(er[:-1]/er[1:]))
        print(f"  GPCT-{p}: Nx {ns}\n     By  L1 " + " ".join(f"{x:.2e}" for x in eb) + f"   rates {rb}"
              f"\n     rho L1 " + " ".join(f"{x:.2e}" for x in er) + f"   rates {rr}"
              f"\n     max|divB| over all outputs " + " ".join(f"{x:.1e}" for x in dv))


def orszag_tang():
    print("\nOrszag-Tang 256^2")
    for p in (2, 4, 6, 8):
        run = f"{W}/Orszag-Tang_vortex2d/Orszag-Tang_vortex2d-GPCT{p}-Nx_256-Ny_256"
        fs = files(run)
        if not fs:
            print(f"  GPCT-{p}: no output")
            continue
        t, rho, ordr = load(fs[-1], "time", "dens", "ordr")
        dmax = max(np.abs(load(f, "divb")[0]).max() for f in fs)
        print(f"  GPCT-{p}: t = {float(t[0]):.3f}, {len(fs)} outputs, max|divB| over all outputs {dmax:.1e}, "
              f"rho in [{rho.min():.4f}, {rho.max():.4f}], cells below 7th order at the end {np.mean(ordr < 7)*100:.1f}%, wall {walltime(run)}")


if __name__ == "__main__":
    which = sys.argv[1:] or ["fl", "alf", "ot"]
    if "fl" in which:
        field_loop()
    if "alf" in which:
        alfven()
    if "ot" in which:
        orszag_tang()

# Spatial convergence of GPCT-4/6/8 on the CP Alfven wave: SSPRK(10,4) or SSPRK(5,4) runs at cfl c and c/2,
# combined as (16 U(c/2) - U(c))/15 to remove the dt^4 time error, compared with the exact
# solution after one period (the initial condition)
import glob
import os
import h5py
import numpy as np

ROOT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"
ORDERS = (4, 6, 8)
NS = (32, 48, 64, 96, 128, 192, 256, 512)
VARS = ("magy", "vely", "magz", "dens")


def fields(run):
    fs = sorted(glob.glob(os.path.join(ROOT, run, "data", "*_[0-9][0-9][0-9][0-9][0-9].h5")))
    if len(fs) < 2:
        return None
    with h5py.File(fs[0]) as a, h5py.File(fs[-1]) as b:
        if abs(float(b["time"][0]) - 1.0) > 1e-12:
            return None
        return {k: a[k][()] for k in VARS}, {k: b[k][()] for k in VARS}


def highk_fraction(err):
    # fraction of the error's power at grid-scale wavenumbers (|k| > 16 waves across the domain);
    # a smooth truncation error sits at |k| <= 4, round off spreads over all wavenumbers
    S = np.abs(np.fft.fft2(err))**2
    ky = np.fft.fftfreq(err.shape[0])*err.shape[0]
    kx = np.fft.fftfreq(err.shape[1])*err.shape[1]
    KY, KX = np.meshgrid(ky, kx, indexing="ij")
    return S[np.hypot(KX/2, KY) > 16].sum()/S.sum()


def errors(p, ti="ssprk104"):
    # returns {N: {var: (richardson error, error of the c/2 run, |richardson - c/2 run|, high-k fraction)}}
    # for the runs with time integrator ti (both 4th order, so the same Richardson weights)
    out = {}
    for nx in NS:
        full = fields(f"CPAlfvenWave2d-GPCT{p}-{ti}-full-Nx_{nx}-Ny_{nx//2}")
        half = fields(f"CPAlfvenWave2d-GPCT{p}-{ti}-half-Nx_{nx}-Ny_{nx//2}")
        if full is None or half is None:
            continue
        ex, uf = full
        _, uh = half
        out[nx] = {}
        for k in VARS:
            rich = (16*uh[k] - uf[k])/15
            out[nx][k] = (np.abs(rich - ex[k]).mean(), np.abs(uh[k] - ex[k]).mean(), np.abs(rich - uh[k]).mean(),
                          highk_fraction(rich - ex[k]))
    return out


if __name__ == "__main__":
    import sys
    ti = sys.argv[1] if len(sys.argv) > 1 else "ssprk104"
    for p in ORDERS:
        e = errors(p, ti)
        ns = sorted(e)
        print(f"GPCT-{p}  N = {ns}")
        for k in VARS:
            r = np.array([e[n][k][0] for n in ns])
            rates = np.log(r[:-1]/r[1:])/np.log(np.array(ns[1:])/np.array(ns[:-1]))
            print(f"  {k}: richardson " + " ".join(f"{x:.3e}" for x in r) + "  rates " + " ".join(f"{x:.2f}" for x in rates))
            print(f"  {k}: high-k fraction " + " ".join(f"{e[n][k][3]:.2f}" for n in ns))
        print("  By time error left in the c/2 run (|rich - half|): " + " ".join(f"{e[n]['magy'][2]:.1e}" for n in ns))

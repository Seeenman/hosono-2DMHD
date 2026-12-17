# RMS of div B against time for Orszag-Tang 400^2 (SSPRK(5,4), cfl 0.8), GPCT-4/6/8. div B is each method's own
# corner divergence (GPCT_divB, the one it preserves), as written in the outputs. Prints the values.
import glob
import sys
import h5py
import numpy as np

S = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"
pat = sys.argv[1] if len(sys.argv) > 1 else "Orszag-Tang_vortex2d-GPCT{p}-ssprk54-Nx_400-Ny_400-tmax_1.0"


def series(p):
    t, rms, mx, brms = [], [], [], []
    for f in sorted(glob.glob(f"{S}/{pat.format(p=p)}/data/*_[0-9][0-9][0-9][0-9][0-9].h5")):
        with h5py.File(f) as h:
            d = h["divb"][()]
            t.append(float(h["time"][0])); rms.append(np.sqrt((d**2).mean())); mx.append(np.abs(d).max())
            brms.append(np.sqrt((h["magx"][()]**2 + h["magy"][()]**2).mean()))
    return np.array(t), np.array(rms), np.array(mx), np.array(brms)


if __name__ == "__main__":
    for p in (4, 6, 8):
        t, rms, mx, brms = series(p)
        print(f"GPCT-{p}: {len(t)} outputs")
        for a in zip(t, rms, mx, brms):
            print("   t = %.3f  rms %.2e  max %.2e  rms|B| %.3f" % a)

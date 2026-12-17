# SSPRK(5,4) published coefficients: do the convex weights of each stage sum to exactly 1 in double precision?
# A final-stage sum of 1 + eps scales u by (1 + eps) every step, an error that grows with the number of steps
# and that Richardson extrapolation can't remove. Compare the size of that drift with the measured floor.
import glob
import h5py
import numpy as np

a = {"stage 2": (0.444370493651235, 0.555629506348765), "stage 3": (0.620101851488403, 0.379898148511597),
     "stage 4": (0.178079954393132, 0.821920045606868), "final": (0.517231671970585, 0.096059710526147, 0.386708617503269)}
for k, v in a.items():
    print(f"{k}: sum - 1 = {sum(v) - 1:.3e}")
eps = sum(a["final"]) - 1

S = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"
for nx in (128, 192, 256):
    d = f"{S}/CPAlfvenWave2d-GPCT6-ssprk54-half-Nx_{nx}-Ny_{nx//2}"
    steps = sum(1 for l in open(f"{d}/run.log") if len(l.split()) == 3 and l.split()[0].isdigit())
    fs = sorted(glob.glob(f"{d}/data/*_[0-9][0-9][0-9][0-9][0-9].h5"))
    with h5py.File(fs[0]) as h:
        by, rho = h["magy"][()], h["dens"][()]
    # predicted drift: u(t) = (1 + eps)^steps u_exact  ->  L1 error ~ steps*eps*|u|
    print(f"N={nx}: {steps} steps, predicted drift By {steps*eps*np.abs(by).mean():.2e}, rho {steps*eps*np.abs(rho).mean():.2e}")

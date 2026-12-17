# Field loop at t = 2 (exact solution = initial B0): split the magnetic energy change into the loss of the exact
# field, 2<B0, dB>/E0, and the energy of the error itself, |dB|^2/E0 (always positive), dB = B - B0.
# Also split |dB|^2 by wavenumber to see where the error energy sits.
import glob
import h5py
import numpy as np

S = "/home/seanriedel/repos/hosono-2DMHD/_simulations"
runs = {"SSPRK(5,4)": "SSPRK104_2026-10-25/fieldLoop2d-GPCT{p}-ssprk54-Nx_256-Ny_128",
        "RK3": "GPCT_2026-10-25/fieldLoop2d-GPCT{p}-Nx_256-Ny_128"}
print(f"{'':12s} {'order':6s} {'dE/E0':>10s} {'2<B0,dB>/E0':>12s} {'|dB|^2/E0':>10s}  error energy by |k| (waves across x): "
      "<=8, 8-32, >32")
for name, pat in runs.items():
    for p in (4, 6, 8):
        fs = sorted(glob.glob(f"{S}/{pat.format(p=p)}/data/*_[0-9][0-9][0-9][0-9][0-9].h5"))
        with h5py.File(fs[0]) as a, h5py.File(fs[-1]) as b:
            b0 = np.stack([a["magx"][()], a["magy"][()]]); b1 = np.stack([b["magx"][()], b["magy"][()]])
        E0 = (b0**2).sum(); d = b1 - b0
        proj, err = 2*(b0*d).sum()/E0, (d**2).sum()/E0
        P = sum(np.abs(np.fft.fft2(c))**2 for c in d)
        ny, nx = P.shape
        KY, KX = np.meshgrid(np.fft.fftfreq(ny)*ny, np.fft.fftfreq(nx)*nx, indexing="ij")
        kk = np.hypot(KX, 2*KY)          # in waves across the 2-long x direction (y is 1 long, half the cells)
        bands = [P[kk <= 8].sum(), P[(kk > 8) & (kk <= 32)].sum(), P[kk > 32].sum()]
        bands = np.array(bands)/P.sum()*err
        print(f"{name:12s} GPCT-{p}  {(b1**2).sum()/E0 - 1:+.5f}   {proj:+.5f}    {err:+.5f}    "
              + "  ".join(f"{x:.5f}" for x in bands))

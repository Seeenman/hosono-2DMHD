# What limits GPCT-8 at N = 256? Compare the full, half and Richardson errors, and look at the
# spectrum of the density error (smooth = low wavenumbers, round off = spread over all of them)
import glob
import h5py
import numpy as np

ROOT = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"


def ends(run):
    fs = sorted(glob.glob(f"{ROOT}/{run}/data/*_[0-9][0-9][0-9][0-9][0-9].h5"))
    with h5py.File(fs[0]) as a, h5py.File(fs[-1]) as b:
        return {k: a[k][()] for k in ("dens", "magy", "vely")}, {k: b[k][()] for k in ("dens", "magy", "vely", "divb")}


for p in (6, 8):
    for nx in (128, 256):
        ex, f = ends(f"CPAlfvenWave2d-GPCT{p}-ssprk104-full-Nx_{nx}-Ny_{nx//2}")
        _, h = ends(f"CPAlfvenWave2d-GPCT{p}-ssprk104-half-Nx_{nx}-Ny_{nx//2}")
        print(f"GPCT-{p} N={nx}: max|divB| full {np.abs(f['divb']).max():.1e}")
        for k in ("dens", "magy", "vely"):
            r = (16*h[k] - f[k])/15
            print(f"   {k}: full {np.abs(f[k] - ex[k]).mean():.3e}  half {np.abs(h[k] - ex[k]).mean():.3e}  "
                  f"rich {np.abs(r - ex[k]).mean():.3e}  |half-full| {np.abs(h[k] - f[k]).mean():.2e}")
        if nx == 256:
            err = (16*h["dens"] - f["dens"])/15 - ex["dens"]
            S = np.abs(np.fft.fft2(err))**2
            ky, kx = np.meshgrid(np.fft.fftfreq(err.shape[0])*err.shape[0], np.fft.fftfreq(err.shape[1])*err.shape[1], indexing="ij")
            kk = np.hypot(kx/2, ky)   # Nx = 2 Ny on a domain twice as long in x, so kx/2 matches ky in wavenumber
            tot = S.sum()
            print(f"   density error power in |k| <= 4: {S[kk <= 4].sum()/tot:.3f}, |k| > 16: {S[kk > 16].sum()/tot:.3f}; "
                  f"max |err| {np.abs(err).max():.2e}")

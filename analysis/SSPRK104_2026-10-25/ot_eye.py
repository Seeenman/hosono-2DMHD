# Is the "eye" at the center of Orszag-Tang (t = 1, GPCT-6, SSPRK(5,4), 400^2) a magnetic island?
# In 2D the in-plane field lines are contours of A_z, with B = curl(A_z z): Bx = dA/dy, By = -dA/dx, so
# laplacian(A_z) = -J_z = -(dBy/dx - dBx/dy). Solve that with FFTs on the periodic box, then look for an
# extremum of A_z (an O-point: closed field lines around it) at the density peak, and plot a zoom.
import glob
import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S = "/home/seanriedel/repos/hosono-2DMHD/_simulations/SSPRK104_2026-10-25"
OUT = f"{S}/gpct6_orszag_tang_t1_eye"
f = sorted(glob.glob(f"{S}/Orszag-Tang_vortex2d-GPCT6-ssprk54-Nx_400-Ny_400-tmax_1.0/data/*_[0-9][0-9][0-9][0-9][0-9].h5"))[-1]
with h5py.File(f) as h:
    rho, bx, by, vx, vy = (h[k][()] for k in ("dens", "magx", "magy", "velx", "vely"))
n = rho.shape[0]; dx = 1/n
x = (np.arange(n) + 0.5)*dx
k = 2*np.pi*np.fft.fftfreq(n, dx)
KY, KX = np.meshgrid(k, k, indexing="ij")            # arrays are [j(y), i(x)]
K2 = KX**2 + KY**2; K2[0, 0] = 1
# A_z from B directly: A_hat = (i ky Bx_hat - i kx By_hat)/k^2 (the k = 0 mode, the mean, is arbitrary)
A = np.real(np.fft.ifft2((1j*KY*np.fft.fft2(bx) - 1j*KX*np.fft.fft2(by))/K2))
jz = np.real(np.fft.ifft2(1j*KX*np.fft.fft2(by) - 1j*KY*np.fft.fft2(bx)))

# density peak in the central region
c = slice(n//2 - 40, n//2 + 40)
jj, ii = np.unravel_index(np.argmax(rho[c, c]), rho[c, c].shape)
jj += n//2 - 40; ii += n//2 - 40
print(f"density peak {rho[jj, ii]:.3f} at (x, y) = ({x[ii]:.4f}, {x[jj]:.4f})")
# is A_z a local extremum there? compare with a ring of radius r around the peak
for r in (2, 4, 8):
    th = np.linspace(0, 2*np.pi, 64, endpoint=False)
    ring = A[(jj + np.round(r*np.sin(th)).astype(int)) % n, (ii + np.round(r*np.cos(th)).astype(int)) % n]
    print(f"  A_z at peak {A[jj, ii]:+.5f}; on a ring of radius {r} cells: min {ring.min():+.5f}, max {ring.max():+.5f}")
w = 6
loc = A[jj - w:jj + w + 1, ii - w:ii + w + 1]
print(f"  extremum of A_z within 6 cells of the peak: max at offset {np.subtract(np.unravel_index(loc.argmax(), loc.shape), w)}, "
      f"min at offset {np.subtract(np.unravel_index(loc.argmin(), loc.shape), w)}")
print(f"  |B| at peak {np.hypot(bx[jj, ii], by[jj, ii]):.3f} (domain mean {np.hypot(bx, by).mean():.3f}); "
      f"J_z at peak {jz[jj, ii]:+.1f} (max |J_z| {np.abs(jz).max():.1f})")
print(f"  flow at peak (vx, vy) = ({vx[jj, ii]:+.3f}, {vy[jj, ii]:+.3f})")

# zoom: density in jet with A_z contours (field lines) in black
h0 = 45
sl_j, sl_i = slice(jj - h0, jj + h0), slice(ii - h0, ii + h0)
fig, axes = plt.subplots(1, 2, figsize=(13, 6), layout="constrained")
m = axes[0].pcolormesh(x[sl_i], x[sl_j], rho[sl_j, sl_i], cmap="jet", shading="auto")
lev = np.linspace(A[sl_j, sl_i].min(), A[sl_j, sl_i].max(), 41)
axes[0].contour(x[sl_i], x[sl_j], A[sl_j, sl_i], levels=lev, colors="k", linewidths=0.6)
axes[0].set_title("density, with field lines (contours of $A_z$)")
fig.colorbar(m, ax=axes[0], shrink=0.9).set_label("density")
m = axes[1].pcolormesh(x[sl_i], x[sl_j], jz[sl_j, sl_i], cmap="jet", shading="auto")
axes[1].contour(x[sl_i], x[sl_j], A[sl_j, sl_i], levels=lev, colors="k", linewidths=0.6)
axes[1].set_title("current density $J_z$, with field lines")
fig.colorbar(m, ax=axes[1], shrink=0.9).set_label("$J_z$")
for ax in axes:
    ax.set_aspect("equal"); ax.set_xlabel("x"); ax.set_ylabel("y")
fig.suptitle("Orszag–Tang, GPCT-6, SSPRK(5,4), 400 × 400, t = 1: the central \"eye\", zoomed in", fontsize=14)
fig.savefig(OUT + ".png", dpi=150)
print("saved", OUT)

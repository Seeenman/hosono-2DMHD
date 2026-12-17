# GP vs polynomial weights in the two CT4 steps: spectral errors of W and A, and the linear model
import sys
sys.path.insert(0, "/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts")
import numpy as np
import mpmath as mp
from ct4 import sh, corner_div, gp_face_avg_to_corner, gp_face_to_cell, POLY_W, POLY_A
import upwind_ct as m
import vonneumann as vn

# 1. spectral errors. W should be 1/sigma (undo a cell average), A should be sigma (an average), sigma = sin(t/2)/(t/2)
th = np.linspace(1e-3, np.pi, 2000)
sig = np.sin(th/2)/(th/2)
sym = lambda w: 2*w[1]*np.cos(th/2) + 2*w[0]*np.cos(3*th/2)
res = {"polynomial": (POLY_W, POLY_A)}
for r in (3, 6, 12):
    res[f"GP, ell/dx = {r}"] = (gp_face_avg_to_corner(mp.mpf(1), mp.mpf(r)), gp_face_to_cell(mp.mpf(1), mp.mpf(r)))
np.savez("/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts/spectral.npz", th=th,
         **{k.replace(" ", "_").replace("/", "o").replace(",", ""): np.array([sym(w)*sig - 1, sym(a)/sig - 1]) for k, (w, a) in res.items()})
print("relative symbol error of W (point from averages) and A (average from points) at a few resolutions")
for ppw in (40, 20, 10, 6, 4):
    t = 2*np.pi/ppw; s = np.sin(t/2)/(t/2)
    row = []
    for k, (w, a) in res.items():
        sw = 2*w[1]*np.cos(t/2) + 2*w[0]*np.cos(3*t/2); sa = 2*a[1]*np.cos(t/2) + 2*a[0]*np.cos(3*t/2)
        row.append(f"{k}: W {sw*s - 1:+.1e} A {sa/s - 1:+.1e}")
    print(f"  {ppw:2d} cells/wavelength  " + "  |  ".join(row))
# where GP (ell/dx = 6) beats polynomial for W
w6 = res["GP, ell/dx = 6"][0]
eP, eG = np.abs(sym(POLY_W)*sig - 1), np.abs(sym(w6)*sig - 1)
better = th[eG < eP]
print(f"  W: GP ell/dx=6 more accurate for theta in [{better.min():.2f}, {better.max():.2f}] -> "
      f"{2*np.pi/better.max():.1f} to {2*np.pi/better.min():.1f} cells per wavelength")


# 2. linear model of the B update (HLL, 5th-order reconstruction, upwinded or mean corner)
def run(Bx, By, u, w, dx, tmax, W, A, cfl):
    dt0 = cfl*dx/(abs(u) + abs(w)); n = int(np.ceil(tmax/dt0)); dt = tmax/n
    f = lambda Bx, By: [q/dx for q in vn.rhs(Bx, By, u, w, 5, W, A, "mean", m.hll)]
    for _ in range(n):
        k1 = f(Bx, By); x1, y1 = Bx + dt*k1[0], By + dt*k1[1]
        k2 = f(x1, y1); x2, y2 = .75*Bx + .25*(x1 + dt*k2[0]), .75*By + .25*(y1 + dt*k2[1])
        k3 = f(x2, y2); Bx, By = Bx/3 + 2/3*(x2 + dt*k3[0]), By/3 + 2/3*(y2 + dt*k3[1])
    return Bx, By


def curl(Az, a, dx, dy):
    Bx = sum(a[k]*(sh(Az, k - 1, 1) - sh(Az, k - 1, 0)) for k in range(4))/dy
    By = -sum(a[k]*(sh(Az, 1, k - 1) - sh(Az, 0, k - 1)) for k in range(4))/dx
    return Bx, By


def weights(kind, dx):
    if kind == "polynomial":
        return POLY_W, POLY_A
    if kind == "GP, ell/dx = 6":
        return gp_face_avg_to_corner(mp.mpf(1), mp.mpf(6)), gp_face_to_cell(mp.mpf(1), mp.mpf(6))
    return gp_face_avg_to_corner(mp.mpf(dx), mp.mpf(0.25)), gp_face_to_cell(mp.mpf(dx), mp.mpf(0.25))


kinds = ["polynomial", "GP, ell/dx = 6", "GP, ell = 0.25"]
print("\nsmooth field, v = (1, 0.5), unit square, t = 2 (exact = initial), mean L1 error of B, dt ~ dx^(4/3)")
errs = {k: [] for k in kinds}
Ns = [16, 32, 64, 128]
for N in Ns:
    dx = 1/N; xe = np.arange(N)*dx
    X, Y = np.meshgrid(xe, xe, indexing="ij")
    Az = np.sin(2*np.pi*X)*np.cos(2*np.pi*Y)/(2*np.pi) + 0.3*np.sin(2*np.pi*(2*X + 3*Y) + 0.7)/(2*np.pi)
    for k in kinds:
        W, A = weights(k, dx)
        Bx0, By0 = curl(Az, A, dx, dx)
        Bx, By = run(Bx0, By0, 1.0, 0.5, dx, 2.0, W, A, 0.4*(16/N)**(1/3))
        errs[k].append(np.hypot(Bx - Bx0, By - By0).mean())
for k in kinds:
    e = np.array(errs[k])
    print(f"  {k:16s} " + "  ".join(f"{x:.2e}" for x in e) + "   rates " + " ".join(f"{r:.2f}" for r in np.log2(e[:-1]/e[1:])))

print("\nfield loop, v = (2, 1), t = 2")
for Nx, Ny in ((128, 64), (256, 128)):
    dx = 2/Nx
    xc = -1 + np.arange(Nx)*dx; yc = -0.5 + np.arange(Ny)*dx
    X, Y = np.meshgrid(xc, yc, indexing="ij")
    Az = np.maximum(0.3 - np.hypot(X, Y), 0)
    for k in kinds[:2]:
        W, A = weights(k, dx)
        Bx0, By0 = curl(Az, A, dx, dx); E0 = (Bx0**2 + By0**2).sum()
        Bx, By = run(Bx0, By0, 2.0, 1.0, dx, 2.0, W, A, 0.4)
        print(f"  {Nx}x{Ny} {k:16s} peak |B| {np.hypot(Bx, By).max():.3f}  energy ratio {(Bx**2 + By**2).sum()/E0:.4f}"
              f"  L1 {np.hypot(Bx - Bx0, By - By0).mean():.4f}")

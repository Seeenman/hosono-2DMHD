# (1) How big is the divergence error with no correction at all (raw fluxes), smooth vs discontinuous?
# (2) Step 1 as a 2D GP regression from many faces of both orientations: does it help?
# (3) The Kronecker property: separable kernel + tensor grid of corner data -> line-restricted weights
import sys
sys.path.insert(0, "/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts")
import numpy as np
import mpmath as mp
from ct4 import sh, corner_div, gp_face_to_cell, gp_face_avg_to_corner, POLY_W, POLY_A
import upwind_ct as m
import direct_gp as dg

mp.mp.dps = 60


def fluxes(Bx, By, u, w, order):
    BxL, BxR = m.recon(Bx, 0, order); ByL, ByR = m.recon(By, 0, order)
    c, d = m.hll(u, w, BxL, BxR, ByL, ByR); Ex = -(c + d)
    BxL, BxR = m.recon(Bx, 1, order); ByL, ByR = m.recon(By, 1, order)
    c, d = m.hll(w, u, ByL, ByR, BxL, BxR); Ey = c + d
    return Ex, Ey


def rhs(Bx, By, u, w, dx, scheme, wts=None):
    Ex, Ey = fluxes(Bx, By, u, w, 5)
    if scheme == "raw":
        G, E = Ey, Ex
    else:
        if scheme == "CT4":
            c = 0.5*(sum(POLY_W[k]*sh(Ex, 0, k - 2) for k in range(4)) + sum(POLY_W[k]*sh(Ey, k - 2, 0) for k in range(4)))
        else:   # 2D GP regression for the corner value
            wx, wy = wts
            c = sum(wv*sh(Ex, mm, r) for (mm, r), wv in wx.items()) + sum(wv*sh(Ey, k, n) for (k, n), wv in wy.items())
        G = sum(POLY_A[k]*sh(c, k - 1, 0) for k in range(4))
        E = sum(POLY_A[k]*sh(c, 0, k - 1) for k in range(4))
    return -(sh(G, 0, 1) - G)/dx, (sh(E, 1, 0) - E)/dx


def run(Bx, By, u, w, dx, tmax, scheme, wts=None, cfl=0.4):
    dt0 = cfl*dx/(abs(u) + abs(w)); n = int(np.ceil(tmax/dt0)); dt = tmax/n
    f = lambda a, b: rhs(a, b, u, w, dx, scheme, wts)
    for _ in range(n):
        k1 = f(Bx, By); x1, y1 = Bx + dt*k1[0], By + dt*k1[1]
        k2 = f(x1, y1); x2, y2 = .75*Bx + .25*(x1 + dt*k2[0]), .75*By + .25*(y1 + dt*k2[1])
        k3 = f(x2, y2); Bx, By = Bx/3 + 2/3*(x2 + dt*k3[0]), By/3 + 2/3*(y2 + dt*k3[1])
    return Bx, By


def curl(Az, dx):
    a = POLY_A
    return (sum(a[k]*(sh(Az, k - 1, 1) - sh(Az, k - 1, 0)) for k in range(4))/dx,
            -sum(a[k]*(sh(Az, 1, k - 1) - sh(Az, 0, k - 1)) for k in range(4))/dx)


def smooth_ic(N):
    dx = 1/N; xe = np.arange(N)*dx
    X, Y = np.meshgrid(xe, xe, indexing="ij")
    Az = np.sin(2*np.pi*X)*np.cos(2*np.pi*Y)/(2*np.pi) + 0.3*np.sin(2*np.pi*(2*X + 3*Y) + 0.7)/(2*np.pi)
    return curl(Az, dx), dx


def loop_ic(Nx, Ny):
    dx = 2/Nx; xc = -1 + np.arange(Nx)*dx; yc = -0.5 + np.arange(Ny)*dx
    X, Y = np.meshgrid(xc, yc, indexing="ij")
    return curl(np.maximum(0.3 - np.hypot(X, Y), 0), dx), dx


def gp_corner_weights(lines, nug):
    # 2D GP (separable SE, ell/dx = 6) for the corner value at (0,0) from x faces on the lines x = m (m in lines)
    # with rows r = -2..1, and y faces on the lines y = n with columns k = -2..1. Noise variance nug on every datum.
    h, l = mp.mpf(1), mp.mpf(6)
    data, keys = [], []
    for mm in lines:
        for r in (-2, -1, 0, 1):
            data.append((False, True, mp.mpf(mm), mp.mpf(r) + mp.mpf(1)/2)); keys.append(("x", (mm, r)))
    for n in lines:
        for k in (-2, -1, 0, 1):
            data.append((True, False, mp.mpf(k) + mp.mpf(1)/2, mp.mpf(n))); keys.append(("y", (k, n)))
    wv = dg.gp_weights((False, False, 0, 0), data, h, l, nugget=nug)
    wx = {key: v for (t, key), v in zip(keys, wv) if t == "x"}
    wy = {key: v for (t, key), v in zip(keys, wv) if t == "y"}
    return wx, wy


if __name__ == "__main__":
    print("(1) max |corner divergence| * dx / max|B| at t = 2 (dimensionless: 1 means a full jump per cell)")
    for scheme in ("raw", "CT4"):
        row = []
        for N in (32, 64, 128):
            (Bx0, By0), dx = smooth_ic(N)
            Bx, By = run(Bx0, By0, 1.0, 0.5, dx, 2.0, scheme)
            row.append(np.abs(corner_div(Bx, By, POLY_A, dx, dx)).max()*dx/np.hypot(Bx0, By0).max())
        rates = np.log2(np.array(row[:-1])/np.array(row[1:]))
        print(f"  smooth field, {scheme:4s}: N=32,64,128 -> " + "  ".join(f"{v:.1e}" for v in row) + "   rates " + " ".join(f"{r:.1f}" for r in rates))
    for scheme in ("raw", "CT4"):
        row = []
        for Nx, Ny in ((128, 64), (256, 128)):
            (Bx0, By0), dx = loop_ic(Nx, Ny)
            Bx, By = run(Bx0, By0, 2.0, 1.0, dx, 2.0, scheme)
            row.append(np.abs(corner_div(Bx, By, POLY_A, dx, dx)).max()*dx/np.hypot(Bx0, By0).max())
        print(f"  field loop,   {scheme:4s}: 128x64, 256x128 -> " + "  ".join(f"{v:.1e}" for v in row))

    print("\n(2) step 1 as a 2D GP regression (current step 2), smooth L1 error at N = 32, 64, 128 and field loop 256x128")
    cases = [("current step 1 (8-face cross)", None),
             ("GP, 3 lines each way (24 faces), no noise", ((-1, 0, 1), 0.0)),
             ("GP, 3 lines each way, noise 1e-6", ((-1, 0, 1), 1e-6)),
             ("GP, 3 lines each way, noise 1e-3", ((-1, 0, 1), 1e-3))]
    for name, spec in cases:
        if spec is None:
            scheme, wts = "CT4", None
        else:
            scheme, wts = "GP", gp_corner_weights(*spec)
            big = max(max(abs(v) for v in wts[0].values()), max(abs(v) for v in wts[1].values()))
        errs = []
        for N in (32, 64, 128):
            (Bx0, By0), dx = smooth_ic(N)
            Bx, By = run(Bx0, By0, 1.0, 0.5, dx, 2.0, scheme, wts, cfl=0.4*(16/N)**(1/3))
            errs.append(np.hypot(Bx - Bx0, By - By0).mean())
        (Bx0, By0), dx = loop_ic(256, 128)
        Bx, By = run(Bx0, By0, 2.0, 1.0, dx, 2.0, scheme, wts)
        extra = "" if spec is None else f"   largest |weight| {big:.3g}"
        print(f"  {name:42s} smooth " + " ".join(f"{e:.2e}" for e in errs) +
              f"  | loop L1 {np.hypot(Bx - Bx0, By - By0).mean():.4f} peak {np.hypot(Bx, By).max():.3f}"
              f"  D drift {np.abs(corner_div(Bx, By, POLY_A, dx, dx) - corner_div(Bx0, By0, POLY_A, dx, dx)).max():.0e}{extra}")

    print("\n(3) Kronecker check: 2D GP interpolation from a 6x6 tensor grid of corner values, target = average over")
    print("    the face between corners (0,0) and (1,0). Weight on corners off that line:")
    h, l = mp.mpf(1), mp.mpf(6)
    pts = [(False, False, mp.mpf(a), mp.mpf(b)) for a in range(-2, 4) for b in range(-2, 4)]
    wv = dg.gp_weights((True, False, mp.mpf(1)/2, 0), pts, h, l)
    off = max(abs(v) for p, v in zip(pts, wv) if p[3] != 0)
    on = [round(v*24, 4) for p, v in zip(pts, wv) if p[3] == 0]
    print(f"    max |weight off the line| = {off:.1e};  weights on the line x 24 = {on}")
    print(f"    1D GP face-to-cell weights x 24 (4 points): {np.round(gp_face_to_cell(h, l)*24, 4)}")

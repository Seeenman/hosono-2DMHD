# Controlled comparison: only step 1 changes (step 2 = polynomial A everywhere)
import sys
sys.path.insert(0, "/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts")
import numpy as np
import mpmath as mp
from ct4 import sh, corner_div, POLY_W, POLY_A
import direct_gp as dg
import global_gp as gg

mp.mp.dps = 60


def corner_weights(lines, h, l):
    data, keys = [], []
    for mm in lines:
        for r in (-2, -1, 0, 1):
            data.append((False, True, mp.mpf(mm)*h, (mp.mpf(r) + mp.mpf(1)/2)*h)); keys.append(("x", (mm, r)))
    for n in lines:
        for k in (-2, -1, 0, 1):
            data.append((True, False, (mp.mpf(k) + mp.mpf(1)/2)*h, mp.mpf(n)*h)); keys.append(("y", (k, n)))
    wv = dg.gp_weights((False, False, 0, 0), data, h, l)
    return ({key: v for (t, key), v in zip(keys, wv) if t == "x"}, {key: v for (t, key), v in zip(keys, wv) if t == "y"})


def poly_cross():
    return ({(0, r): POLY_W[r + 2]/2 for r in (-2, -1, 0, 1)}, {(k, 0): POLY_W[k + 2]/2 for k in (-2, -1, 0, 1)})


def apply(Ex, Ey, wts):
    wx, wy = wts
    return sum(v*sh(Ex, mm, r) for (mm, r), v in wx.items()) + sum(v*sh(Ey, k, n) for (k, n), v in wy.items())


# 1. corner value alone, from exact face averages of a smooth Ez (as in the order figure)
kx, ky = 2*np.pi, 4*np.pi
X1 = lambda x: np.sin(kx*x + 1.0); Y1 = lambda y: np.cos(ky*y + 0.3)
sinc = lambda z: np.sinc(z/np.pi)
print("1. corner value from exact face averages, max error (ell fixed = 0.25 for the GP rows)")
specs = [("polynomial, 8-face cross", "poly"), ("GP, 8-face cross", (0,)), ("GP, 24 faces (3 lines each way)", (-1, 0, 1)),
         ("GP, 40 faces (5 lines each way)", (-2, -1, 0, 1, 2))]
for name, spec in specs:
    errs = []
    for N in (16, 32, 64, 128, 256):
        hh = 1/N; xc = (np.arange(N) + .5)*hh; xe = np.arange(N)*hh
        Ex = np.outer(X1(xe), Y1(xc)*sinc(ky*hh/2)); Ey = np.outer(X1(xc)*sinc(kx*hh/2), Y1(xe))
        wts = poly_cross() if spec == "poly" else corner_weights(spec, mp.mpf(hh), mp.mpf(0.25))
        errs.append(np.abs(apply(Ex, Ey, wts) - np.outer(X1(xe), Y1(xe))).max())
    e = np.array(errs)
    print(f"  {name:34s} " + " ".join(f"{x:.1e}" for x in e) + "   rates " + " ".join(f"{r:.2f}" for r in np.log2(e[:-1]/e[1:])))


# 2. whole linear model, step 1 varied, ell/dx = 6 for GP (the code's default)
def rhs(Bx, By, u, w, dx, wts):
    Ex, Ey = gg.fluxes(Bx, By, u, w, 5)
    c = apply(Ex, Ey, wts)
    G = sum(POLY_A[k]*sh(c, k - 1, 0) for k in range(4)); E = sum(POLY_A[k]*sh(c, 0, k - 1) for k in range(4))
    return -(sh(G, 0, 1) - G)/dx, (sh(E, 1, 0) - E)/dx


def run(Bx, By, u, w, dx, tmax, wts, cfl=0.4):
    dt0 = cfl*dx/(abs(u) + abs(w)); n = int(np.ceil(tmax/dt0)); dt = tmax/n
    f = lambda a, b: rhs(a, b, u, w, dx, wts)
    for _ in range(n):
        k1 = f(Bx, By); x1, y1 = Bx + dt*k1[0], By + dt*k1[1]
        k2 = f(x1, y1); x2, y2 = .75*Bx + .25*(x1 + dt*k2[0]), .75*By + .25*(y1 + dt*k2[1])
        k3 = f(x2, y2); Bx, By = Bx/3 + 2/3*(x2 + dt*k3[0]), By/3 + 2/3*(y2 + dt*k3[1])
    return Bx, By


print("\n2. whole linear model, only step 1 varied (GP at ell/dx = 6)")
one, six = mp.mpf(1), mp.mpf(6)
for name, wts in [("polynomial, 8-face cross", poly_cross()), ("GP, 8-face cross (the code now)", corner_weights((0,), one, six)),
                  ("GP, 24 faces", corner_weights((-1, 0, 1), one, six))]:
    errs = []
    for N in (32, 64, 128):
        (Bx0, By0), dx = gg.smooth_ic(N)
        Bx, By = run(Bx0, By0, 1.0, 0.5, dx, 2.0, wts, cfl=0.4*(16/N)**(1/3))
        errs.append(np.hypot(Bx - Bx0, By - By0).mean())
    out = []
    for Nx, Ny in ((128, 64), (256, 128)):
        (Bx0, By0), dx = gg.loop_ic(Nx, Ny)
        Bx, By = run(Bx0, By0, 2.0, 1.0, dx, 2.0, wts)
        out.append(f"L1 {np.hypot(Bx - Bx0, By - By0).mean():.4f} peak {np.hypot(Bx, By).max():.3f}")
    print(f"  {name:32s} smooth " + " ".join(f"{e:.2e}" for e in errs) + "  | loop 128x64 " + out[0] + " | 256x128 " + out[1])

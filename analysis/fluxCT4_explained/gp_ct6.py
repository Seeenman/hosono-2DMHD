# 6th-order CT: step 1 = 2D GP fit of the corner value from 24 faces, step 2 = 6-corner window of the same GP field
import sys
sys.path.insert(0, "/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts")
import numpy as np
import mpmath as mp
from ct4 import sh, POLY_W, POLY_A
import direct_gp as dg
import upwind_ct as m
import gp24_clean as gc

mp.mp.dps = 60


def line_avg_weights(npts, h, l):
    # average over the face between corners 0 and 1 (centered at h/2) from npts corner values on the line
    off = npts//2 - 1
    pts = [(False, False, mp.mpf(k - off)*h, 0) for k in range(npts)]
    return np.array(dg.gp_weights((True, False, h/2, 0), pts, h, l))


def poly_line_avg(npts):
    # polynomial limit: exact for polynomials of degree npts-1 (symmetric about h/2)
    off = npts//2 - 1
    c = np.array([k - off - 0.5 for k in range(npts)])       # corner positions relative to the face center
    M = np.array([c**p for p in range(npts)])
    rhs = np.array([0.5**p/(p + 1) if p % 2 == 0 else 0 for p in range(npts)])*2**0  # avg of x^p over [-1/2,1/2]
    rhs = np.array([(0.5**(p + 1) - (-0.5)**(p + 1))/(p + 1) for p in range(npts)])
    return np.linalg.solve(M, rhs)


def step2(c, A):
    n = len(A); off = n//2 - 1
    G = sum(A[k]*sh(c, k - off, 0) for k in range(n))       # y faces: corners along x
    E = sum(A[k]*sh(c, 0, k - off) for k in range(n))       # x faces: corners along y
    return E, G


def corner_div_n(Bx, By, A, dx, dy):
    n = len(A); off = n//2       # rows j-off .. j+off-1 around the corner (i-1/2, j-1/2)
    return (sum(A[k]*(sh(Bx, 0, k - off) - sh(Bx, -1, k - off)) for k in range(n))/dx
            + sum(A[k]*(sh(By, k - off, 0) - sh(By, k - off, -1)) for k in range(n))/dy)


if __name__ == "__main__":
    print("6-corner line-average weights x 480: polynomial", np.round(poly_line_avg(6)*480, 3),
          "  GP ell/dx=6", np.round(line_avg_weights(6, mp.mpf(1), mp.mpf(6))*480, 3))

    # 1. operator order: exact face averages -> corners (24-face GP) -> face averages (6-point)
    kx, ky = 2*np.pi, 4*np.pi
    X1 = lambda x: np.sin(kx*x + 1.0); Y1 = lambda y: np.cos(ky*y + 0.3)
    sinc = lambda z: np.sinc(z/np.pi)
    print("\n1. both steps on exact face averages of a smooth Ez, max error of the new face averages (ell = 0.25 fixed)")
    for name, lines, npts in [("8-face cross + 4-point step 2 (now)", (0,), 4), ("24 faces + 6-point step 2", (-1, 0, 1), 6),
                              ("40 faces + 8-point step 2", (-2, -1, 0, 1, 2), 8)]:
        errs = []
        for N in (16, 32, 64, 128):
            hh = 1/N; xc = (np.arange(N) + .5)*hh; xe = np.arange(N)*hh
            Ex = np.outer(X1(xe), Y1(xc)*sinc(ky*hh/2)); Ey = np.outer(X1(xc)*sinc(kx*hh/2), Y1(xe))
            H, L = mp.mpf(hh), mp.mpf(0.25)
            c = gc.apply(Ex, Ey, gc.corner_weights(lines, H, L))
            E, G = step2(c, line_avg_weights(npts, H, L))
            errs.append(max(np.abs(E - Ex).max(), np.abs(G - Ey).max()))
        e = np.array(errs)
        print(f"  {name:36s} " + " ".join(f"{x:.1e}" for x in e) + "   rates " + " ".join(f"{r:.2f}" for r in np.log2(e[:-1]/e[1:])))

    # 2. the wider divergence is preserved exactly for arbitrary raw fluxes
    rng = np.random.default_rng(3)
    N, dx, dt = 32, 1/32, 0.002
    w24 = gc.corner_weights((-1, 0, 1), mp.mpf(1), mp.mpf(6)); A6 = line_avg_weights(6, mp.mpf(1), mp.mpf(6))
    Bx, By = rng.normal(size=(N, N)), rng.normal(size=(N, N)); D0 = corner_div_n(Bx, By, A6, dx, dx)
    for _ in range(10):
        Ex, Ey = rng.normal(size=(N, N)), rng.normal(size=(N, N))
        E, G = step2(gc.apply(Ex, Ey, w24), A6)
        Bx = Bx - dt/dx*(sh(G, 0, 1) - G); By = By + dt/dx*(sh(E, 1, 0) - E)
    print(f"\n2. 6-point corner divergence after 10 random updates: relative change "
          f"{np.abs(corner_div_n(Bx, By, A6, dx, dx) - D0).max()/np.abs(D0).max():.1e}")

    # 3. whole linear model with 7th-order reconstruction, smooth field, dt ~ dx^2
    def rhs(Bx, By, u, w, dx, wts, A):
        BxL, BxR = m.recon(Bx, 0, 7); ByL, ByR = m.recon(By, 0, 7)
        c, d = m.hll(u, w, BxL, BxR, ByL, ByR); Ex = -(c + d)
        BxL, BxR = m.recon(Bx, 1, 7); ByL, ByR = m.recon(By, 1, 7)
        c, d = m.hll(w, u, ByL, ByR, BxL, BxR); Ey = c + d
        E, G = step2(gc.apply(Ex, Ey, wts), A)
        return -(sh(G, 0, 1) - G)/dx, (sh(E, 1, 0) - E)/dx

    def run(Bx, By, u, w, dx, tmax, wts, A, cfl):
        dt0 = cfl*dx/(abs(u) + abs(w)); n = int(np.ceil(tmax/dt0)); dt = tmax/n
        f = lambda a, b: rhs(a, b, u, w, dx, wts, A)
        for _ in range(n):
            k1 = f(Bx, By); x1, y1 = Bx + dt*k1[0], By + dt*k1[1]
            k2 = f(x1, y1); x2, y2 = .75*Bx + .25*(x1 + dt*k2[0]), .75*By + .25*(y1 + dt*k2[1])
            k3 = f(x2, y2); Bx, By = Bx/3 + 2/3*(x2 + dt*k3[0]), By/3 + 2/3*(y2 + dt*k3[1])
        return Bx, By

    def curl_n(Az, A, dx):
        n = len(A); off = n//2 - 1
        return (sum(A[k]*(sh(Az, k - off, 1) - sh(Az, k - off, 0)) for k in range(n))/dx,
                -sum(A[k]*(sh(Az, 1, k - off) - sh(Az, 0, k - off)) for k in range(n))/dx)

    print("\n3. whole linear model, 7th-order reconstruction, HLL, smooth field, ell = 0.25 fixed, dt ~ dx^2")
    for name, lines, npts in [("CT4: 8-face cross + 4-point step 2", (0,), 4), ("CT6: 24 faces + 6-point step 2", (-1, 0, 1), 6)]:
        errs = []
        for N in (16, 32, 64, 128):
            dx = 1/N; xe = np.arange(N)*dx
            X, Y = np.meshgrid(xe, xe, indexing="ij")
            Az = np.sin(2*np.pi*X)*np.cos(2*np.pi*Y)/(2*np.pi) + 0.3*np.sin(2*np.pi*(2*X + 3*Y) + 0.7)/(2*np.pi)
            H, L = mp.mpf(dx), mp.mpf(0.25)
            wts, A = gc.corner_weights(lines, H, L), line_avg_weights(npts, H, L)
            Bx0, By0 = curl_n(Az, A, dx)
            Bx, By = run(Bx0, By0, 1.0, 0.5, dx, 2.0, wts, A, cfl=0.4*(16/N))
            errs.append(np.hypot(Bx - Bx0, By - By0).mean())
        e = np.array(errs)
        print(f"  {name:36s} " + " ".join(f"{x:.2e}" for x in e) + "   rates " + " ".join(f"{r:.2f}" for r in np.log2(e[:-1]/e[1:])))

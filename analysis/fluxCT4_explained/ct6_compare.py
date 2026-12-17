import sys, io, contextlib
sys.path.insert(0, "/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts")
with contextlib.redirect_stdout(io.StringIO()):
    import gp_ct6 as g6          # importing pulls in modules that print their own tests
    import gp24_clean as gc
import numpy as np
import mpmath as mp
from ct4 import sh
import direct_gp as dg
import upwind_ct as m

mp.mp.dps = 60


def face_weights(xfaces, yfaces, h, l):
    # xfaces: list of (m, r) = x face on line x = m*h, centered at y = (r + 1/2)h; yfaces: (k, n) = y face centered at x = (k+1/2)h on line y = n*h
    data = [(False, True, mp.mpf(mm)*h, (mp.mpf(r) + mp.mpf(1)/2)*h) for mm, r in xfaces] + \
           [(True, False, (mp.mpf(k) + mp.mpf(1)/2)*h, mp.mpf(n)*h) for k, n in yfaces]
    wv = dg.gp_weights((False, False, 0, 0), data, h, l)
    return dict(zip(xfaces, wv[:len(xfaces)])), dict(zip(yfaces, wv[len(xfaces):]))


sets = {"24 faces (3 lines x 4)": ([(mm, r) for mm in (-1, 0, 1) for r in (-2, -1, 0, 1)], [(k, n) for n in (-1, 0, 1) for k in (-2, -1, 0, 1)]),
        "12-face wide cross (1 line x 6)": ([(0, r) for r in range(-3, 3)], [(k, 0) for k in range(-3, 3)])}

kx, ky = 2*np.pi, 4*np.pi
X1 = lambda x: np.sin(kx*x + 1.0); Y1 = lambda y: np.cos(ky*y + 0.3)
sinc = lambda z: np.sinc(z/np.pi)
print("corner value from exact face averages (ell = 0.25 fixed), max error")
for name, (xf, yf) in sets.items():
    errs = []
    for N in (16, 32, 64, 128):
        hh = 1/N; xc = (np.arange(N) + .5)*hh; xe = np.arange(N)*hh
        Ex = np.outer(X1(xe), Y1(xc)*sinc(ky*hh/2)); Ey = np.outer(X1(xc)*sinc(kx*hh/2), Y1(xe))
        c = gc.apply(Ex, Ey, face_weights(xf, yf, mp.mpf(hh), mp.mpf(0.25)))
        errs.append(np.abs(c - np.outer(X1(xe), Y1(xe))).max())
    e = np.array(errs)
    print(f"  {name:32s} " + " ".join(f"{x:.1e}" for x in e) + "   rates " + " ".join(f"{r:.2f}" for r in np.log2(e[:-1]/e[1:])))


def rhs(Bx, By, u, w, dx, wts, A, order=7):
    BxL, BxR = m.recon(Bx, 0, order); ByL, ByR = m.recon(By, 0, order)
    c, d = m.hll(u, w, BxL, BxR, ByL, ByR); Ex = -(c + d)
    BxL, BxR = m.recon(Bx, 1, order); ByL, ByR = m.recon(By, 1, order)
    c, d = m.hll(w, u, ByL, ByR, BxL, BxR); Ey = c + d
    E, G = g6.step2(gc.apply(Ex, Ey, wts), A)
    return -(sh(G, 0, 1) - G)/dx, (sh(E, 1, 0) - E)/dx


def growth(wts, A, N=64):
    d = np.zeros((N, N)); d[0, 0] = 1; z = np.zeros((N, N))
    rxx, ryx = rhs(d, z, 2.0, 1.0, 1.0, wts, A); rxy, ryy = rhs(z, d, 2.0, 1.0, 1.0, wts, A)
    S = np.empty((N, N, 2, 2), complex)
    S[..., 0, 0], S[..., 1, 0], S[..., 0, 1], S[..., 1, 1] = map(np.fft.fft2, (rxx, ryx, rxy, ryy))
    return np.linalg.eigvals(S).real.max()


def run(Bx, By, u, w, dx, tmax, wts, A, cfl=0.4):
    dt0 = cfl*dx/(abs(u) + abs(w)); n = int(np.ceil(tmax/dt0)); dt = tmax/n
    f = lambda a, b: rhs(a, b, u, w, dx, wts, A)
    for _ in range(n):
        k1 = f(Bx, By); x1, y1 = Bx + dt*k1[0], By + dt*k1[1]
        k2 = f(x1, y1); x2, y2 = .75*Bx + .25*(x1 + dt*k2[0]), .75*By + .25*(y1 + dt*k2[1])
        k3 = f(x2, y2); Bx, By = Bx/3 + 2/3*(x2 + dt*k3[0]), By/3 + 2/3*(y2 + dt*k3[1])
    return Bx, By


one, six = mp.mpf(1), mp.mpf(6)
A4, A6 = g6.line_avg_weights(4, one, six), g6.line_avg_weights(6, one, six)
cases = [("CT4 now: GP 8-face cross + 4-point", face_weights([(0, r) for r in (-2, -1, 0, 1)], [(k, 0) for k in (-2, -1, 0, 1)], one, six), A4),
         ("CT6: GP 24 faces + 6-point", face_weights(*sets["24 faces (3 lines x 4)"], one, six), A6),
         ("CT6: GP 12-face wide cross + 6-point", face_weights(*sets["12-face wide cross (1 line x 6)"], one, six), A6)]
print("\nv = (2, 1), 7th-order reconstruction, HLL, GP weights at ell/dx = 6")
for name, wts, A in cases:
    g = growth(wts, A)
    Nx, Ny = 256, 128; dx = 2/Nx
    xc = -1 + np.arange(Nx)*dx; yc = -0.5 + np.arange(Ny)*dx
    X, Y = np.meshgrid(xc, yc, indexing="ij")
    Az = np.maximum(0.3 - np.hypot(X, Y), 0)
    n = len(A); off = n//2 - 1
    Bx0 = sum(A[k]*(sh(Az, k - off, 1) - sh(Az, k - off, 0)) for k in range(n))/dx
    By0 = -sum(A[k]*(sh(Az, 1, k - off) - sh(Az, 0, k - off)) for k in range(n))/dx
    D0 = g6.corner_div_n(Bx0, By0, A, dx, dx); E0 = (Bx0**2 + By0**2).sum()
    Bx, By = run(Bx0, By0, 2.0, 1.0, dx, 2.0, wts, A)
    print(f"  {name:38s} max Re(lambda)*dx {g:+.4f} | field loop 256x128: L1 {np.hypot(Bx - Bx0, By - By0).mean():.4f}"
          f" peak {np.hypot(Bx, By).max():.3f} energy {(Bx**2 + By**2).sum()/E0:.4f}"
          f" D drift {np.abs(g6.corner_div_n(Bx, By, A, dx, dx) - D0).max():.0e}")

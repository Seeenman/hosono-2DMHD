import sys
sys.path.insert(0, "/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts")
import numpy as np
from ct4 import sh, corner_div, POLY_W, POLY_A
import upwind_ct as m
import global_gp as gg


def rhs_up(Bx, By, u, w, dx, wts):
    # GP regression on the central parts, dissipative parts added in full through the 8-face cross
    BxL, BxR = m.recon(Bx, 0, 5); ByL, ByR = m.recon(By, 0, 5)
    c, d = m.hll(u, w, BxL, BxR, ByL, ByR); Exc, Exd = -c, -d
    BxL, BxR = m.recon(Bx, 1, 5); ByL, ByR = m.recon(By, 1, 5)
    Eyc, Eyd = m.hll(w, u, ByL, ByR, BxL, BxR)
    wx, wy = wts
    cc = sum(v*sh(Exc, mm, r) for (mm, r), v in wx.items()) + sum(v*sh(Eyc, k, n) for (k, n), v in wy.items())
    cc = cc + sum(POLY_W[k]*sh(Exd, 0, k - 2) for k in range(4)) + sum(POLY_W[k]*sh(Eyd, k - 2, 0) for k in range(4))
    G = sum(POLY_A[k]*sh(cc, k - 1, 0) for k in range(4)); E = sum(POLY_A[k]*sh(cc, 0, k - 1) for k in range(4))
    return -(sh(G, 0, 1) - G)/dx, (sh(E, 1, 0) - E)/dx


def growth(f, N=64):
    d = np.zeros((N, N)); d[0, 0] = 1; z = np.zeros((N, N))
    rxx, ryx = f(d, z); rxy, ryy = f(z, d)
    S = np.empty((N, N, 2, 2), complex)
    S[..., 0, 0], S[..., 1, 0], S[..., 0, 1], S[..., 1, 1] = map(np.fft.fft2, (rxx, ryx, rxy, ryy))
    return np.linalg.eigvals(S).real.max()


w24 = gg.gp_corner_weights((-1, 0, 1), 0.0)
w24n = gg.gp_corner_weights((-1, 0, 1), 1e-6)
for name, f in [("current step 1", lambda a, b: gg.rhs(a, b, 2.0, 1.0, 1.0, "CT4")),
                ("GP 24 faces, no noise", lambda a, b: gg.rhs(a, b, 2.0, 1.0, 1.0, "GP", w24)),
                ("GP 24 faces, noise 1e-6", lambda a, b: gg.rhs(a, b, 2.0, 1.0, 1.0, "GP", w24n)),
                ("GP 24 faces + upwind dissipation", lambda a, b: rhs_up(a, b, 2.0, 1.0, 1.0, w24)),
                ("raw fluxes (no correction)", lambda a, b: gg.rhs(a, b, 2.0, 1.0, 1.0, "raw"))]:
    print(f"  {name:34s} max Re(lambda)*dx over all modes, v = (2,1): {growth(f):+.4f}")

print("\n  x-face weights (line x = m, rows r), GP 24 faces, no noise:")
for mm in (-1, 0, 1):
    print(f"    m = {mm:+d}: " + "  ".join(f"{w24[0][(mm, r)]:+.4f}" for r in (-2, -1, 0, 1)))
print(f"  sum of x-face weights {sum(w24[0].values()):.4f}, y-face weights {sum(w24[1].values()):.4f}")

# field loop with GP 24 + upwind, and energy ratios
for Nx, Ny in ((128, 64), (256, 128)):
    (Bx0, By0), dx = gg.loop_ic(Nx, Ny); E0 = (Bx0**2 + By0**2).sum()
    for name, kind in [("current", "CT4"), ("GP 24", "GP"), ("GP 24 + upwind", "UP")]:
        if kind == "UP":
            dt0 = 0.4*dx/3; n = int(np.ceil(2/dt0)); dt = 2/n; Bx, By = Bx0, By0
            f = lambda a, b: rhs_up(a, b, 2.0, 1.0, dx, w24)
            for _ in range(n):
                k1 = f(Bx, By); x1, y1 = Bx + dt*k1[0], By + dt*k1[1]
                k2 = f(x1, y1); x2, y2 = .75*Bx + .25*(x1 + dt*k2[0]), .75*By + .25*(y1 + dt*k2[1])
                k3 = f(x2, y2); Bx, By = Bx/3 + 2/3*(x2 + dt*k3[0]), By/3 + 2/3*(y2 + dt*k3[1])
        else:
            Bx, By = gg.run(Bx0, By0, 2.0, 1.0, dx, 2.0, kind, w24 if kind == "GP" else None)
        print(f"  field loop {Nx}x{Ny} {name:15s} L1 {np.hypot(Bx - Bx0, By - By0).mean():.4f}  peak {np.hypot(Bx, By).max():.3f}"
              f"  energy {(Bx**2 + By**2).sum()/E0:.4f}  D drift {np.abs(corner_div(Bx, By, POLY_A, dx, dx) - corner_div(Bx0, By0, POLY_A, dx, dx)).max():.0e}")

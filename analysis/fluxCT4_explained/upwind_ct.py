# Linear model of the flux-CT4 update of B for passive advection by a constant velocity (u, w):
# raw fluxes from an upwind (contact) Riemann flux split into central + dissipative parts,
# step 1 either the current mean or the upwinded corner value, step 2 fixed.
import sys
sys.path.insert(0, "/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts")
import numpy as np
from ct4 import sh, corner_div, POLY_W, POLY_A

W2 = np.array([0, 0.5, 0.5, 0])


def recon(q, ax, order):
    # left and right states at the face between cells k-1 and k along axis ax (face index k)
    e = [0, 0]
    def s(o):
        d = [0, 0]; d[ax] = o
        return sh(q, *d)
    if order == 1:
        return s(-1), s(0)
    if order == 7:
        L = (-3*s(-4) + 25*s(-3) - 101*s(-2) + 319*s(-1) + 214*s(0) - 38*s(1) + 4*s(2))/420
        R = (4*s(-3) - 38*s(-2) + 214*s(-1) + 319*s(0) - 101*s(1) + 25*s(2) - 3*s(3))/420
        return L, R
    L = (2*s(-3) - 13*s(-2) + 47*s(-1) + 27*s(0) - 3*s(1))/60
    R = (-3*s(-2) + 27*s(-1) + 47*s(0) - 13*s(1) + 2*s(2))/60
    return L, R


CS = np.sqrt(5/3)     # sound speed of the field loop (rho = p = 1, gamma = 5/3); B is passive


def hll(un, ut, BnL, BnR, BtL, BtR):
    # HLL flux of the transverse component Bt for normal velocity un and transverse velocity ut,
    # with signal speeds un -/+ CS. Physical flux un*Bt - ut*Bn. Returns (central, dissipative) parts.
    FL, FR = un*BtL - ut*BnL, un*BtR - ut*BnR
    cen = 0.5*(FL + FR)
    SL, SR = un - CS, un + CS
    if SL >= 0:
        F = FL
    elif SR <= 0:
        F = FR
    else:
        F = (SR*FL - SL*FR + SL*SR*(BtR - BtL))/(SR - SL)
    return cen, F - cen


def rhs(Bx, By, u, w, dx, dy, order, variant):
    # x faces: Ez estimate = -F^x(B_y);  y faces: Ez estimate = G^y(B_x)
    BxL, BxR = recon(Bx, 0, order); ByL, ByR = recon(By, 0, order)
    c, d = hll(u, w, BxL, BxR, ByL, ByR)
    Ex_c, Ex_d = -c, -d
    BxL, BxR = recon(Bx, 1, order); ByL, ByR = recon(By, 1, order)
    Ey_c, Ey_d = hll(w, u, ByL, ByR, BxL, BxR)

    def corner(Ex, Ey, W):
        return sum(W[k]*sh(Ex, 0, k - 2) for k in range(4)) + sum(W[k]*sh(Ey, k - 2, 0) for k in range(4))

    if variant == "mean":
        c = 0.5*corner(Ex_c + Ex_d, Ey_c + Ey_d, POLY_W)
    elif variant == "upwind":
        c = 0.5*corner(Ex_c, Ey_c, POLY_W) + corner(Ex_d, Ey_d, POLY_W)
    elif variant == "upwind, 2-point W":
        c = 0.5*corner(Ex_c, Ey_c, W2) + corner(Ex_d, Ey_d, W2)
    A = POLY_A
    G = sum(A[k]*sh(c, k - 1, 0) for k in range(4))      # Ez averaged over y faces
    E = sum(A[k]*sh(c, 0, k - 1) for k in range(4))      # Ez averaged over x faces
    return -(sh(G, 0, 1) - G)/dy, (sh(E, 1, 0) - E)/dx


def run(Bx, By, u, w, dx, dy, tmax, order, variant, cfl=0.4):
    dt0 = cfl/(abs(u)/dx + abs(w)/dy)
    n = int(np.ceil(tmax/dt0)); dt = tmax/n
    for _ in range(n):
        k1 = rhs(Bx, By, u, w, dx, dy, order, variant)
        x1, y1 = Bx + dt*k1[0], By + dt*k1[1]
        k2 = rhs(x1, y1, u, w, dx, dy, order, variant)
        x2, y2 = 0.75*Bx + 0.25*(x1 + dt*k2[0]), 0.75*By + 0.25*(y1 + dt*k2[1])
        k3 = rhs(x2, y2, u, w, dx, dy, order, variant)
        Bx, By = Bx/3 + 2/3*(x2 + dt*k3[0]), By/3 + 2/3*(y2 + dt*k3[1])
    return Bx, By


if __name__ == "__main__":
    variants = {1: ["mean", "upwind", "upwind, 2-point W"], 5: ["mean", "upwind"]}

    print("A. Plane-parallel square wave in By(x), v = (1, 0), 64 cells, one period")
    N = 64; dx = 1/N
    x = (np.arange(N) + 0.5)*dx
    By0 = np.tile(((x >= 0.25) & (x < 0.75)).astype(float)[:, None], (1, 4)); Bx0 = np.zeros_like(By0)
    for order in (1, 5):
        for v in variants[order]:
            Bx, By = run(Bx0, By0, 1.0, 0.0, dx, dx, 1.0, order, v)
            print(f"  order {order}  {v:18s} max By {By.max():.4f}  min By {By.min():+.4f}  L1 {np.abs(By - By0).mean():.4f}")
    # exact first-order upwind for reference
    B = By0[:, 0].copy(); dt = 0.4*dx; n = int(np.ceil(1/dt)); dt = 1/n
    for _ in range(n):
        def k(q):
            c_, d_ = hll(1.0, 0.0, 0*q, 0*q, np.roll(q, 1), q)
            F = c_ + d_
            return -(np.roll(F, -1) - F)/dx
        a1 = B + dt*k(B); a2 = 0.75*B + 0.25*(a1 + dt*k(a1)); B = B/3 + 2/3*(a2 + dt*k(a2))
    print(f"  1D first-order HLL (reference)       max By {B.max():.4f}  min By {B.min():+.4f}  L1 {np.abs(B - By0[:, 0]).mean():.4f}")

    print("\nB. Field loop, v = (2, 1), 128 x 64, t = 2 (two crossings), |B| = 1 inside the loop")
    Nx, Ny = 128, 64; dx = 2/Nx; dy = 1/Ny
    xc = -1 + np.arange(Nx)*dx; yc = -0.5 + np.arange(Ny)*dy           # corners x_{i-1/2}, y_{j-1/2}
    X, Y = np.meshgrid(xc, yc, indexing="ij")
    Az = np.maximum(0.3 - np.hypot(X, Y), 0)
    a = POLY_A
    Bx0 = sum(a[k]*(sh(Az, k - 1, 1) - sh(Az, k - 1, 0)) for k in range(4))/dy
    By0 = -sum(a[k]*(sh(Az, 1, k - 1) - sh(Az, 0, k - 1)) for k in range(4))/dx
    E0 = (Bx0**2 + By0**2).sum(); D0 = corner_div(Bx0, By0, a, dx, dy)
    for order in (1, 5):
        for v in variants[order]:
            Bx, By = run(Bx0, By0, 2.0, 1.0, dx, dy, 2.0, order, v)
            D = corner_div(Bx, By, a, dx, dy)
            print(f"  order {order}  {v:18s} max|D0| {np.abs(D0).max():.1e} max|B| {np.hypot(Bx, By).max():.3f}  energy ratio {(Bx**2 + By**2).sum()/E0:.3f}"
                  f"  L1 {np.hypot(Bx - Bx0, By - By0).mean():.4f}  max|D change| {np.abs(D - D0).max():.1e}")

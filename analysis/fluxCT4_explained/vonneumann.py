# Growth rate of every Fourier mode of the linear model, from its impulse response
import sys
sys.path.insert(0, "/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts")
import numpy as np
from ct4 import sh, POLY_W, POLY_A
import upwind_ct as m

W2 = np.array([0, .5, .5, 0])


def rhs(Bx, By, u, w, order, W, A, variant, flux):
    BxL, BxR = m.recon(Bx, 0, order); ByL, ByR = m.recon(By, 0, order)
    c, d = flux(u, w, BxL, BxR, ByL, ByR)
    Ex_c, Ex_d = -c, -d
    BxL, BxR = m.recon(Bx, 1, order); ByL, ByR = m.recon(By, 1, order)
    Ey_c, Ey_d = flux(w, u, ByL, ByR, BxL, BxR)
    corner = lambda Ex, Ey: sum(W[k]*sh(Ex, 0, k - 2) for k in range(4)) + sum(W[k]*sh(Ey, k - 2, 0) for k in range(4))
    if variant == "mean":
        c = 0.5*corner(Ex_c + Ex_d, Ey_c + Ey_d)
    else:
        c = 0.5*corner(Ex_c, Ey_c) + corner(Ex_d, Ey_d)
    G = sum(A[k]*sh(c, k - 1, 0) for k in range(4))
    E = sum(A[k]*sh(c, 0, k - 1) for k in range(4))
    return -(sh(G, 0, 1) - G), (sh(E, 1, 0) - E)        # times 1/dx, dx = dy = 1


def upwind_flux(un, ut, BnL, BnR, BtL, BtR):
    # fully upwind (contact) flux: the state on the upwind side of the face
    FL, FR = un*BtL - ut*BnL, un*BtR - ut*BnR
    cen = 0.5*(FL + FR)
    return cen, (FL if un >= 0 else FR) - cen


def maxgrowth(order, W, A, variant, flux, u=2.0, w=1.0, N=64):
    d = np.zeros((N, N)); d[0, 0] = 1
    z = np.zeros((N, N))
    rxx, ryx = rhs(d, z, u, w, order, W, A, variant, flux)
    rxy, ryy = rhs(z, d, u, w, order, W, A, variant, flux)
    S = np.empty((N, N, 2, 2), complex)
    S[..., 0, 0], S[..., 1, 0] = np.fft.fft2(rxx), np.fft.fft2(ryx)
    S[..., 0, 1], S[..., 1, 1] = np.fft.fft2(rxy), np.fft.fft2(ryy)
    lam = np.linalg.eigvals(S)
    i = np.unravel_index(np.argmax(lam.real), lam.shape)
    th = 2*np.pi*np.array(i[:2])/N
    th = np.where(th > np.pi, th - 2*np.pi, th)
    return lam.real.max(), th


if __name__ == "__main__":
    A2 = np.array([0, .5, .5, 0])
    print("v = (2, 1), dx = dy = 1. Max Re(lambda) over all modes (positive = growing) and the mode (theta_x, theta_y)")
    for fname, flux in [("HLL", m.hll), ("upwind", upwind_flux)]:
        for order in (1, 5):
            for name, W, A, var in [("CT2 mean", W2, A2, "mean"), ("CT2 upwind", W2, A2, "upwind"),
                                    ("CT4 mean", POLY_W, POLY_A, "mean"), ("CT4 upwind", POLY_W, POLY_A, "upwind"),
                                    ("CT4 upwind, 2-point W", W2, POLY_A, "upwind")]:
                g, th = maxgrowth(order, W, A, var, flux)
                print(f"  {fname:6s} order {order}  {name:22s} {g:+.4f}   at ({th[0]:+.2f}, {th[1]:+.2f})")

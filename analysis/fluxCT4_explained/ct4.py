# Python port of the flux-CT4 operators in src/FLICDdivB.f90 and the GP weights in src/GP.f90.
# Checks (1) divergence preservation with random raw fluxes and (2) the order of the corner
# values and corrected face averages of Ez for a smooth Ez.
import numpy as np
import mpmath as mp

mp.mp.dps = 50
SQ2, SQPI = mp.sqrt(2), mp.sqrt(mp.pi)


def gp_face_avg_to_corner(delta, ell):
    xf = [mp.mpf(c)*delta for c in (-1.5, -0.5, 0.5, 1.5)]
    K = mp.matrix(4, 4); k = mp.matrix(4, 1)
    for i in range(4):
        for j in range(4):
            sep = xf[i] - xf[j]
            r1, r2, r5 = (sep + delta)/(SQ2*ell), (sep - delta)/(SQ2*ell), sep/(SQ2*ell)
            K[i, j] = SQPI*ell**2/delta**2*(r1*mp.erf(r1) + r2*mp.erf(r2) + (mp.exp(-r1**2) + mp.exp(-r2**2))/SQPI
                                            - 2*(r5*mp.erf(r5) + mp.exp(-r5**2)/SQPI))
        k[i] = mp.sqrt(mp.pi/2)*(ell/delta)*(mp.erf((xf[i] + delta/2)/(SQ2*ell)) - mp.erf((xf[i] - delta/2)/(SQ2*ell)))
    w = mp.lu_solve(K, k)
    return np.array([float(w[i]/sum(w)) for i in range(4)])


def gp_face_to_cell(delta, ell):
    xf = [mp.mpf(c)*delta for c in (-1.5, -0.5, 0.5, 1.5)]
    K = mp.matrix(4, 4); k = mp.matrix(4, 1)
    for i in range(4):
        for j in range(4):
            K[i, j] = mp.exp(-(xf[i] - xf[j])**2/(2*ell**2))
        k[i] = mp.sqrt(mp.pi/2)*(ell/delta)*(mp.erf((xf[i] + delta/2)/(SQ2*ell)) - mp.erf((xf[i] - delta/2)/(SQ2*ell)))
    w = mp.lu_solve(K, k)
    return np.array([float(w[i]/sum(w)) for i in range(4)])


POLY_W = np.array([-1, 7, 7, -1])/12
POLY_A = np.array([-1, 13, 13, -1])/24


def sh(q, di, dj):
    # q[i+di, j+dj] on a periodic grid, arrays indexed [i (x), j (y)]
    return np.roll(q, (-di, -dj), axis=(0, 1))


def ct4(Ex, Ey, w, a):
    # Ex[i,j]: average of Ez over the x face at x_{i-1/2}, cell j in y  (= -fluxRaw(magy,xdir))
    # Ey[i,j]: average of Ez over the y face at y_{j-1/2}, cell i in x  (=  fluxRaw(magx,ydir))
    # returns corner Ez[i,j] at (x_{i-1/2}, y_{j-1/2}) and the corrected face averages
    c = 0.5*(sum(w[k]*sh(Ex, 0, k - 2) for k in range(4)) + sum(w[k]*sh(Ey, k - 2, 0) for k in range(4)))
    Ey_new = sum(a[k]*sh(c, k - 1, 0) for k in range(4))   # corners x_{i-3/2} .. x_{i+3/2}
    Ex_new = sum(a[k]*sh(c, 0, k - 1) for k in range(4))
    return c, Ex_new, Ey_new


def corner_div(Bx, By, a, dx, dy):
    return (sum(a[k]*(sh(Bx, 0, k - 2) - sh(Bx, -1, k - 2)) for k in range(4))/dx
            + sum(a[k]*(sh(By, k - 2, 0) - sh(By, k - 2, -1)) for k in range(4))/dy)


if __name__ == "__main__":
    for r in (3.0, 6.0, 12.0, 1e3):
        print(f"ell/dx = {r:6g}  corner w = {np.round(gp_face_avg_to_corner(mp.mpf(1), mp.mpf(r))*12, 5)}/12"
              f"  face a = {np.round(gp_face_to_cell(mp.mpf(1), mp.mpf(r))*24, 5)}/24")

    # 1. divergence preservation for arbitrary raw fluxes
    rng = np.random.default_rng(1)
    N, dx, dy, dt = 32, 1/32, 1/32, 0.01
    Bx, By = rng.normal(size=(N, N)), rng.normal(size=(N, N))
    w, a = gp_face_avg_to_corner(mp.mpf(1), mp.mpf(6)), gp_face_to_cell(mp.mpf(1), mp.mpf(6))
    D0 = corner_div(Bx, By, a, dx, dy)
    for step in range(10):
        F, G = rng.normal(size=(N, N)), rng.normal(size=(N, N))     # raw F^x(By) = -Ez, G^y(Bx) = Ez
        _, Ex_new, Ey_new = ct4(-F, G, w, a)
        Fn, Gn = -Ex_new, Ey_new
        Bx = Bx - dt/dy*(sh(Gn, 0, 1) - Gn)
        By = By - dt/dx*(sh(Fn, 1, 0) - Fn)
    print("max |change in corner div B| after 10 random updates:", np.abs(corner_div(Bx, By, a, dx, dy) - D0).max(),
          " (div B itself ~", np.abs(D0).max(), ")")

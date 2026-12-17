# Compare (a) a GP that predicts each corrected face flux directly from its 23 raw fluxes with
# (b) flux-CT4 and (c) a joint 2D GP for the corner value followed by the fixed step 2.
# Checks divergence preservation (random raw fluxes) and accuracy (smooth Ez).
import sys
sys.path.insert(0, "/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts")
import numpy as np
import mpmath as mp
from ct4 import sh, ct4, corner_div, gp_face_avg_to_corner, gp_face_to_cell, POLY_A

mp.mp.dps = 80
S2, SPI = mp.sqrt(2), mp.sqrt(mp.pi)


def pp(d, h, l):
    return mp.exp(-d**2/(2*l**2))


def ap(d, h, l):
    return mp.sqrt(mp.pi/2)*(l/h)*(mp.erf((d + h/2)/(S2*l)) - mp.erf((d - h/2)/(S2*l)))


def aa(d, h, l):
    r1, r2, r5 = (d + h)/(S2*l), (d - h)/(S2*l), d/(S2*l)
    return SPI*l**2/h**2*(r1*mp.erf(r1) + r2*mp.erf(r2) + (mp.exp(-r1**2) + mp.exp(-r2**2))/SPI
                          - 2*(r5*mp.erf(r5) + mp.exp(-r5**2)/SPI))


def k1(avg_f, avg_g, d, h, l):
    if avg_f and avg_g:
        return aa(d, h, l)
    if avg_f or avg_g:
        return ap(d, h, l)
    return pp(d, h, l)


def cov(f, g, h, l):
    # a functional is (avg_in_x, avg_in_y, cx, cy): a y face is averaged in x, an x face in y, a point in neither
    return k1(f[0], g[0], f[2] - g[2], h, l)*k1(f[1], g[1], f[3] - g[3], h, l)


def gp_weights(target, data, h, l, nugget=0):
    n = len(data)
    K = mp.matrix(n, n); k = mp.matrix(n, 1)
    for a in range(n):
        for b in range(n):
            K[a, b] = cov(data[a], data[b], h, l) + (nugget if a == b else 0)
        k[a] = cov(target, data[a], h, l)
    w = mp.lu_solve(K, k)
    s = sum(w)
    return [float(w[a]/s) for a in range(n)]


h = mp.mpf(1)
# (a) direct GP for the y face centered at (1/2, 0), origin at the corner (i-1/2, j-1/2)
yrow = [(True, False, mp.mpf(k) + mp.mpf(1)/2, 0) for k in range(-3, 4)]
xblk = [(False, True, mp.mpf(m), mp.mpf(r) + mp.mpf(1)/2) for m in (-1, 0, 1, 2) for r in (-2, -1, 0, 1)]
target_y = (True, False, mp.mpf(1)/2, 0)
# (c) joint GP for the corner point value from the 4 x faces and 4 y faces through it
cdata = [(False, True, 0, mp.mpf(r) + mp.mpf(1)/2) for r in (-2, -1, 0, 1)] + \
        [(True, False, mp.mpf(k) + mp.mpf(1)/2, 0) for k in (-2, -1, 0, 1)]
corner = (False, False, 0, 0)


def direct_fluxes(Ex, Ey, wd):
    wy_row, wx_blk = wd[:7], wd[7:]
    # y face (i, j-1/2): Ey[i+k, j], k=-3..3 and Ex[i+m, j+r]
    Gn = sum(wy_row[n]*sh(Ey, k, 0) for n, k in enumerate(range(-3, 4))) + \
         sum(wx_blk[4*a + b]*sh(Ex, m, r) for a, m in enumerate((-1, 0, 1, 2)) for b, r in enumerate((-2, -1, 0, 1)))
    # x face (i-1/2, j): the same weights with x and y swapped
    En = sum(wy_row[n]*sh(Ex, 0, k) for n, k in enumerate(range(-3, 4))) + \
         sum(wx_blk[4*a + b]*sh(Ey, r, m) for a, m in enumerate((-1, 0, 1, 2)) for b, r in enumerate((-2, -1, 0, 1)))
    return En, Gn          # average of Ez on x faces and on y faces


def jointcorner_fluxes(Ex, Ey, wc, a):
    c = sum(wc[n]*sh(Ex, 0, r) for n, r in enumerate((-2, -1, 0, 1))) + \
        sum(wc[4 + n]*sh(Ey, k, 0) for n, k in enumerate((-2, -1, 0, 1)))
    Gn = sum(a[k]*sh(c, k - 1, 0) for k in range(4))
    En = sum(a[k]*sh(c, 0, k - 1) for k in range(4))
    return En, Gn


def cd_div(Bx, By, dx, dy, order):
    if order == 2:
        return (sh(Bx, 1, 0) - sh(Bx, -1, 0))/(2*dx) + (sh(By, 0, 1) - sh(By, 0, -1))/(2*dy)
    d = lambda q, ax: (-sh(q, *(2*np.eye(2, dtype=int)[ax])) + 8*sh(q, *np.eye(2, dtype=int)[ax])
                       - 8*sh(q, *(-np.eye(2, dtype=int)[ax])) + sh(q, *(-2*np.eye(2, dtype=int)[ax])))/12
    return d(Bx, 0)/dx + d(By, 1)/dy


if __name__ == "__main__":
    NUG = float(sys.argv[1]) if len(sys.argv) > 1 else 0.0
    for ell in (6,):
        l = mp.mpf(ell)
        wd = gp_weights(target_y, yrow + xblk, h, l, nugget=NUG)
        wc = gp_weights(corner, cdata, h, l)
        a = gp_face_to_cell(h, l)
        print(f"\nell/dx = {ell}, nugget = {NUG}")
        print("  direct GP, y-face row  x576:", np.round(np.array(wd[:7])*576, 2), " sum", round(sum(wd[:7]), 4))
        print("  direct GP, x-face block x576:\n", np.round(np.array(wd[7:]).reshape(4, 4).T*576, 2), " sum", round(sum(wd[7:]), 4))
        print("  joint corner GP: x faces", np.round(np.array(wc[:4])*12, 3), "/12   y faces", np.round(np.array(wc[4:])*12, 3), "/12")

        rng = np.random.default_rng(2)
        N, dx, dt = 32, 1/32, 0.002
        divs = {"CT4 corner": lambda Bx, By: corner_div(Bx, By, a, dx, dx),
                "CT2 corner": lambda Bx, By: corner_div(Bx, By, np.array([0, .5, .5, 0]), dx, dx),
                "CD2 center": lambda Bx, By: cd_div(Bx, By, dx, dx, 2),
                "CD4 center": lambda Bx, By: cd_div(Bx, By, dx, dx, 4)}
        w = gp_face_avg_to_corner(h, l)
        for name, fn in [("flux-CT4", lambda Ex, Ey: ct4(Ex, Ey, w, a)[1:]),
                         ("direct GP", lambda Ex, Ey: direct_fluxes(Ex, Ey, wd)),
                         ("joint corner GP + step 2", lambda Ex, Ey: jointcorner_fluxes(Ex, Ey, wc, a))]:
            Bx, By = rng.normal(size=(N, N)), rng.normal(size=(N, N))
            D0 = {k: f(Bx, By) for k, f in divs.items()}
            for step in range(10):
                Ex, Ey = rng.normal(size=(N, N)), rng.normal(size=(N, N))
                En, Gn = fn(Ex, Ey)
                Bx = Bx - dt/dx*(sh(Gn, 0, 1) - Gn)      # dBx/dt = -(G_{j+1/2} - G_{j-1/2})/dy
                By = By + dt/dx*(sh(En, 1, 0) - En)      # dBy/dt = (E_{i+1/2} - E_{i-1/2})/dx
            ch = {k: np.abs(f(Bx, By) - D0[k]).max()/np.abs(D0[k]).max() for k, f in divs.items()}
            print(f"  {name:26s} relative change of div after 10 random updates: " +
                  ", ".join(f"{k} {v:.1e}" for k, v in ch.items()))

    # accuracy of the corrected face averages for a smooth Ez, fixed ell = 0.25
    kx, ky = 2*np.pi, 4*np.pi
    X = lambda x: np.sin(kx*x + 1.0); Y = lambda y: np.cos(ky*y + 0.3)
    sinc = lambda z: np.sinc(z/np.pi)
    print(f"\nmax error of corrected face averages, fixed ell = 0.25, nugget = {NUG}")
    for N in (16, 32, 64, 128, 256):
        hh = 1/N; xc = (np.arange(N) + .5)*hh; xe = np.arange(N)*hh
        Ex = np.outer(X(xe), Y(xc)*sinc(ky*hh/2)); Ey = np.outer(X(xc)*sinc(kx*hh/2), Y(xe))
        H, L = mp.mpf(hh), mp.mpf(0.25)
        a = gp_face_to_cell(H, L); w = gp_face_avg_to_corner(H, L)
        wd = gp_weights((True, False, H/2, 0), [(f[0], f[1], f[2]*H, f[3]*H) for f in yrow + xblk], H, L, nugget=NUG)
        wc = gp_weights(corner, [(f[0], f[1], f[2]*H, f[3]*H) for f in cdata], H, L)
        out = []
        for En, Gn in (ct4(Ex, Ey, w, a)[1:], direct_fluxes(Ex, Ey, wd), jointcorner_fluxes(Ex, Ey, wc, a)):
            out.append(max(np.abs(En - Ex).max(), np.abs(Gn - Ey).max()))
        print(f"  N={N:4d}  CT4 {out[0]:.2e}   direct GP {out[1]:.2e}   joint corner GP {out[2]:.2e}")

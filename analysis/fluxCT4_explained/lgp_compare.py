# Plain GP vs Lagrange-augmented GP (LGP) for the GPCT corner EMF reconstruction stencils.
#  1. conditioning of K and of the bordered LGP matrix, and the error of direct solves at quad
#     precision (34 digits, emulated with mpmath) against 200+ digit solves
#  2. LGP weights vs plain GP weights, and their order with ell/dx held fixed
#  3. a stable LGP: null space of the constraints + the graded least squares of stable_gp.py
import sys
import io
import contextlib
import math
import numpy as np
import mpmath as mp
sys.path.insert(0, "/home/seanriedel/.claude/jobs/741766b7/tmp/ct4")
with contextlib.redirect_stdout(io.StringIO()):
    import direct_gp as dg
import stable_gp as sg
from ct4 import sh

STENCILS = {"GPCT-4": (1, 1, 3), "GPCT-6": (1, 2, 5)}      # halfLines, halfRows, LGP degree M


def data_list(L, R):
    xf = [(m, r) for m in range(-L, L + 1) for r in range(-R, R)]
    return xf, [(False, True, mp.mpf(m), mp.mpf(r) + mp.mpf(1)/2) for m, r in xf] + \
               [(True, False, mp.mpf(r) + mp.mpf(1)/2, mp.mpf(m)) for m, r in xf]


def mono_functional(avg, c, a):
    # point value or cell average (width 1, center c) of x^a
    if not avg:
        return c**a
    return ((c + mp.mpf(1)/2)**(a + 1) - (c - mp.mpf(1)/2)**(a + 1))/(a + 1)


def systems(L, R, M, ell):
    xf, data = data_list(L, R)
    h, l = mp.mpf(1), mp.mpf(ell)
    N = len(data)
    K = mp.matrix(N, N); k = mp.matrix(N, 1)
    for a in range(N):
        for b in range(N):
            K[a, b] = dg.cov(data[a], data[b], h, l)
        k[a] = dg.cov((False, False, 0, 0), data[a], h, l)
    monos = [(al, be) for deg in range(M + 1) for al in range(deg, -1, -1) for be in [deg - al]]
    P = mp.matrix(len(monos), N); q = mp.matrix(len(monos), 1)
    for i, (al, be) in enumerate(monos):
        for a, (ax, ay, cx, cy) in enumerate(data):
            P[i, a] = mono_functional(ax, cx, al)*mono_functional(ay, cy, be)
        q[i] = 1 if (al == 0 and be == 0) else 0
    return K, k, P, q


def solve_plain(K, k):
    w = mp.lu_solve(K, k)
    return w/sum(w)


def solve_lgp(K, k, P, q):
    N, Mp = K.rows, P.rows
    B = mp.matrix(N + Mp, N + Mp); rhs = mp.matrix(N + Mp, 1)
    for i in range(N):
        for j in range(N):
            B[i, j] = K[i, j]
        rhs[i] = k[i]
    for i in range(Mp):
        for j in range(N):
            B[N + i, j] = P[i, j]; B[j, N + i] = P[i, j]
        rhs[N + i] = q[i]
    sol = mp.lu_solve(B, rhs)
    return mp.matrix([sol[i] for i in range(N)]), B


def cond(A):
    s = mp.svd_r(A, compute_uv=False)
    return max(s)/min(s)


def stable_lgp(L, R, M, ell):
    # null space method: w = w_p + Z u with P w = q, then the graded least squares of
    # stable_gp.py for u, in float64
    xf, data = data_list(L, R)
    K, k, P, q = systems(L, R, M, 6)            # P and q don't depend on ell
    P = np.array(P.tolist(), dtype=float); q = np.array(q.tolist(), dtype=float).ravel()
    Q, Rr = np.linalg.qr(P.T, mode="complete")
    Mp = P.shape[0]
    wp = Q[:, :Mp] @ np.linalg.solve(Rr[:Mp, :Mp].T, q)
    Z = Q[:, Mp:]
    eps = 1.0/ell
    nmax = 1
    while (4.0*eps)**nmax/math.sqrt(math.factorial(nmax)) > 1e-22 and nmax < 120:
        nmax += 1
    d = [("p", float(m), "a", r + 0.5) for m, r in xf] + [("a", r + 0.5, "p", float(m)) for m, r in xf]
    fx = [sg.basis_point(cx, eps, nmax) if tx == "p" else sg.basis_avg(cx, eps, nmax) for tx, cx, ty, cy in d]
    fy = [sg.basis_point(cy, eps, nmax) if ty == "p" else sg.basis_avg(cy, eps, nmax) for tx, cx, ty, cy in d]
    t = sg.basis_point(0.0, eps, nmax)
    rows = [(n, m) for n in range(nmax + 1) for m in range(nmax + 1 - n)]
    s = np.array([eps**(n + m) for n, m in rows])
    A = np.array([[s[i]*fx[a][n]*fy[a][m] for a in range(len(d))] for i, (n, m) in enumerate(rows)])
    b = np.array([s[i]*t[n]*t[m] for i, (n, m) in enumerate(rows)])
    u = sg.householder_lstsq(A @ Z, b - A @ wp)
    return wp + Z @ u


def to_np(v):
    return np.array([float(x) for x in v])


if __name__ == "__main__":
    print("1. conditioning, and the error of direct solves at 34 digits (quad) against 300 digits")
    for name, (L, R, M) in STENCILS.items():
        for ell in (6, 24, 48, 96):
            mp.mp.dps = 300
            K, k, P, q = systems(L, R, M, ell)
            wt = to_np(solve_plain(K, k)); lt, B = solve_lgp(K, k, P, q); lt = to_np(lt)
            cK, cB = cond(K), cond(B)
            mp.mp.dps = 34
            K2, k2, P2, q2 = systems(L, R, M, ell)
            try:
                e1 = np.abs(to_np(solve_plain(K2, k2)) - wt).max()
            except ZeroDivisionError:
                e1 = float("nan")
            try:
                e2 = np.abs(to_np(solve_lgp(K2, k2, P2, q2)[0]) - lt).max()
            except ZeroDivisionError:
                e2 = float("nan")
            print(f"  {name} ell/dx {ell:3d}: cond(K) {float(cK):.1e}, cond(bordered) {float(cB):.1e}; "
                  f"34-digit direct error: GP {e1:.1e}, LGP {e2:.1e};  max|LGP - GP| {np.abs(lt - wt).max():.1e}")

    print("\n2. order of the corner value from exact face averages, ell/dx = 6 held fixed")
    kx, ky = 2*np.pi, 4*np.pi
    X1 = lambda x: np.sin(kx*x + 1.0); Y1 = lambda y: np.cos(ky*y + 0.3)
    sinc = lambda z: np.sinc(z/np.pi)
    mp.mp.dps = 80
    for name, (L, R, M) in STENCILS.items():
        K, k, P, q = systems(L, R, M, 6)
        xf, _ = data_list(L, R)
        for label, w in (("plain GP", to_np(solve_plain(K, k))), (f"LGP, M = {M}", to_np(solve_lgp(K, k, P, q)[0]))):
            errs = []
            for N in (16, 32, 64, 128, 256, 512):
                hh = 1/N; xc = (np.arange(N) + .5)*hh; xe = np.arange(N)*hh
                Ex = np.outer(X1(xe), Y1(xc)*sinc(ky*hh/2)); Ey = np.outer(X1(xc)*sinc(kx*hh/2), Y1(xe))
                nf = len(xf)
                c = sum(w[i]*sh(Ex, m, r) for i, (m, r) in enumerate(xf)) + sum(w[nf + i]*sh(Ey, r, m) for i, (m, r) in enumerate(xf))
                errs.append(np.abs(c - np.outer(X1(xe), Y1(xe))).max())
            e = np.array(errs)
            print(f"  {name} {label:10s} " + " ".join(f"{x:.1e}" for x in e) + "   rates " + " ".join(f"{r:.2f}" for r in np.log2(e[:-1]/e[1:])))

    print("\n3. stable LGP (null space + graded least squares, float64) against 300+ digit LGP")
    for name, (L, R, M) in STENCILS.items():
        for ell, dps in ((6, 80), (96, 350), (1000, 900)):
            mp.mp.dps = dps
            K, k, P, q = systems(L, R, M, ell)
            lt = to_np(solve_lgp(K, k, P, q)[0])
            print(f"  {name} ell/dx {ell:5d}: max |stable LGP - LGP| {np.abs(stable_lgp(L, R, M, ell) - lt).max():.1e}")

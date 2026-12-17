# Stable GP weights for the GPCT stencils at any ell/dx.
# exp(-(x-y)^2/(2 ell^2)) = sum_n phi_n(x) phi_n(y), phi_n(x) = exp(-x^2/(2 ell^2)) (x/ell)^n / sqrt(n!).
# With x = dx*xi and eps = dx/ell, phi_n = eps^n * phit_n(xi), phit_n = exp(-eps^2 xi^2/2) xi^n/sqrt(n!).
# Then K = Phi D Phi^T and k* = Phi D phi*, so the GP weights w = K^{-1} k* minimize
# || D^{1/2} (Phi^T w - phi*) ||: a weighted least squares problem whose row weights eps^(n+m)
# span many orders of magnitude. Householder QR with the rows sorted by decreasing size solves it
# accurately without ever forming the ill-conditioned K.
import sys
import io
import contextlib
import math
import numpy as np
import mpmath as mp
sys.path.insert(0, "/home/seanriedel/.claude/jobs/741766b7/tmp/ct4")
with contextlib.redirect_stdout(io.StringIO()):
    import direct_gp as dg


def basis_point(c, eps, nmax):
    return np.array([math.exp(-eps**2*c**2/2)*c**n/math.sqrt(math.factorial(n)) for n in range(nmax + 1)])


def basis_avg(c, eps, nmax, kmax=60):
    # average of phit_n over [c-1/2, c+1/2] by the series of the Gaussian
    out = np.zeros(nmax + 1)
    for n in range(nmax + 1):
        s = 0.0
        for k in range(kmax):
            p = n + 2*k
            M = ((c + 0.5)**(p + 1) - (c - 0.5)**(p + 1))/(p + 1)
            term = (-eps**2/2)**k/math.factorial(k)*M
            s += term
            if k > 3 and abs(term) < 1e-40*max(abs(s), 1e-300):
                break
        out[n] = s/math.sqrt(math.factorial(n))
    return out


def householder_lstsq(A, b):
    # rows sorted by decreasing max abs entry (Powell & Reid), then Householder QR
    order = np.argsort(-np.max(np.abs(np.column_stack([A, b])), axis=1))
    A = A[order].copy(); b = b[order].copy()
    m, n = A.shape
    for j in range(n):
        x = A[j:, j]
        alpha = -np.sign(x[0] if x[0] != 0 else 1.0)*np.linalg.norm(x)
        v = x.copy(); v[0] -= alpha
        vn = np.linalg.norm(v)
        if vn == 0:
            continue
        v /= vn
        A[j:, j:] -= 2*np.outer(v, v @ A[j:, j:])
        b[j:] -= 2*v*(v @ b[j:])
    return np.linalg.solve(np.triu(A[:n, :n]), b[:n])


def corner_weights_stable(L, R, ell_over_dx, nmax=None):
    eps = 1.0/ell_over_dx
    if nmax is None:
        nmax = 1
        while (4.0*eps)**nmax/math.sqrt(math.factorial(nmax)) > 1e-22 and nmax < 120:
            nmax += 1
    xf = [(m, r) for m in range(-L, L + 1) for r in range(-R, R)]
    data = [("p", m, "a", r + 0.5) for m, r in xf] + [("a", r + 0.5, "p", m) for m, r in xf]
    fx = [basis_point(cx, eps, nmax) if tx == "p" else basis_avg(cx, eps, nmax) for tx, cx, ty, cy in data]
    fy = [basis_point(cy, eps, nmax) if ty == "p" else basis_avg(cy, eps, nmax) for tx, cx, ty, cy in data]
    tx_, ty_ = basis_point(0.0, eps, nmax), basis_point(0.0, eps, nmax)
    rows = [(n, mm) for n in range(nmax + 1) for mm in range(nmax + 1 - n)]
    s = np.array([eps**(n + mm) for n, mm in rows])
    A = np.array([[s[i]*fx[a][n]*fy[a][mm] for a in range(len(data))] for i, (n, mm) in enumerate(rows)])
    b = np.array([s[i]*tx_[n]*ty_[mm] for i, (n, mm) in enumerate(rows)])
    w = householder_lstsq(A, b)
    return xf, w/w.sum(), nmax


def corner_weights_mp(L, R, ell_over_dx, dps):
    mp.mp.dps = dps
    xf = [(m, r) for m in range(-L, L + 1) for r in range(-R, R)]
    yf = [(r, m) for m, r in xf]
    h, l = mp.mpf(1), mp.mpf(ell_over_dx)
    data = [(False, True, mp.mpf(m), mp.mpf(r) + mp.mpf(1)/2) for m, r in xf] + \
           [(True, False, mp.mpf(k) + mp.mpf(1)/2, mp.mpf(n)) for k, n in yf]
    return np.array([float(v) for v in dg.gp_weights((False, False, 0, 0), data, h, l)])


if __name__ == "__main__":
    for (L, R), name in (((1, 1), "GPCT-4"), ((1, 2), "GPCT-6"), ((2, 2), "GPCT-8")):
        for r, dps in ((3, 60), (6, 80), (48, 250), (96, 350), (1000, 900)):
            xf, ws, nmax = corner_weights_stable(L, R, r)
            wm = corner_weights_mp(L, R, r, dps)
            print(f"{name} ell/dx = {r:5d}: nmax {nmax:3d}, max |QR (float64) - mpmath| = {np.abs(ws - wm).max():.1e}")

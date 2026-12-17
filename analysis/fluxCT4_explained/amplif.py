import sys
sys.path.insert(0, "/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts")
import numpy as np
from scipy.linalg import expm
from ct4 import POLY_W, POLY_A
import upwind_ct as m
import vonneumann as vn

W2 = np.array([0, .5, .5, 0])
N = 64
for order, name, W, A, var in [(1, "CT2 mean", W2, W2, "mean"), (1, "CT4 mean", POLY_W, POLY_A, "mean"),
                               (1, "CT4 upwind", POLY_W, POLY_A, "upwind"), (5, "CT4 mean", POLY_W, POLY_A, "mean"),
                               (5, "CT4 upwind", POLY_W, POLY_A, "upwind")]:
    d = np.zeros((N, N)); d[0, 0] = 1; z = np.zeros((N, N))
    rxx, ryx = vn.rhs(d, z, 2.0, 1.0, order, W, A, var, m.hll)
    rxy, ryy = vn.rhs(z, d, 2.0, 1.0, order, W, A, var, m.hll)
    S = np.empty((N, N, 2, 2), complex)
    S[..., 0, 0], S[..., 1, 0] = np.fft.fft2(rxx), np.fft.fft2(ryx)
    S[..., 0, 1], S[..., 1, 1] = np.fft.fft2(rxy), np.fft.fft2(ryy)
    # field loop: dx = 1/64, t = 2 -> t/dx = 128 in these units
    amp = np.array([[np.linalg.norm(expm(128*S[a, b]), 2) for b in range(N)] for a in range(N)])
    a, b = np.unravel_index(np.argmax(amp), amp.shape)
    lam = np.linalg.eigvals(S[a, b])
    print(f"order {order} {name:11s}: max amplification over t=2 {amp.max():.3g} at mode ({2*np.pi*a/N:.2f}, {2*np.pi*b/N:.2f}), eigenvalues there {np.round(lam, 4)}")

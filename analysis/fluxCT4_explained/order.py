# Order of accuracy of the flux-CT4 corner values and corrected face averages for a smooth Ez,
# given exact face averages as the "raw fluxes"
import sys
sys.path.insert(0, "/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts")
import numpy as np
import mpmath as mp
from ct4 import ct4, gp_face_avg_to_corner, gp_face_to_cell, POLY_W, POLY_A

kx, ky, px, py = 2*np.pi, 4*np.pi, 1.0, 0.3
X = lambda x: np.sin(kx*x + px)
Y = lambda y: np.cos(ky*y + py)
sinc = lambda z: np.sinc(z/np.pi)

res = {}
Ns = [16, 32, 64, 128, 256, 512]
for label in ["polynomial", "GP, ell = 0.25 fixed", "GP, ell/dx = 6 fixed"]:
    ec, ef = [], []
    for N in Ns:
        h = 1/N
        xc = (np.arange(N) + 0.5)*h; xe = np.arange(N)*h          # centers, left edges (x_{i-1/2})
        if label == "polynomial":
            w, a = POLY_W, POLY_A
        elif label.startswith("GP, ell = "):
            w, a = gp_face_avg_to_corner(mp.mpf(h), mp.mpf(0.25)), gp_face_to_cell(mp.mpf(h), mp.mpf(0.25))
        else:
            w, a = gp_face_avg_to_corner(mp.mpf(1), mp.mpf(6)), gp_face_to_cell(mp.mpf(1), mp.mpf(6))
        Ex = np.outer(X(xe), Y(xc)*sinc(ky*h/2))       # x faces: point in x, average in y
        Ey = np.outer(X(xc)*sinc(kx*h/2), Y(xe))       # y faces: average in x, point in y
        c, Ex_new, Ey_new = ct4(Ex, Ey, w, a)
        ec.append(np.abs(c - np.outer(X(xe), Y(xe))).max())
        ef.append(max(np.abs(Ey_new - Ey).max(), np.abs(Ex_new - Ex).max()))
    res[label] = (np.array(ec), np.array(ef))
    rc = np.log2(np.array(ec[:-1])/np.array(ec[1:])); rf = np.log2(np.array(ef[:-1])/np.array(ef[1:]))
    print(f"{label:22s} corner err {['%.1e' % e for e in ec]} rates {np.round(rc, 2)}")
    print(f"{'':22s} face   err {['%.1e' % e for e in ef]} rates {np.round(rf, 2)}")
np.savez("/home/seanriedel/repos/hosono-2DMHD/_simulations/fluxCT4_explained/scripts/order.npz", Ns=Ns, **{k.replace(' ', '_'): np.array(v) for k, v in res.items()})

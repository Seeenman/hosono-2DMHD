# Linear stability of SSP-RK3 and SSPRK(10,4): largest step on the imaginary axis, and the ratio of
# the largest stable steps for the spectrum of a 7th-order upwind finite volume operator (1D, unit speed)
import numpy as np


def R3(z):
    u1 = 1 + z
    u2 = 0.75 + 0.25*u1*(1 + z)
    return 1/3 + 2/3*u2*(1 + z)


def R104(z):
    e = 1 + z/6
    q1 = e**5
    q2 = (1 + 9*q1)/25
    q1 = 15*q2 - 5*q1
    q1 = q1*e**4
    return q2 + 0.6*q1*e


def imag_limit(R):
    y = np.linspace(1e-4, 10, 200001)
    bad = np.abs(R(1j*y)) > 1 + 1e-12
    return y[np.argmax(bad)]


# 7th-order upwind-biased finite volume operator: face value from the 7 cells i-3..i+3 (upwind), flux difference
c = np.array([-3, 25, -101, 319, 214, -38, 4])/420.0   # weights for u_{i-3..i+3} at face i+1/2 (upwind for a > 0)
th = np.linspace(0, np.pi, 2001)
face = sum(c[m]*np.exp(1j*(m - 3)*th) for m in range(7))
lam = -(face - face*np.exp(-1j*th))   # dt*lambda per unit cfl


def max_cfl(R):
    lo, hi = 0.0, 10.0
    for _ in range(60):
        mid = (lo + hi)/2
        (lo, hi) = (mid, hi) if np.all(np.abs(R(mid*lam)) <= 1 + 1e-12) else (lo, mid)
    return lo


print(f"imaginary axis limit: RK3 {imag_limit(R3):.3f}, SSPRK(10,4) {imag_limit(R104):.3f}")
print(f"7th-order upwind FV, 1D max cfl: RK3 {max_cfl(R3):.3f}, SSPRK(10,4) {max_cfl(R104):.3f}")
print(f"stages per unit time at those limits: RK3 {3/max_cfl(R3):.2f}, SSPRK(10,4) {10/max_cfl(R104):.2f}")

# consistency: R104 matches exp(z) through z^4
for z in (0.1, 0.05):
    print(f"z = {z}: |R104 - e^z| = {abs(R104(z) - np.exp(z)):.3e}, |R3 - e^z| = {abs(R3(z) - np.exp(z)):.3e}")

# 2D unsplit, dt = cfl min(dx/ax, dy/ay) with ax/dx = ay/dy (worst case): spectrum cfl (L(tx) + L(ty))
TX, TY = np.meshgrid(th, th)
fx = sum(c[m]*np.exp(1j*(m - 3)*TX) for m in range(7)); fy = sum(c[m]*np.exp(1j*(m - 3)*TY) for m in range(7))
lam2 = -(fx*(1 - np.exp(-1j*TX)) + fy*(1 - np.exp(-1j*TY)))
lam = lam2.ravel()
print(f"7th-order upwind FV, 2D max cfl: RK3 {max_cfl(R3):.3f}, SSPRK(10,4) {max_cfl(R104):.3f}, ratio {max_cfl(R104)/max_cfl(R3):.2f}")


def RK4(z):
    return 1 + z + z**2/2 + z**3/6 + z**4/24


print(f"classic RK4 (not SSP): 2D max cfl {max_cfl(RK4):.3f}; stages per unit time RK3 {3/max_cfl(R3):.2f}, "
      f"RK4 {4/max_cfl(RK4):.2f}, SSPRK(10,4) {10/max_cfl(R104):.2f}")

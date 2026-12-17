# Check SSP-RK coefficients: convert Shu-Osher forms to Butcher tableaux, test the 8 fourth-order conditions,
# and compare linear stability and cost (7th-order upwind finite volume operator in 2D, as in stab_ssprk104.py)
import numpy as np


def butcher(stages, final, s):
    # stages: list of (alpha dict {state index: coef}, beta dict {state index: coef}) for states 1..s-1;
    # state 0 is u^n and L is evaluated at states 0..s-1. Returns A (s x s), b (s)
    X = [np.zeros(s)]                      # state k = u^n + dt * X[k] . K
    for alpha, beta in stages:
        x = sum(a*X[k] for k, a in alpha.items())
        for k, bb in beta.items():
            x = x.copy(); x[k] += bb
        X.append(x)
    alpha, beta = final
    b = sum(a*X[k] for k, a in alpha.items())
    for k, bb in beta.items():
        b = b.copy(); b[k] += bb
    A = np.array(X[:s])
    return A, b, sum(alpha.values()), [sum(al.values()) for al, _ in stages]


def order_conditions(A, b):
    c = A.sum(1)
    conds = [(b.sum(), 1), (b@c, 1/2), (b@c**2, 1/3), (b@A@c, 1/6),
             (b@c**3, 1/4), (b@(c*(A@c)), 1/8), (b@A@c**2, 1/12), (b@A@A@c, 1/24)]
    return np.array([v - e for v, e in conds])


# Spiteri-Ruuth SSPRK(5,4) with L = -F (signs as in the paper's equations (35)-(36), "paper"),
# and with every dt L term positive (the published method, "standard")
def ssprk54(sign_final_u3):
    stages = [({0: 1.0}, {0: 0.391752226571890}),
              ({0: 0.444370493651235, 1: 0.555629506348765}, {1: 0.368410593050371}),
              ({0: 0.620101851488403, 2: 0.379898148511597}, {2: 0.251891774271694}),
              ({0: 0.178079954393132, 3: 0.821920045606868}, {3: 0.544974750228521})]
    final = ({2: 0.517231671970585, 3: 0.096059710526147, 4: 0.386708617503269},
             {3: sign_final_u3*0.063692468666290, 4: 0.226007483236906})
    return butcher(stages, final, 5)


# SSPRK(10,4) exactly as coded in timeStep_SSPRK104 (states 0..9 are evaluated; state 5 isn't, it feeds state 6)
def ssprk104():
    st = []
    for i in range(1, 6):
        st.append(({i - 1: 1.0}, {i - 1: 1/6}))                 # states 1..5
    st.append(({0: 0.6, 5: 0.4}, {}))                            # state 6 = 15 q2 - 5 q1
    for i in range(7, 11):
        st.append(({i - 1: 1.0}, {i - 1: 1/6}))                 # states 7..10
    final = ({0: 1/25, 5: 9/25, 10: 3/5}, {10: 1/10})
    # evaluations happen at states 0-4 and 6-10; drop state 5's (unused) column/row
    A, b, sa, sas = butcher(st, final, 11)
    keep = [0, 1, 2, 3, 4, 6, 7, 8, 9, 10]
    return A[np.ix_(keep, keep)], b[keep], sa, sas


def ssprk3():
    st = [({0: 1.0}, {0: 1.0}), ({0: 0.75, 1: 0.25}, {1: 0.25})]
    final = ({0: 1/3, 2: 2/3}, {2: 2/3})
    return butcher(st, final, 3)


np.set_printoptions(precision=1)
for name, (A, b, sa, sas) in (("SSPRK(5,4), signs as in the paper", ssprk54(-1)),
                               ("SSPRK(5,4), all dt L terms positive", ssprk54(+1)),
                               ("SSPRK(10,4), as coded", ssprk104())):
    print(f"{name}: order-condition residuals {order_conditions(A, b)}; convex sums final {sa:.15f}, stages "
          + ", ".join(f"{x:.15f}" for x in sas))


def R_of(A, b):
    s = len(b); I = np.eye(s); one = np.ones(s)
    return lambda z: 1 + z*np.array([b@np.linalg.solve(I - zz*A, one) for zz in np.atleast_1d(z).ravel()]).reshape(np.shape(z))


# linear stability: imaginary axis and the 2D 7th-order upwind finite volume spectrum
c7 = np.array([-3, 25, -101, 319, 214, -38, 4])/420.0
th = np.linspace(0, np.pi, 181)
TX, TY = np.meshgrid(th, th)
f7 = lambda t: sum(c7[m]*np.exp(1j*(m - 3)*t) for m in range(7))
lam = (-(f7(TX)*(1 - np.exp(-1j*TX)) + f7(TY)*(1 - np.exp(-1j*TY)))).ravel()


def poly(A, b):
    # stability polynomial coefficients b A^(k-1) 1 / for z^k (explicit methods: degree = number of stages)
    s = len(b); one = np.ones(s); co = [1.0]; v = one
    for k in range(1, s + 1):
        co.append(b@v); v = A@v
    return np.poly1d(co[::-1])


def max_cfl(P, pts):
    lo, hi = 0.0, 10.0
    for _ in range(50):
        mid = (lo + hi)/2
        (lo, hi) = (mid, hi) if np.all(np.abs(P(mid*pts)) <= 1 + 1e-12) else (lo, mid)
    return lo


rk4 = (np.array([[0, 0, 0, 0], [.5, 0, 0, 0], [0, .5, 0, 0], [0, 0, 1, 0]]), np.array([1, 2, 2, 1])/6)
print("\nmethod          stages  SSP coef  imag-axis  2D 7th-order cfl  stages per unit time  error per unit time at equal work")
methods = {"SSP-RK3": (ssprk3()[:2], 1.0), "classic RK4": (rk4, 0.0), "SSPRK(5,4)": (ssprk54(+1)[:2], 1.508),
           "SSPRK(10,4)": (ssprk104()[:2], 6.0)}
for name, ((A, b), C) in methods.items():
    P = poly(A, b); s = len(b)
    imag = max_cfl(P, 1j*np.linspace(0, 1, 2001))
    cfl = max_cfl(P, lam)
    # leading time error for u' = i w u per unit time, at a step with s stages per unit "work" h: z = i w h s
    h = 0.01; z = 1j*h*s
    err = abs(P(z) - np.exp(z))/(h*s)
    print(f"{name:14s} {s:6d}  {C:8.3f}  {imag:9.3f}  {cfl:16.3f}  {s/cfl:20.2f}  {err:.2e}")

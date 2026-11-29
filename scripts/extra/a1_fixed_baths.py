"""Audit of referee report 2 on paper I (arXiv:2610.35939v1), Major 1 and 5.
For a local marginal bath a2F = (lam/2) w(Omega/T):
  beta = 2 int w/sinh,  C_b = pi / int de (-f'(e))/J(e),  J(e)=int w(x)[2nB(x)+f(x+e)+f(x-e)]dx
  fixed bath (own dynamics): b = 1 + 3 I_w/pi^2, I_w = int x(1-w) dx;  Q = C_b/b  (an UPPER value: extra non-current entropy only lowers it)
Also c' = int [w coth(x/2) - 1] dx, the T-linear offset of the high-energy rate (MATTG paper's floor)."""
import numpy as np
from scipy.integrate import quad
from scipy.special import expit
def nB(x): return 1/np.expm1(x)
def f(x): return expit(-x)
def J(w, e):
    g = lambda x: w(x)*(2*nB(x)+f(x+e)+f(x-e))
    return quad(g, 1e-12, 60+abs(e), limit=400, points=[1.0, abs(e)] if abs(e)>0 else [1.0])[0]
def stats(w, Iw=None):
    beta = 2*quad(lambda x: w(x)/np.sinh(x), 1e-12, 60, limit=400, points=[1.0])[0]
    es = np.linspace(-40, 40, 1601); Js = np.array([J(w, e) for e in es])
    mf = 0.25/np.cosh(es/2)**2
    Cb = np.pi/np.trapezoid(mf/Js, es)
    if Iw is None: Iw = quad(lambda x: x*(1-w(x)), 0, 80, limit=400, points=[1.0])[0]
    b = 1+3*Iw/np.pi**2
    cp = quad(lambda x: w(x)/np.tanh(x/2)-1, 1e-9, 80, limit=400, points=[1.0])[0]
    return beta, Cb, Iw, b, 1/b, Cb/b, cp
shapes = {
 "tanh(x/2) conformal": lambda x: np.tanh(x/2),
 "tanh x": np.tanh,
 "min(1,x) [Varma 1989 MFL ansatz]": lambda x: min(1.0, x),
 "1-exp(-x)": lambda x: -np.expm1(-x),
 "tanh(x/1.5)": lambda x: np.tanh(x/1.5),
 "1-exp(-x/0.7)": lambda x: -np.expm1(-x/0.7),
 "min(1,x/0.8)": lambda x: min(1.0, x/0.8),
 "x^2/(0.6^2+x^2)": lambda x: x*x/(0.36+x*x),
}
print(f"{'w(x)':36s} {'beta':>6s} {'C_b':>6s} {'I_w':>7s} {'b':>6s} {'eta':>6s} {'Q':>6s} {'c_prime':>8s}")
for k, w in shapes.items():
    r = stats(w); print(f"{k:36s} " + " ".join(f"{v:6.3f}" for v in r[:6]) + f" {r[6]:8.3f}")
print("\nOvershoot (non-monotonic, still local): w = 1-exp(-x) + A*x*exp(1-x)")
for A in [0.3, 0.6, 1.0]:
    w = lambda x, A=A: -np.expm1(-x) + A*x*np.exp(1-x)
    r = stats(w); print(f"  A={A:3.1f}: beta={r[0]:.3f} C_b={r[1]:.2f} I_w={r[2]:.3f} b={r[3]:.3f} eta={r[4]:.3f} Q={r[5]:.2f}")

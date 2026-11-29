"""Does the energy dependence of the photoemission rate separate fixed slow baths from the self-damped field
at equal beta?  J(e) = 2|Im Sigma(e)|/(pi lam T); compare with the power-law-liquid form sqrt(e^2+beta^2) (a = 1/2).
Field: a2F from Eq. (S4) with m = r*gamma*T and bandwidth X = E_L/(gamma T)."""
import numpy as np
from scipy.integrate import quad
from scipy.special import expit
nB = lambda x: 1/np.expm1(x); f = lambda x: expit(-x)
def J(w, e, top=None):
    top = top or 80+abs(e)
    return quad(lambda x: w(x)*(2*nB(x)+f(x+e)+f(x-e)), 1e-12, top, limit=800, points=[1.0, abs(e)])[0]
def beta(w, top=80): return 2*quad(lambda x: w(x)/np.sinh(x), 1e-12, top, limit=400, points=[1.0])[0]
X = 1e3
field = lambda r: (lambda x: (2/np.pi)*(np.arctan(x/r)-np.arctan(x/(r+X))))
cases = {"min(1,x)": lambda x: min(1.0, x), "tanh x": np.tanh, "1-exp(-x/0.7)": lambda x: -np.expm1(-x/0.7),
         "field r=0.45 (X=1e3)": field(0.45), "conformal tanh(x/2)": lambda x: np.tanh(x/2)}
es = [0, 2, 5, 10, 20]
print("J(e) - |e| : the T-linear offset of the rate at energy e (units of pi*lam*T/2); PLL = sqrt(e^2+beta^2)-e")
print(f"{'shape':24s} {'beta':>5s} " + " ".join(f"e={e:<3d} PLL " for e in es))
for k, w in cases.items():
    b = beta(w); row = []
    for e in es:
        row.append(f"{J(w,e)-e:5.2f} {np.hypot(e,b)-e:4.2f}")
    print(f"{k:24s} {b:5.2f} " + "  ".join(row))

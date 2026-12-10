"""Conformal ceiling of Q and R_opt with elastic scattering (v13 check).
Local conformal rate: 2|Im Sigma(eps)| = lam*T * pi*x*coth(x/2), x = eps/T. Elastic rate 2*G0.
rho = 1/<1/(2G0 + lam T r(x))>_{-f'}; the measured slope gives C_b,eff = d rho/d(lam T).
Clean limit: harmonic mean -> 2 pi^3/7 zeta(3) = 7.370; dirty limit: arithmetic mean -> pi^3/4 = 7.752.
b = 3/2 is unchanged by elastic scattering (flat band: the local propagator does not depend on any local self-energy).
Also: two-patch Fermi surface with anisotropic coupling, to check clean <= any <= dirty and the v^2-weighting."""
import numpy as np
from scipy.integrate import quad
from scipy.special import zeta
r = lambda x: np.pi*x/np.tanh(x/2) if abs(x) > 1e-9 else 2*np.pi
wt = lambda x: 1/(4*np.cosh(x/2)**2)
def rho(G0, s):   # s = lam*T
    return 1/quad(lambda x: wt(x)/(2*G0 + s*r(x)), -60, 60, limit=500)[0]
def cb_eff(G0, s=1.0, h=1e-4):
    return (rho(G0, s*(1+h)) - rho(G0, s*(1-h)))/(2*h*s)
cb0 = 2*np.pi**3/(7*zeta(3))
print(f"clean C_b = {cb_eff(0):.4f} (exact {cb0:.4f}); dirty limit pi^3/4 = {np.pi**3/4:.4f}")
print("rho0/rho   C_b,eff   Q_conf ceiling (x2/3)   R_opt ceiling (2C_b/pi)")
rows = []
for f in [0.0, 0.07, 0.18, 0.30, 0.35, 0.52, 0.8, 0.95]:
    # find G0 with rho0/rho = f at s = 1: rho0 = 2 G0
    if f == 0: G0 = 0.0
    else:
        from scipy.optimize import brentq
        G0 = brentq(lambda g: 2*g/rho(g, 1.0) - f, 1e-6, 1e5)
    c = cb_eff(G0); rows.append((f, c))
    print(f"  {f:4.2f}     {c:7.4f}        {c*2/3:6.3f}                {2*c/np.pi:6.3f}")
cs = [c for _, c in rows]
print("monotonic in rho0/rho:", all(np.diff(cs) > -1e-6))
# LSCO crystal O (Michon 2023): rho = 13.5 + 0.629 T uOhm cm
for lab, T1, T2 in [("optics 100-300 K", 100, 300), ("resistivity 50-300 K", 50, 300), ("16 T, 20-40 K", 20, 40)]:
    f1, f2 = 13.5/(13.5+0.629*T2), 13.5/(13.5+0.629*T1)
    print(f"LSCO crystal O, {lab}: rho0/rho = {f1:.2f}-{f2:.2f}")
# two-patch anisotropic coupling: patch weights (DOS) n_i, transport weights v_i^2, couplings lam_i
print("two-patch test: hot patch (20% of DOS, small v) with 4x coupling, and the reverse")
for name, n, v2, lam in [("hot at small v", [0.2, 0.8], [0.3, 1.0], [4.0, 1.0]),
                         ("hot at large v", [0.2, 0.8], [1.0, 0.3], [4.0, 1.0]),
                         ("isotropic",      [0.2, 0.8], [0.3, 1.0], [1.0, 1.0])]:
    n, v2, lam = map(np.array, (n, v2, lam)); lam_dos = (n*lam).sum()
    def rho2(G0, s):
        sig = sum(ni*vi*quad(lambda x: wt(x)/(2*G0 + s*li*r(x)), -60, 60, limit=500)[0] for ni, vi, li in zip(n, v2, lam))
        return (n*v2).sum()/sig
    out = []
    for G0 in [0.0, 1.0, 10.0, 1000.0]:
        h = 1e-4; c = (rho2(G0, 1+h) - rho2(G0, 1-h))/(2*h)/lam_dos
        out.append(c)
    vw = (n*v2*lam).sum()/(n*v2).sum()/lam_dos
    print(f"  {name:15s} C_b,eff/C_b(clean local) at G0 = 0,1,10,1000: " + ", ".join(f"{c/cb0:.3f}" for c in out)
          + f";  dirty prediction (pi^3/4)/C_b * <v^2 lam>/(<v^2><lam>) = {np.pi**3/4/cb0*vw:.3f}")

"""Numbers of paper v12 that the v10 scripts do not print (closed forms, Lorenz ratios, local charge response,
reservoir floor, Eq. (Qlab) prefactor, the digamma check of b = 3/2, saddle tables, two-band SYK extrapolations).
usage: python3 -I v12_numbers_extra.py   (from outputs/; reads ../data and ../syk_two_band/out)"""
import os, sys, json, warnings, numpy as np
warnings.filterwarnings("ignore")
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import zeta
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import bath
ROOT = os.path.join(HERE, "..")
pr = lambda *a: print(*a, flush=True)

pr("== Closed forms (Sec. II.C, III.A, App. A)")
pr(f"C_b(conformal) = 2 pi^3/7 zeta(3) = {2*np.pi**3/(7*zeta(3)):.4f};  Q_conf = 4 pi^3/21 zeta(3) = {4*np.pi**3/(21*zeta(3)):.4f}")
pr(f"7 zeta(3)/(4 pi^(5/2)) = {7*zeta(3)/(4*np.pi**2.5):.6f}  (coefficient of Patel et al. 2018)")
pr(f"conformal I_w = 2 int x/(e^x+1) = {2*quad(lambda x: x/(np.exp(x)+1), 0, 80)[0]:.6f} vs pi^2/6 = {np.pi**2/6:.6f};  b = 1 + 3 I_w/pi^2 = {1+3*(np.pi**2/6)/np.pi**2:.4f}")
Iw = quad(lambda x: x*(1-(1-np.exp(-x)+0.3*x*np.exp(1-x))), 0, 80)[0]
pr(f"overshooting spectrum 1-e^-x+0.3 x e^(1-x): I_w = {Iw:.4f}, b = {1+3*Iw/np.pi**2:.4f}, eta = {1/(1+3*Iw/np.pi**2):.3f}")

pr("\n== Table I: R_opt = 2 C_b/pi")
shapes = [("tanh(x/2)", lambda x: np.tanh(x/2)), ("x^2/(0.6^2+x^2)", lambda x: x*x/(0.36+x*x)), ("1-e^-x", lambda x: 1-np.exp(-x)),
          ("tanh x", np.tanh), ("1-e^(-x/0.7)", lambda x: 1-np.exp(-x/0.7)), ("min(1,x)", lambda x: np.minimum(1, x)),
          ("min(1,x/0.8)", lambda x: np.minimum(1, x/0.8)), ("arctan r=1.104", bath.w_arc(1.104)), ("arctan r=0.45", bath.w_arc(0.45)),
          ("arctan r=0.30", bath.w_arc(0.30))]
for n, w in shapes:
    c = bath.Cb(w); pr(f"  {n:18s} beta={bath.S0(w):.2f}  C_b={c:.2f}  R_opt={2*c/np.pi:.2f}")
rb2 = brentq(lambda r: bath.S0(bath.w_arc(r)) - 2.0, 0.5, 3); pr(f"arctan spectrum with beta = 2: r = {rb2:.3f}")

pr("\n== Local charge response (Fig. 2b, Sec. V)")
pr(f"conformal half-plateau: x = 2 artanh(1/2) = {2*np.arctanh(0.5):.3f}")
y = brentq(lambda y: np.arctan(y)/y - 0.5, 0.5, 10); r = 0.45
pr(f"boson: chi''/omega at low frequency = 4/(pi r) x conformal = {4/(np.pi*r):.2f} at r = {r};  falls to half at omega = {y:.2f} r T = {y*r:.2f} T")

pr("\n== Inelastic Lorenz ratio L/L0 = (3/pi^2) <x^2 tau>/<tau> (Sec. V, Table II)")
xs = np.linspace(-30, 30, 241); wt = 1/(4*np.cosh(xs/2)**2)
def lorenz(w, g0=0.0):
    rate = np.array([bath._rate(x, w) for x in xs]) + g0; tau = 1/rate
    return 3/np.pi**2*np.trapezoid(wt*xs**2*tau, xs)/np.trapezoid(wt*tau, xs), rate
Lc, rc = lorenz(bath.w_conf); pr(f"  conformal: {Lc:.3f}")
for r in (0.6, 0.45, 0.3):
    pr(f"  arctan r={r}: {lorenz(bath.w_arc(r))[0]:.3f}")
pr(f"  arctan at beta = 2 (r = {rb2:.3f}): {lorenz(bath.w_arc(rb2))[0]:.3f}")
rho_in = 1/np.trapezoid(wt/rc, xs)                       # inelastic resistivity (arbitrary units)
g0 = brentq(lambda g: 1/np.trapezoid(wt/(rc+g), xs) - 2*rho_in, 1e-6, 1e3)   # rho0/rho = 0.5: rho0 = rho_in
pr(f"  conformal with elastic scattering, rho0/rho = 0.5: {lorenz(bath.w_conf, g0)[0]:.3f}")

pr("\n== Eq. (Qlab) prefactor: pi e^2 kB N_A/(3 hbar), Asq in Ohm/K, B in mJ/K^2/mol")
e, kB, NA, hb = 1.602176634e-19, 1.380649e-23, 6.02214076e23, 1.054571817e-34
pr(f"  {np.pi*e*e*kB*NA/(3*hb)/1e-3:.3f}")

pr("\n== Large-M saddle tables (App. C) from data/universal_curves.json")
U = json.load(open(os.path.join(ROOT, "data", "universal_curves.json")))
for k in U:
    T = np.array(U[k]["T"]); rr = np.array(U[k]["r"])
    pr(f"  {k}: r at gamma T/E_L = 1e-5,1e-4,1e-3,1e-2: " + ", ".join(f"{np.exp(np.interp(np.log(t), np.log(T), np.log(rr))):.3f}" for t in (1e-5, 1e-4, 1e-3, 1e-2)))
pr("  direct saddle solve at Ec = E_L (Table saddle, all rows incl. u rho = 3 and 10; same equation as universal_thermal_mass.py):")
def _r_saddle(u, T, Ec=1.0, rho=1.0, EL=1.0):
    phi2_0 = lambda m: rho/np.pi*quad(lambda e: np.log((m+e+Ec)/(m+e)), 0, EL, limit=200, points=[max(m, 1e-12)*10])[0]
    phi2_T = lambda m: rho/np.pi*quad(lambda W: 2/np.expm1(W/T)*(np.arctan((m+EL)/W)-np.arctan(m/W)), 1e-14, 50*T, limit=400, points=[m, T])[0]
    P00 = rho/np.pi*quad(lambda e: np.log((e+Ec)/e), 0, EL, limit=200)[0]
    return brentq(lambda m: m/u-(phi2_0(m)+phi2_T(m)-P00), 1e-16, 300*T)/T
for u in (0.3, 1, 3, 10, 1e3):
    pr(f"   u rho = {u:g}: " + ", ".join(f"{_r_saddle(u, t):.3f}" for t in (1e-5, 1e-4, 1e-3, 1e-2)))
k = "Ec1.0_u1000"; T = np.array(U[k]["T"]); be = np.array(U[k]["beta"])
pr("  reservoir (Sec. III.D): fixed amplitude at T/E_L0 = 5e-4, damping c_L + c_R = c_L/eta, so gamma T/E_L = 5e-4/eta:")
pr("   " + ", ".join(f"eta={eta}: beta={np.interp(np.log(5e-4/eta), np.log(T), be):.2f}" for eta in (1, 0.5, 0.1, 0.02)))

pr("\n== Esterlis et al. closed form r = pi W0(l/pi)/l (App. C)")
from scipy.special import lambertw
l = 5.57; pr(f"  l = {l}: r = {np.pi*lambertw(l/np.pi).real/l:.3f};  a0/T = 2 pi e^(l - gamma_E) = {2*np.pi*np.exp(l-np.euler_gamma):.0f}")

pr("\n== Two-band SYK (Sec. III.A, App. D)")
lamS = lambda U, Uf=0.05: 2*U**2/(np.pi**1.5*Uf)
pr("  analytic lambda: " + ", ".join(f"U={U}: {lamS(U):.4f}" for U in (0.17, 0.3, 0.5)) + f", U=0.3,Uf=0.1: {lamS(0.3, 0.1):.4f}")
d = np.load(os.path.join(ROOT, "syk_two_band", "out", "real_alpha.npy")); T = d[:, 0]
for U, j in ((0.17, 1), (0.3, 4), (0.5, 7)):
    a = d[:, j]; m = T <= 1e-3
    v = [np.polyfit(T[m], a[m], 1)[-1], np.polyfit(T[m], a[m], 2)[-1], np.polyfit(T, a, 3)[-1]]
    pr(f"  U={U}: alpha(T) from {a[np.argmax(T)]:.3f} at T={T.max():.2e} to {a[np.argmin(T)]:.3f} at T={T.min():.2e}; alpha_0 = {np.mean(v):.4f} (spread {np.ptp(v)/np.mean(v):.1e})")

pr("\n== Yukawa-SYK model constants (Sec. III.C, App. E)")
for g2 in (10, 20):
    pr(f"  g^2={g2}: lambda = g^2 N0 rho_b = {g2*(2/np.pi)/(4*np.pi):.3f}, c = pi g^2 N0^2 = {np.pi*g2*(2/np.pi)**2:.2f}")
pr(f"  gamma_b (semicircle, D=1) = 2 pi/3 = {2*np.pi/3:.4f};  Chowdhury split: gamma_b lambda(U=0.3) = {2*np.pi/3*lamS(0.3):.3f}, analytic B = 1.5 x that = {1.5*2*np.pi/3*lamS(0.3):.3f}")

pr("\n== Direct check of b = 3/2 with Eq. (F2) and the digamma kernel (App. B)")
# Units: lambda = 1, N0 = 1 so gamma_b lambda = 2 pi^2/3; flat spectrum up to wc = 1.
# Lambda(W,T) = Lambda_flat(W) + dL(W/T), dL(y) = ln(y/2pi) - Re psi(1/2 + i y/2pi) -> +pi^2/(6 y^2) for w = tanh(x/2) (0 for flat).
# F2/T^2 = -int 2 y n_B(y) Lambda(Ty,T) dy - int_0^{wc/T} y dL(y) dy  (thermal part + T-dependent zero-point part)
from scipy.special import digamma
def dL(y): return np.log(y/(2*np.pi)) - np.real(digamma(0.5 + 1j*y/(2*np.pi)))
def Lflat(W, wc=1.0): return 0.5*np.log(np.abs((wc*wc - W*W)/(W*W)))
def G(T, conf, wc=1.0):
    th = -quad(lambda y: 2*y/np.expm1(y)*(Lflat(T*y, wc) + (dL(y) if conf else 0)), 1e-12, 80, limit=400)[0]
    if not conf: return th
    Y = wc/T; y0 = min(200.0, Y)
    zp = quad(lambda y: y*dL(y), 1e-12, y0, limit=400)[0]
    if Y > y0: zp += quad(lambda y: y*dL(y), y0, Y, limit=400)[0]
    return th - zp
Ts = np.geomspace(1e-4, 1e-2, 9)
for conf, name, pred in ((True, "conformal", np.pi**2), (False, "flat", 2*np.pi**2/3)):
    g = np.array([G(t, conf) for t in Ts]); slope = np.polyfit(np.log(Ts), g, 1)[0]
    pr(f"  {name}: log slope B = 2 dG/dlnT = {2*slope:.3f}  (predicted {pred:.3f})")

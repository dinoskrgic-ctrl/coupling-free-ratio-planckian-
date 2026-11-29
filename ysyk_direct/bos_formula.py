"""B the paper's boson formula gives along OUR thermal-mass trajectory r(T):
entropy of modes D^-1 = e + r + c|v|, e in [0, Lam], density rho_b (repro/scripts/universal_thermal_mass.py, s(T,m))."""
import numpy as np, json, glob, sys
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
out=sys.argv[1]; Lam=50.0; rb=1/(4*np.pi)
R=sorted([json.load(open(f)) for f in glob.glob(f"{out}/T_*.json")],key=lambda r:r["T"])
T=np.array([r["T"] for r in R]); r=np.array([r["r"] for r in R]); c=np.array([x["c_real"] for x in R])
c0=12.70
sig=lambda x: x/np.expm1(x)-np.log(-np.expm1(-x))
def S(t, m, cc):  # units: frequency; modes rate (e+m)/cc, rate density rho_b*cc
    EL=Lam/cc; mm=m/cc
    return rb*cc/(2*np.pi)*quad(lambda W: sig(W/t)*np.log(((mm+EL)**2+W*W)/(mm*mm+W*W)),1e-14*t,60*t,limit=400,points=[mm,t])[0]
lr=CubicSpline(np.log(T), np.log(r/T)); lc=CubicSpline(np.log(T), c)
for label, cfun in (("c fixed 12.70", lambda t: c0), ("c(T) from saddle", lambda t: float(lc(np.log(t))))):
    Tf=np.exp(np.linspace(np.log(T[0]),np.log(T[-1]),60))
    Sv=np.array([S(t, t*np.exp(lr(np.log(t))), cfun(t)) for t in Tf])
    sp=CubicSpline(np.log(Tf),Sv); CT=sp(np.log(Tf),1)/Tf; B=-CubicSpline(np.log(Tf),CT)(np.log(Tf),1)
    print(label, "B0=pi rho_b c/3 =", np.pi*rb*c0/3)
    for t in (4e-4,1e-3,3e-3,6e-3): print(f"  T={t:.0e} B_boson_formula={np.interp(np.log(t),np.log(Tf),B):.4f}")

"""Direct Yukawa-SYK Q vs the paper's Q formula.
B from the dense free-energy ladder (F_dt*.npy: T, F, r, Pi0, c, it, err); alpha, r, c from the transport ladder (T_*.json).
usage: python3 analyze2.py outdir Fnpy [g2]
Fit windows scale as 10/g2, so they cover the same cT/Lam range for every coupling."""
import sys, os, json, glob
import numpy as np
from scipy.interpolate import CubicSpline
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
import bath
out, Ff = sys.argv[1], sys.argv[2]; g2 = float(sys.argv[3]) if len(sys.argv) > 3 else 10.0; sw = 10.0/g2
Lam = 50.0; rb = 1/(4*np.pi); gb = 2*np.pi/3; lam0 = g2*(2/np.pi)*rb
d = np.load(Ff); T, F = d[:, 0], d[:, 1]
def fit(Tlo, Thi, cols):
    m = (T >= Tlo) & (T <= Thi); t = T[m]; l = np.log(t)
    basis = dict(c0=np.ones_like(t), T2=t**2, T2L=t**2*l, T2L2=t**2*l**2, T3=t**3, T3L=t**3*l)
    A = np.array([basis[k] for k in cols]).T; sc = np.abs(A).max(0)
    c = np.linalg.lstsq(A/sc, F[m], rcond=None)[0]/sc; res = F[m] - A @ c
    c = dict(zip(cols, c)); return (lambda tt: 2*c["T2L"] + c.get("T2L2", 0)*(4*np.log(tt) + 6)), np.sqrt(np.mean(res**2))
print(f"B = -d(C/T)/dlnT from F(T), {len(T)} temperatures {T[0]:.1e}-{T[-1]:.1e}")
Bfits = []
for lo, hi in ((2e-4*sw, 4e-3*sw), (2e-4*sw, 8e-3*sw), (2e-4*sw, 1.6e-2*sw), (1e-3*sw, 1.6e-2*sw)):
    for cols in (["c0", "T2", "T2L"], ["c0", "T2", "T2L", "T3"], ["c0", "T2", "T2L", "T2L2"], ["c0", "T2", "T2L", "T2L2", "T3"]):
        Bf, rms = fit(lo, hi, cols); Bfits.append(Bf)
        print(f"  {lo:.0e}-{hi:.0e} {'+'.join(cols[1:]):16s} B(3e-4 s)={Bf(3e-4*sw):.4f} B(1e-3 s)={Bf(1e-3*sw):.4f} B(3e-3 s)={Bf(3e-3*sw):.4f} B(1e-2 s)={Bf(1e-2*sw):.4f} rms={rms:.1e}")
# local B from a smoothing spline of C/T: C/T = -d2F/dT2 via spline of F in lnT
u = np.log(T); sp = CubicSpline(u, F); Fu, Fuu = sp(u, 1), sp(u, 2); CT = -(Fuu - Fu)/T**2
Bloc = -np.gradient(CT, u)
print("  local (spline) B:", " ".join(f"{t:.1e}:{b:.3f}" for t, b in zip(T[2:-2:4], Bloc[2:-2:4])))
Bmain, _ = fit(2e-4*sw, 8e-3*sw, ["c0", "T2", "T2L", "T2L2", "T3"])
flex = [fit(lo, hi, cols)[0] for lo, hi in ((2e-4*sw, 4e-3*sw), (2e-4*sw, 8e-3*sw), (2e-4*sw, 1.6e-2*sw), (1e-3*sw, 1.6e-2*sw))
        for cols in (["c0", "T2", "T2L", "T2L2"], ["c0", "T2", "T2L", "T2L2", "T3"])]
Bconst, _ = fit(2e-4*sw, 8e-3*sw, ["c0", "T2", "T2L", "T3"])
uc = json.load(open(os.path.join(HERE, "..", "data", "universal_curves.json")))["Ec1.0_u1000"]
R = sorted([json.load(open(f)) for f in glob.glob(f"{out}/T_*.json")], key=lambda r: r["T"])
print(f"\nlambda = g^2 rho0 rho_b = {lam0:.4f};  B_formula(fixed shape) = gamma_b lambda (1+delta)")
print("   T      cT/Lam  r_p   r_p(paper)  alpha   C_b(r_p)  alpha/(C_b lam)  B_direct  Q_direct  Q_formula_same_r  Q_paper  Q_direct/Q_formula")
rows = []
for r in R:
    t = r["T"]; c = r["c_real"]; rp = r["r"]/(c*t); Cb = bath.Cb(bath.w_arc(rp)); x = c*t/Lam
    ip = lambda k: float(np.interp(np.log(x), np.log(uc["T"]), uc[k]))
    delta, Cbp, rpp = ip("delta"), ip("Cb"), ip("r")
    B, B2 = float(Bmain(t)), float(Bconst(t)); Bs = [float(f(t)) for f in flex]; Blo, Bhi = min(Bs), max(Bs); Q = r["alpha"]*gb/B; Qf = Cb/(1 + delta); Qp = Cbp/(1 + delta)
    rows.append(dict(T=t, x=x, r_p=rp, r_p_paper=rpp, alpha=r["alpha"], Cb=Cb, lam_tr=r["alpha"]/Cb, B=B, B_const=B2, Q=Q, Q_lo=r["alpha"]*gb/Bhi, Q_hi=r["alpha"]*gb/Blo, B_lo=Blo, B_hi=Bhi, Q_constB=r["alpha"]*gb/B2,
                     Q_formula_same_r=Qf, Q_paper=Qp, ratio=Q/Qf, c=c, ImS0_T=r["ImS0_T"], dReS=r["dReS"], it=r["it"], err=r["err"]))
    print(f"{t:.2e}  {x:.1e}  {rp:.3f}  {rpp:.3f}   {r['alpha']:.3f}  {Cb:6.2f}   {r['alpha']/(Cb*lam0):.3f}   {B:.3f} [{Blo:.3f}-{Bhi:.3f}]   {Q:6.2f} [{r['alpha']*gb/Bhi:.2f}-{r['alpha']*gb/Blo:.2f}]   {Qf:6.2f}   {Qp:6.2f}   {Q/Qf:.3f}")
json.dump(dict(rows=rows, lam=lam0, gamma_b=gb), open(f"{out}/" + os.environ.get("QOUT", "q_direct.json"), "w"), indent=1)

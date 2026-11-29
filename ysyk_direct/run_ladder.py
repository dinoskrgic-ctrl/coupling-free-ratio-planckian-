"""Direct 2D Yukawa-SYK: T ladder. Matsubara saddle with the u -> inf constraint (free energy, thermal mass r),
then the real-axis solve at the same r (Kubo transport rate). usage: python3 run_ladder.py outdir g2 dtau T0 [part nparts [Tlo Thi nT]]"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.interpolate import interp1d
from ysyk_direct import Model
from ysyk_real import RGrid, solve_real, tau_tr
out = sys.argv[1]; g2 = float(sys.argv[2]); dtau = float(sys.argv[3]); T0 = float(sys.argv[4])
os.makedirs(out, exist_ok=True)
m = Model(g2=g2, dtau=dtau)
part, nparts = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 else (0, 1)
Tlo, Thi, nT = (float(sys.argv[7]), float(sys.argv[8]), int(sys.argv[9])) if len(sys.argv) > 9 else (3e-4, 1.2e-2, 17)
if os.path.exists(f"{out}/ref.json"):
    m.phi0sq = json.load(open(f"{out}/ref.json"))["phi0sq"]
else:
    t0 = time.time(); s0 = m.solve(T0, tol=1e-10)
    v = s0["gr"].v; i = v > 0; vv, PP = v[i], s0["P"][i]; o = np.argsort(vv); vv, PP = vv[o], PP[o]
    c0 = PP[0]/vv[0]
    Pf = interp1d(np.r_[0, vv], np.r_[0, PP], bounds_error=False, fill_value=(0, PP[-1]))
    m.phi0sq = float(m.phi2_T0(lambda x: Pf(x)))
    json.dump(dict(T0=T0, c0=c0, phi0sq=m.phi0sq, it=s0["it"], err=s0["err"], sec=time.time()-t0), open(f"{out}/ref.json", "w"))
    print("ref", T0, c0, m.phi0sq, s0["it"], round(time.time()-t0), flush=True)
Ts = np.exp(np.linspace(np.log(Tlo), np.log(Thi), nT))[::-1][part::nparts]
g = RGrid(L=48.0, N=2**23)   # L = 16 loses 1.5% of the electron weight (high-energy satellite from the nu^2 bosons wraps around)
S0 = None
for T in Ts:
    t0 = time.time(); s = m.solve(T, tol=1e-11, maxit=800)
    F, parts = m.free_energy(s)
    vv = s["gr"].v; k = np.argsort(np.abs(vv))[1]; c_T = s["P"][k]/abs(vv[k])
    re = solve_real(T, s["r"], g2=g2, grid=g, S0=S0, tol=1e-8); S0 = re["S"]
    tt = tau_tr(g, T, 1.0, re["S"]); i0 = g.i0; S = re["S"]
    slope = np.polyfit(g.w[i0-200:i0+201], S.real[i0-200:i0+201], 1)[0]
    cR = re["PiR"][i0+20].imag/g.w[i0+20]
    rec = dict(T=T, r=s["r"], Pi0=s["Pi0"], Pi0_real=float(re["PiR"][i0].real), F=F, **parts, it=s["it"], err=s["err"],
               c_matsu=float(c_T), c_real=float(cR), alpha=float(1/(tt*T)), ImS0_T=float(-S[i0].imag/T), dReS=float(-slope),
               it_real=re["it"], err_real=float(re["err"]), sec=round(time.time()-t0, 1))
    json.dump(rec, open(f"{out}/T_{T:.6e}.json", "w"))
    w = g.w; sel = np.abs(w) < 60*T
    np.savez_compressed(f"{out}/real_{T:.6e}.npz", w=w[sel], S=S[sel], Bs=re["Bs"][sel], X=re["X"][sel])
    print(json.dumps(rec), flush=True)

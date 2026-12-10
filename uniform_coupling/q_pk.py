"""Electron mass-enhancement part of the log in C/T, at fixed boson spectrum, by a smooth fit instead of a 3-point stencil.
lam_S(T') for the Fermi-contour a2F of the saddle at T, T' = T e^u, u in [-0.6, 0.6] (13 points), cubic fit in u;
B_PK = -(lam' + lam'') at u = 0 (units of gamma_b), separately for the uniform (glue) and random (leak) parts.
usage: python3 -I q_pk.py file.npz outdir"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, tb
fn, out = sys.argv[1], sys.argv[2]
d = dict(np.load(fn)); T = float(d["T"]); G2 = float(d["G2"]); ell = float(d["ell"])
tb.M2 = float(d["M2"]); g2, g2p = (1-ell)*G2, ell*G2
bath = tb.Bath(d); band = tb.Band(d)
ws = np.geomspace(1e-5, 6.0, 400)
glue, leak, Ntot, _, _ = tb.a2F_dos(bath, band, g2, g2p, ws, nfs=48, e0=0.0)
u = np.linspace(-0.6, 0.6, 13); rec = dict(file=os.path.basename(fn), ell=ell, T=T, N0_contour=Ntot)
for key, a2 in (("glue", glue), ("leak", leak)):
    L = np.array([tb.lamS(a2, ws, T*np.exp(x), nu=801, umax=60.0) for x in u])
    c = np.polyfit(u, L, 3)                                  # L = c0 u^3 + c1 u^2 + c2 u + c3
    rec[f"lam_{key}"] = float(c[3]); rec[f"B2_{key}"] = float(-(c[2] + 2*c[1])); rec[f"fitres_{key}"] = float(np.abs(np.polyval(c, u)-L).max())
json.dump(rec, open(f"{out}/pk_l{ell:g}_T{T:g}.json", "w")); print(json.dumps(rec), flush=True)

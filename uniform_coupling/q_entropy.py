"""Boson entropy and the total log coefficient B for each coupling mix ell, then Q.
Each boson mode q has D^-1(q, w + i0) = M_q - w^2 - i gam_q w/(1 - i w iGam_q),  M_q = M2 + J(2 + cos qx + cos qy)
(the continuation used by tb.py). Its entropy is the phase formula
   S_q = (1/pi) int_0^inf dx delta_q(x T) x / (4 sinh^2(x/2)),   delta_q = -arg D^-1(q, w + i0) in [0, pi],
which is s_B(w0/T) for an undamped mode at w0. S_b = average over the 64 x 64 q grid (one real boson per site).
Between the six saddle temperatures gam_q, iGam_q and M2/T are interpolated in ln T (cubic), S_b is evaluated on a
fine T grid, and C/T = dS/dT, B = -d(C/T)/dlnT.  For a flat band the electron terms of the Luttinger-Ward functional
cancel and the boson determinant carries the whole logarithm (paper Sec. III.A, App. C), so B_tot = B_boson + B_band.
Q = a / (B_tot/gamma_b),  eta_PK = (B_PK_glue + B_PK_leak)/B_boson  (share of the log that is electron mass enhancement).
usage: python3 -I q_entropy.py outdir"""
import sys, os, json, glob
import numpy as np
from scipy.interpolate import CubicSpline

out = sys.argv[1]; J = 1.0; n = 64
k = 2*np.pi*np.arange(n)/n; KX, KY = np.meshgrid(k, k, indexing="ij"); Mk = J*(2 + np.cos(KX) + np.cos(KY))
x = np.concatenate([np.geomspace(1e-5, 0.05, 200), np.linspace(0.05, 60, 1500)[1:]])
wx = x/(4*np.sinh(x/2)**2)

def S_boson(T, M2, gam, iGam):
    M = (M2 + Mk).ravel(); g = gam.ravel(); iG = iGam.ravel(); acc = np.zeros(M.size)
    for c0 in range(0, M.size, 512):
        sl = slice(c0, c0+512); w = x[None, :]*T
        Dinv = M[sl, None] - w**2 - 1j*g[sl, None]*w/(1 - 1j*w*iG[sl, None])
        dl = -np.angle(Dinv); dl = np.where(dl < 0, dl + 2*np.pi, dl)
        acc[sl] = np.trapezoid(dl*wx[None, :], x, axis=1)/np.pi
    return acc.mean()

pts = [json.load(open(f)) for f in glob.glob(f"{out}/pt_*.json")]
ells = sorted(set(p["ell"] for p in pts)); res = {}
for ell in ells:
    P = sorted([p for p in pts if p["ell"] == ell], key=lambda p: p["T"])
    Ts = np.array([p["T"] for p in P]); lT = np.log(Ts)
    B = [np.load(f"{out}/bath_l{ell:g}_T{p['T']:g}.npz") for p in P]
    lg = np.array([np.log(b["gam"]) for b in B]); iG = np.array([b["iGam"] for b in B]); m2t = np.array([float(b["M2"])/float(b["T"]) for b in B])
    sg = CubicSpline(lT, lg, axis=0); si = CubicSpline(lT, iG, axis=0); sm = CubicSpline(lT, m2t)
    Tf = np.exp(np.linspace(lT[0], lT[-1], 41))
    S = np.array([S_boson(t, sm(np.log(t))*t, np.exp(sg(np.log(t))), np.maximum(si(np.log(t)), 0)) for t in Tf])
    # check: entropy directly at the saddle temperatures equals the interpolated one
    S_nodes = np.array([S_boson(p["T"], p["M2"], b["gam"], b["iGam"]) for p, b in zip(P, B)])
    sS = CubicSpline(np.log(Tf), S); CT = sS(np.log(Tf), 1)/Tf
    sC = CubicSpline(np.log(Tf), CT); Bb = -sC(np.log(Tf), 1)
    rows = []
    for p in P:
        t = p["T"]; Bbos = float(np.interp(np.log(t), np.log(Tf), Bb)); gb = p["gamma_b"]
        pk = json.load(open(f"{out}/pk_l{ell:g}_T{t:g}.json"))
        p["B_PK_glue"], p["B_PK_leak"] = pk["B2_glue"], pk["B2_leak"]     # smooth-fit version (q_pk.py) replaces the 3-point stencil
        Bpk = p["B_PK_glue"] + p["B_PK_leak"]                           # units of gamma_b
        Btot = Bbos/gb + p["B_band"]
        rows.append(dict(T=t, a=p["a"], a_glue=p["a_glue"], a_leak=p["a_leak"], gamQ=p["gamQ"], gam_loc=p["gam_loc"],
                         B_boson=Bbos/gb, B_band=p["B_band"], B_PK=Bpk, B_PK_glue=p["B_PK_glue"], B_PK_leak=p["B_PK_leak"],
                         eta_PK=Bpk/(Bbos/gb), Q=p["a"]/Btot, Q_boson_only=p["a"]/(Bbos/gb), Q_PK=p["a"]/Bpk,
                         CT_boson=float(np.interp(np.log(t), np.log(Tf), CT))/gb))
    res[f"{ell:g}"] = dict(rows=rows, S_nodes=S_nodes.tolist(), S_interp_at_nodes=sS(lT).tolist(), Tf=Tf.tolist(), S=S.tolist(), B_fine=(Bb/P[0]["gamma_b"]).tolist())
json.dump(res, open(f"{out}/q_uniform.json", "w"), indent=1)
hdr = f"{'ell':>5} {'T':>7} {'a':>6} {'a_glue':>6} {'a_leak':>6} {'B_bos':>6} {'B_band':>6} {'B_PK':>6} {'eta_PK':>6} {'Q':>6} {'Q_PK':>6}"
print("B in units of gamma_b; a = Gamma_tr/T; Q = a/(B_boson + B_band)"); print(hdr)
for ell in ells:
    for r in res[f"{ell:g}"]["rows"][1:-1]:                              # end points of the spline derivative are not used
        print(f"{ell:5g} {r['T']:7.3f} {r['a']:6.2f} {r['a_glue']:6.2f} {r['a_leak']:6.2f} {r['B_boson']:6.2f} {r['B_band']:6.2f} {r['B_PK']:6.2f} {r['eta_PK']:6.2f} {r['Q']:6.2f} {r['Q_PK']:6.2f}")
    e = res[f"{ell:g}"]; print("   S at saddle T vs interpolated:", np.round(e["S_nodes"], 5), np.round(e["S_interp_at_nodes"], 5))

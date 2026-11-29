"""Q with a uniform + random Yukawa coupling, one lattice saddle at a time (correlated-paper solver, xi_L = 0).
For one saddle file (ell = g'^2/G^2, T) it computes, with the unchanged tb.py:
  a      = Gamma_tr/T from the linearised Boltzmann equation (uniform part momentum-resolved, random part local)
  N0     = density of states per spin per site at the Fermi level, gamma_b = (2 pi^2/3) N0
  B_PK   = log coefficient of C/T from the electrons' mass enhancement at fixed spectrum (Prange-Kadanoff), in units of gamma_b,
           for the uniform (glue) and random (leak) parts separately
and saves the continued boson parameters (gamma_q, 1/Gamma_q, M2) for the boson-entropy step (q_entropy.py).
usage: python3 -I q_point.py file.npz outdir"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, tb

fn, out = sys.argv[1], sys.argv[2]
t0 = time.time(); d = dict(np.load(fn)); T = float(d["T"]); G2 = float(d["G2"]); ell = float(d["ell"])
tb.M2 = float(d["M2"]); g2, g2p = (1-ell)*G2, ell*G2
bath = tb.Bath(d); band = tb.Band(d)
sh = tb.shells(band, T, 24, 33, 8)
with np.errstate(divide="ignore", invalid="ignore"):
    bt = tb.boltzmann(bath, sh, g2, g2p, which=("full", "glue", "leak") if g2 > 0 else ("full", "leak"))
    if g2 == 0: bt["Gtr_glue"] = 0.0
ws = np.geomspace(1e-5, 6.0, 300)
th = tb.thermo_shells2(bath, band, g2, g2p, T, ws)
rec = dict(file=os.path.basename(fn), ell=ell, T=T, M2=tb.M2, mu=float(d["mu"]),
           a=float(bt["Gtr_full"]/T), a_glue=float(bt["Gtr_glue"]/T), a_leak=float(bt["Gtr_leak"]/T),
           N0=th["N0"], gamma_b=2*np.pi**2/3*th["N0"],
           lamS_glue=th["glue"]["lamS"], lamS_leak=th["leak"]["lamS"],
           B_PK_glue=th["glue"]["B"], B_PK_leak=th["leak"]["B"], B_PK_glue_chk=th["glue"]["B_check"], B_PK_leak_chk=th["leak"]["B_check"],
           B_band=th["band"]["B"], gamQ=float(bath.gam64[32, 32]), gam_loc=float(bath.gam64.mean()),
           fitres=bath.fitres, frac_neg_b=bath.frac_neg_b, sec=round(time.time()-t0, 1))
tag = f"l{ell:g}_T{T:g}"
np.savez_compressed(f"{out}/bath_{tag}.npz", T=T, ell=ell, M2=tb.M2, gam=bath.gam64, iGam=bath.iGam64, N0=th["N0"])
with open(f"{out}/pt_{tag}.json", "w") as f: json.dump(rec, f)
print(json.dumps(rec), flush=True)

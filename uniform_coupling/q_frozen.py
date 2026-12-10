"""Boson log coefficient at frozen damping: at each saddle T0 keep gamma_q, 1/Gamma_q fixed and M2 = (M2/T)_0 T (thermal mass lock),
S(T0 e^u) on u in [-0.3, 0.3] (7 points), cubic fit, B = (S' - S'')/T0 in units of gamma_b. This is the analogue of the paper's App. C,
where the damping is a fixed constant. usage: python3 -I q_frozen.py outdir"""
import sys, json, glob, numpy as np
sys.argv = [sys.argv[0], "out"] if len(sys.argv) < 2 else sys.argv
exec(open("q_entropy.py").read().split("pts = [json.load")[0])   # reuse S_boson and grids
res = {}
for f in sorted(glob.glob(f"{out}/pt_*.json")):
    p = json.load(open(f)); b = np.load(f"{out}/bath_l{p['ell']:g}_T{p['T']:g}.npz"); T0 = p["T"]; m = p["M2"]/T0
    u = np.linspace(-0.3, 0.3, 7); S = np.array([S_boson(T0*np.exp(x), m*T0*np.exp(x), b["gam"], b["iGam"]) for x in u])
    c = np.polyfit(u, S, 3); S1, S2 = c[2], 2*c[1]
    Bf = (S1 - S2)/T0/p["gamma_b"]; CTf = S1/T0/p["gamma_b"]
    res[f"l{p['ell']:g}_T{T0:g}"] = dict(ell=p["ell"], T=T0, B_frozen=float(Bf), CT_frozen=float(CTf))
json.dump(res, open(f"{out}/frozen.json", "w"), indent=1)
for k in sorted(res, key=lambda k: (res[k]["ell"], res[k]["T"])): print(k, round(res[k]["B_frozen"], 3), round(res[k]["CT_frozen"], 3))

"""Every number of paper v12 Sec. III.C, Fig. 6 and App. E, from the analysed ladders (run analyze2.py first).
usage: python3 -I summary.py   (from ysyk_direct/)"""
import json, numpy as np
gb = 2*np.pi/3; XMAX = 1.9e-3          # window shown in Fig. 6: cT/Lambda <= 1.9e-3
D = {g: json.load(open(f"out/{k}/q_direct.json")) for g, k in ((10, "v2"), (20, "g20"))}
for g, d in D.items():
    R = [r for r in d["rows"] if r["x"] <= XMAX]; lam = d["lam"]
    Q = [r["Q"] for r in R]; ratio = [r["Q"]/r["Q_formula_same_r"] for r in R]
    a = [r["alpha"]/(r["Cb"]*lam) for r in R]; b = [r["B"]/(gb*lam) for r in R]
    rex = [r["r_p"]/r["r_p_paper"] - 1 for r in R]
    print(f"g^2={g}: lambda={lam:.4f}  c(T->0) = pi g^2 N0^2 = {np.pi*g*(2/np.pi)**2:.2f}")
    print(f"  cT/Lambda {R[0]['x']:.2e} .. {R[-1]['x']:.2e};  Q {Q[0]:.2f} -> {Q[-1]:.2f};  Q/Q_conf {min(Q)/4.913:.2f}-{max(Q)/4.913:.2f}")
    print(f"  alpha/(C_b lam) {a[0]:.4f} (lowest T) .. {a[-1]:.4f} (highest T)")
    print(f"  B/(gamma_b lam) {min(b):.3f}-{max(b):.3f}")
    print(f"  Q_direct/Q_formula {min(ratio):.3f}-{max(ratio):.3f}  (formula overestimates by {100*(1/max(ratio)-1):.1f}-{100*(1/min(ratio)-1):.1f}%)")
    print(f"  r above the saddle of App. C by {100*min(rex):.1f}-{100*max(rex):.1f}%")
    print(f"  damping c {R[0]['c']:.2f} -> {R[-1]['c']:.2f}  ({100*(1-R[-1]['c']/R[0]['c']):.1f}% decrease)")
    print(f"  B fit-form spread: lowest T {100*(R[0]['B_lo']/R[0]['B']-1):+.1f}/{100*(R[0]['B_hi']/R[0]['B']-1):+.1f}%, highest T {100*(R[-1]['B_lo']/R[-1]['B']-1):+.1f}/{100*(R[-1]['B_hi']/R[-1]['B']-1):+.1f}%")
    print("  Table rows (T, cT/Lam, r (saddle), alpha/C_b lam, B/gamma_b lam, Q, formula, c):")
    for r in R:
        print(f"    {r['T']:.2e} {r['x']:.1e} {r['r_p']:.3f} ({r['r_p_paper']:.3f}) {r['alpha']/(r['Cb']*lam):.3f} {r['B']/(gb*lam):.3f} {r['Q']:.2f} {r['Q_formula_same_r']:.2f} {r['c']:.2f}")
# coupling collapse at common cT/Lambda
xa = np.array([r["x"] for r in D[10]["rows"]]); xb = np.array([r["x"] for r in D[20]["rows"]])
qa = np.array([r["Q"] for r in D[10]["rows"]]); qb = np.array([r["Q"] for r in D[20]["rows"]])
xs = np.geomspace(max(xa[0], xb[0]), XMAX, 40)
diff = np.interp(np.log(xs), np.log(xb), qb)/np.interp(np.log(xs), np.log(xa), qa) - 1
print(f"coupling doubled: max |Q(20)/Q(10) - 1| over cT/Lambda {xs[0]:.1e}-{xs[-1]:.1e} = {100*np.abs(diff).max():.1f}%")
# time-step check (g^2 = 10): B with F at dtau = 0.01 vs 0.02
try:
    d1 = json.load(open("out/v2/q_direct_Fdt0.01.json")); B1 = {round(r["T"], 12): r["B"] for r in d1["rows"]}
    dev = [abs(B1[round(r["T"], 12)]/r["B"] - 1) for r in D[10]["rows"] if r["x"] <= XMAX and round(r["T"], 12) in B1]
    print(f"time step 0.01 vs 0.02 (g^2=10): max |dB/B| = {100*max(dev):.2f}%")
except FileNotFoundError:
    print("time-step check: run analyze2.py with out/v2_dt01/F2_dt0.01.npy first (QOUT=q_direct_Fdt0.01.json)")
# boson formula (fixed damping and with the drift of c) vs the direct B, g^2 = 10 (needs ../outputs/ysyk_bos_formula.txt)
import re, os
f = os.path.join("..", "outputs", "ysyk_bos_formula.txt")
if os.path.exists(f):
    txt = open(f).read().split("c(T) from saddle"); d = D[10]
    T = np.array([r["T"] for r in d["rows"]]); B = np.array([r["B"] for r in d["rows"]])
    for lab, part in (("fixed damping", txt[0]), ("with c(T) drift", txt[1])):
        out = []
        for t, bf in re.findall(r"T=([0-9.e+-]+) B_boson_formula=([0-9.]+)", part):
            bd = np.interp(np.log(float(t)), np.log(T), B); out.append(100*(bd/float(bf) - 1))
        print(f"B_direct vs boson formula ({lab}): direct is {min(out):+.1f} to {max(out):+.1f}% relative to the formula")

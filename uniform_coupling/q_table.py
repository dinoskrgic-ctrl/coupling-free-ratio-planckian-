"""Final table: Q for each coupling mix ell and temperature (interior T only).
Q_once = a / B_PK               (log counted once = electron mass enhancement at fixed spectrum; this is what the random coupling gives, b ~ 1)
Q_low  = a / (B_PK + B_frozen)  (if the boson's own entropy adds on top of the mass enhancement)
usage: python3 -I q_table.py outdir"""
import sys, json, glob
out = sys.argv[1]; fr = json.load(open(f"{out}/frozen.json")); rows = []
for f in sorted(glob.glob(f"{out}/pt_*.json")):
    p = json.load(open(f)); k = json.load(open(f"{out}/pk_l{p['ell']:g}_T{p['T']:g}.json")); z = fr[f"l{p['ell']:g}_T{p['T']:g}"]
    Bpk = k["B2_glue"] + k["B2_leak"]
    rows.append(dict(ell=p["ell"], T=p["T"], a=p["a"], a_glue=p["a_glue"], a_leak=p["a_leak"], B_PK_glue=k["B2_glue"], B_PK_leak=k["B2_leak"],
                     B_PK=Bpk, B_boson_frozen=z["B_frozen"], b_ratio=z["B_frozen"]/Bpk, Q_once=p["a"]/Bpk, Q_low=p["a"]/(Bpk+z["B_frozen"]),
                     Q_uniform_part=(p["a_glue"]/k["B2_glue"] if k["B2_glue"] > 0 else None), Q_random_part=(p["a_leak"]/k["B2_leak"] if k["B2_leak"] > 0 else None)))
rows.sort(key=lambda r: (r["ell"], r["T"])); json.dump(rows, open(f"{out}/q_table.json", "w"), indent=1)
print(f"{'ell':>5} {'T':>6} {'a':>5} {'B_PK':>5} {'B_bos':>5} {'b':>5} {'Q_once':>6} {'Q_low':>6}")
for r in rows:
    if r["T"] in (0.005, 0.028): continue
    print(f"{r['ell']:5g} {r['T']:6.3f} {r['a']:5.2f} {r['B_PK']:5.2f} {r['B_boson_frozen']:5.2f} {r['b_ratio']:5.2f} {r['Q_once']:6.2f} {r['Q_low']:6.2f}")

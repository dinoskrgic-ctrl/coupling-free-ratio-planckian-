"""Numbers of paper v12 Sec. III.D ("A uniform coupling"), from out/q_table.json (run q_frozen.py and q_table.py first)."""
import json
rows = json.load(open("out/q_table.json"))
print("T = 0.01 t: Q (log counted once) vs uniform share 1 - ell of the coupling variance")
for r in sorted([r for r in rows if abs(r["T"] - 0.01) < 1e-9], key=lambda r: -r["ell"]):
    print(f"  uniform share {1-r['ell']:.2f}: Q = {r['Q_once']:.2f}   random-channel ratio a/B = {r['Q_random_part'] or float('nan'):.2f}   uniform-channel ratio = {r['Q_uniform_part'] or float('nan'):.2f}")
rp = [r["Q_random_part"] for r in rows if r["Q_random_part"] and abs(r["T"]-0.01) < 1e-9]
up = [r["Q_uniform_part"] for r in rows if r["Q_uniform_part"] and abs(r["T"]-0.01) < 1e-9]
print(f"random channel alone: {min(rp):.1f}-{max(rp):.1f};  uniform channel alone: {min(up):.1f}-{max(up):.1f}")

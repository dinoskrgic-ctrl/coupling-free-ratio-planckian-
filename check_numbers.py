"""Checks every number printed in paper/entropy_v15.tex against the outputs of run_all.sh.
A number counts as reproduced if some number in outputs/*.txt equals it to the precision printed in the paper.
Numbers that are not computed here (published inputs, experimental conditions, parameters we chose, identifiers)
are listed in NOT_COMPUTED with the reason. Anything else is reported as UNEXPLAINED (should be none).
Caveat: the match is by value, so a coincidental match is possible; NUMBERS.md gives the specific source of each result."""
import re, glob, os, bisect
ROOT = os.path.dirname(os.path.abspath(__file__))
pool = {}
for f in sorted(glob.glob(os.path.join(ROOT, "outputs", "*.txt"))):
    if os.path.basename(f) in ("check_numbers.txt", "ENVIRONMENT.txt"): continue
    for x in re.findall(r"\d*\.\d+(?:[eE][-+]?\d+)?|\d+(?:[eE][-+]?\d+)?", open(f, errors="ignore").read()):
        try: pool.setdefault(abs(float(x)), set()).add(os.path.basename(f))
        except ValueError: pass
keys = sorted(pool)
def where(tok):
    v = float(tok); mant, _, ex = tok.partition("e")
    d = len(mant.split(".")[1]) if "." in mant else 0; h = 0.5*10**(-d)*10**int(ex or 0) + 1e-15*max(1, abs(v))
    i = bisect.bisect_left(keys, v - h); out = set()
    while i < len(keys) and keys[i] <= v + h: out |= pool[keys[i]]; i += 1
    return out
NOT_COMPUTED = {
 # published inputs and experimental conditions (Table VIII, Secs. I, IV, App. F/G)
 "0.21": "doping", "0.22": "doping", "0.23": "doping / coupling g of Ref. Michon2023", "0.24": "doping", "0.25": "doping / t'/t", "0.26": "doping",
 "0.12": "reference doping / t'/t", "0.20": "t'/t of a published band", "0.03": "t_z/t_1 of a published band", "0.84": "published fit exponent (Smit 2021)",
 "3.5": "published beta (Reber 2019)", "0.5": "published error / temperature", "0.63": "published slope (Michon 2023)", "0.61": "slope read from figure",
 "0.616": "fitted slope range of the digitized optics", "0.635": "fitted slope range of the digitized optics", "0.625": "mid value of 0.616-0.635",
 "1.66": "ratio quoted in Michon 2023", "1.47": "ratio quoted in Michon 2023", "3.40": "conformal value quoted in Michon 2023",
 "2.0": "published B (Girod 2021) / exponent", "2.2": "published B", "2.1": "published B", "3.89": "published band gamma_b", "11.0": "published band gamma_b (Nd-LSCO)",
 "1.2": "published ADMR rate", "7.4": "published slope (Nd-LSCO)", "0.8": "published ADMR calibration factor / error", "0.75": "slope read from figure",
 "4.2": "stated reference line (Michon 2019)", "3.6": "stated reference line (Michon 2019) / photoemission", "4.14": "digitization check (extract_michon2019_curves.py, needs the arXiv PDF)",
 "3.62": "digitization check (extract_michon2019_curves.py, needs the arXiv PDF)", "700": "3,700 digitized points (extraction step)",
 "13.5": "guide line read from figure", "0.629": "guide line read from figure", "246": "3,246 digitized points (extraction step)",
 "16": "magnetic field (T)", "18": "magnetic field (T)", "33": "magnetic field (T)", "48": "magnetic field (T)", "7.9": "magnetic field (T)",
 "20": "temperature (K) / coupling g^2", "27": "temperature (K)", "30": "temperature (K)", "40": "temperature (K)", "50": "temperature (K) / cutoff Lambda",
 "75": "temperature (K)", "80": "frequency window", "85": "temperature (K)", "100": "temperature (K)", "200": "temperature (K)", "300": "temperature (K)",
 "205": "temperature (K, Smit 2021)", "150": "energy (meV)", "195": "energy (meV)", "70": "energy (meV)", "32": "T_c (K)",
 "0.55": "temperature (K) / conversion quoted in Michon 2023", "0.56": "temperature (K)", "1.0": "temperature (K)", "1.7": "temperature (K)", "1.4": "temperature (K)",
 "4.4": "range read from figure", "5.9": "range read from figure", "6.6": "layer spacing (Angstrom)", "0.9": "k_B T in meV at 10 K / published alpha*",
 "127": "published gamma (Sr3Ru2O7)", "17": "per-decade range / b for CeCoIn5 (rough estimate, Pracht 2026 inputs)", "29": "range of b for CeCoIn5", "13": "range of b for CeCoIn5",
 "3.3": "published gamma_b (CeCoIn5)", "12.5": "carrier density (nm^-3) / C_b bound", "60": "percentage", "25": "percentage",
 "0.65": "published relaxation rate (Arpaia)", "2.9": "published relaxation rate (Radaelli 2026)", "9.8": "published mass (m0, Legros 2019)", "13.8": "gamma from that mass",
 "0.7": "published alpha* (Legros 2019)", "0.4": "published error", "0.3": "parameter (U, u rho, error)", "0.17": "parameter U", "0.05": "parameter U_f",
 "0.1": "parameter", "0.6": "parameter / width", "0.002": "T/U_f range", "0.08": "T/U_f range", "0.02": "time step", "0.01": "time step / temperature",
 "1.5": "parameter / exponent", "1.8": "parameter", "2310363": "NSF grant number", "1.104": "chosen r (beta = 2), reproduced in v12_numbers_extra.txt",
 "8.20": "equation number in Esterlis et al. 2021", "61": "equation number in Maebashi-Varma 2025",
 # v15 additions (v13/v14 text): published inputs and derived values
 "5.17": "closed form pi^3/6 = 5.168 (elastic ceiling, App. elastic; table in v13_conformal_ceiling.txt)",
 "140": "derived: Q is proportional to gamma_b at fixed omega_p, so CeCoIn5 Q = 0.18 -> 4.91 needs gamma_b ~ 140 (hand calculation, CHANGES_v14.md)",
 "37": "R_opt 5.7-6.4 over 4.69 (v14_n3_band.txt): 21-37 percent", "28": "1 - (0.72-0.84) from v14_route2.txt geometry check: 16-28 percent",
 "99": "published (Michon 2019, Eu-LSCO C/T at 8 T, percent of normal state)", "582": "published plasma energy (Michon 2023)",
 "160": "published tight-binding t (Grissonnanche 2021)", "0.151": "published B (CeCoIn5 input)", "1.39": "published B (Ce3Pd20Si6)",
 "0.578": "published B (CeCu5.9Au0.1)", "59": "published resistivity slope (YbAgGe)", "36": "published B (Sr3Ru2O7, Rost 2011)",
}
tex = open(os.path.join(ROOT, "paper", "entropy_v15.tex")).read()
body = tex[tex.index("\\begin{abstract}"):]
body = re.sub(r"%.*", "", body); body = re.sub(r"\\(label|ref|cite)\{[^}]*\}", "", body)
body = re.sub(r"\\begin\{tabular\}\{[^}]*\}", "", body); body = re.sub(r"\\includegraphics\[[^]]*\]\{[^}]*\}", "", body)
seen, ok, nc, bad = set(), 0, 0, []
# a\times10^{b} -> one float token, so the mantissa is matched as the full number
body = re.sub(r"(\d+(?:\.\d+)?)\s*\\times\s*10\^\{?(-?\d+)\}?", lambda m: repr(float(m.group(1)+"e"+m.group(2))) if "." in m.group(1) else m.group(0), body)
for m in re.finditer(r"(?<![\d.^_{])(\d+\.\d+(?:e-?\d+)?|\d+)(?![\d.\w}])", body):
    t = m.group(1)
    if ("." not in t and int(t) <= 12) or t in seen: continue
    seen.add(t); w = where(t)
    if w: ok += 1
    elif t in NOT_COMPUTED: nc += 1
    else: bad.append((t, body[max(0, m.start()-60):m.end()+25].replace("\n", " ")))
print(f"distinct numbers in the paper (integers above 12 and all decimals): {len(seen)}")
print(f"  reproduced by run_all.sh outputs: {ok}")
print(f"  not computed (published inputs, conditions, parameters, identifiers): {nc}")
print(f"  UNEXPLAINED: {len(bad)}")
for t, c in bad: print(f"    {t:>9} | {c}")
print("\nper-number sources:")
for t in sorted(seen, key=float):
    w = where(t); print(f"  {t:>10}  " + (", ".join(sorted(w))[:150] if w else "not computed: " + NOT_COMPUTED.get(t, "UNEXPLAINED")))

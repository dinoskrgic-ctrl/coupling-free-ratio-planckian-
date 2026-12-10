"""Majors 2-4: LSCO p=0.24 numbers with the paper's inputs (Michon 2023 band, Girod 2021 B)."""
gb, B, dB = 3.89, 2.2, 0.3
for a in (5.0, 5.7): print(f"Q(alpha={a}) = {a*gb/B:.2f}  [{a*gb/(B+dB):.2f}-{a*gb/(B-dB):.2f}]")
for lam in (0.40, 0.46):
    e = gb*lam/B; print(f"eta(lam={lam}) = {e:.3f}  [{gb*lam/(B+dB):.3f}-{gb*lam/(B-dB):.3f}];  band factor for eta=0.93-0.99: {0.93/e:.2f}-{0.99/e:.2f}")
f = (0.93/(gb*0.40/B), 0.99/(gb*0.40/B)); print(f"Q at that factor: {8.84*f[0]:.1f}-{10.08*f[1]:.1f}")
# Major 3: low-T slope on the same crystal (16 T, 20-40 K, 0.61) and p=0.23 48 T (0.75); dc conversion 5.7 <-> A=0.63
for A, lab in ((0.61, "same crystal 16 T 20-40 K"), (0.75, "p=0.23 48 T 1.4-30 K (other crystal)")):
    a = 5.7*A/0.63; print(f"low-T alpha={a:.2f} ({lab}): Q = {a*gb/B:.1f} (B=2.2), {a*gb/2.0:.1f} (B=2.0)")
# field-predicted rise of C_b from optics window (~50-300 K, log-centre ~120 K) to the C/T window (~1-10 K, centre ~3 K)
import math; dec = math.log10(120/3)
print(f"decades between windows: {dec:.2f}; predicted C_b rise at 3-17%/decade: {1.03**dec-1:.0%}-{1.17**dec-1:.0%}")
print("measured same-crystal slope change 50-300 K -> 20-40 K: 0.63 -> 0.61 = -3% (rises 0.626@47 K to 0.637@77 K, i.e. falls on cooling)")
# Major 4: band factor with alpha co-varying (dc route alpha ~ A*K_band) vs fixed alpha; from paper/v6/repro/outputs/band_dos.txt
tb = {"Michon": (1.651, 212), "-0.12": (1.437, 217), "-0.20": (1.845, 209), "-0.25": (2.566, 206), "Yoshida": (2.648, 230), "ADMR": (2.612, 228)}
N0, K0 = tb["Michon"]
print("band       gamma_b factor (alpha fixed)   N0*K factor (alpha ~ K co-varies)")
for k, (N, K) in tb.items(): print(f"{k:10s} {N/N0:6.2f}                         {N*K/(N0*K0):6.2f}")

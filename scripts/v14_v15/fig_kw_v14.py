"""Kadowaki-Woods-style data figure for v14: x = B per volume (coefficient of ln(1/T) in C/T),
y = alpha*gamma_b per volume (dc transport rate in units of kB T/hbar times the band Sommerfeld coefficient).
Q = y/x, so lines of constant Q are diagonals. Same style as fig_map_v14 (scienceplots, Okabe-Ito colours:
green = conformal, blue = Yukawa-SYK, grey = cuprates, vermillion = Kondo lattices).
Inputs: q_classes thread (2026-12-01, /mnt/project-files/q_classes/scripts/plot_kw.py), with one change:
CeCoIn5 B = 400 mJ/K^2 mol per ln, read from Bianchi et al. PRL 91, 257001 (2003) Fig. 1a at 5 T between 0.1 and 1 K
(the window of the T-linear resistivity), instead of the 220 implied by v12 (which matches only the 1-2.5 K slope).
alpha*gamma_b does not depend on B, so only x and Q move."""
import os, sys, json
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scienceplots  # noqa
plt.style.use(["science", "no-latex"])
plt.rcParams.update({"font.size": 8, "axes.labelsize": 10.5, "xtick.labelsize": 9, "ytick.labelsize": 9,
                     "mathtext.fontset": "cm", "savefig.dpi": 300})
CONF, BOS, CUP, RU, KON, FM = "#009E73", "#0072B2", "0.2", "#CC79A7", "#D55E00", "#E69F00"
NA = 0.60221  # (mJ/K^2 mol) / (A^3 per unit) -> mJ/K^2 cm^3
QS = 4*np.pi**3/(21*1.2020569031595942)
# v15 (2026-12-07 audit): explicit B ranges from the sources/fit windows of App. F (+-15% only where the source gives none);
# Bi2201 dropped (linear only above 25 K); LSCO 0.24 at Eq. QLSCO 10.1, bar = the two slopes (9.8 at 16 T);
# LSCO 0.25 slope interpolated from Legros 2019 (8.75 Ohm/K), bar = bands t'/t = -0.12 to -0.20; Nd/Eu-LSCO +-25% geometry.
# name, family, B [mJ/K^2 mol-unit per ln], B_lo, B_hi, V per unit [A^3], Q (at B), Q_lo, Q_hi (B fixed)
R = [
 ("LSCO $p=0.24$", "cu", 2.2, 1.9, 2.5, 94.3, 10.1, 9.8, 10.1),
 ("LSCO $p=0.25$", "cu", 2.1, 1.8, 2.4, 94.3, 9.35, 8.44, 10.2),
 ("Nd-LSCO", "cu", 2.87, 2.87, 3.02, 93.3, 9.0, 6.7, 11.3),
 ("Nd-LSCO (ADMR)", "cu_open", 2.87, 2.87, 3.02, 93.3, 4.5, 3.0, 6.0),
 ("Eu-LSCO", "cu", 2.63, 2.56, 2.70, 93.3, 6.6, 4.9, 8.3),
 (r"Sr$_3$Ru$_2$O$_7$", "ru", 36, 36/1.15, 36*1.15, 78.3, 4.7, 3.7, 6.1),
 (r"CeCu$_{5.9}$Au$_{0.1}$", "ko", 578, 578/1.15, 578*1.15, 105, 1.8, 0.4, 3.6),
 # YbRh2Si2: parabolic band 0.17-1.09, LuRh2Si2 gamma 6.5 (Friedemann 2013) 0.85-3.4; plotted 0.6 (0.17-3.4). B data 0.14-0.17 J.
 (r"YbRh$_2$Si$_2$", "ko", 151, 140, 170, 79.1, 0.6, 0.17, 3.4),
 # CeCoIn5: sister band, w_p 3.7 eV (Lee 2023), gamma_b 3.3-10 (LaCoIn5 masses <= 1.2 m_e, Hall 2009); B 0.40 (0.1-1 K), 0.22 (1-2.5 K)
 (r"CeCoIn$_5$", "ko", 400, 220, 400, 160.7, 0.18, 0.10, 0.40),
 ("YbAgGe", "ko", 318, 220, 460, 59.4, 0.29, 0.073, 1.13),
 (r"Ce$_3$Pd$_{20}$Si$_6$", "ko", 1329, 1329, 1390, 463, 0.27, 0.22, 0.32),
 (r"Ce$_2$PdIn$_8$", "ko", 195, 190, 200, 268, 0.38, 0.096, 1.78),
 (r"CeRh$_6$Ge$_4$", "fm", 290, 280, 300, 170.4, 0.043, 0.010, 0.115),
]
sty = {"cu": (CUP, "o", CUP), "cu_open": (CUP, "o", "white"), "ru": (RU, "D", RU), "ko": (KON, "s", KON), "fm": (FM, "^", FM)}
fig, a = plt.subplots(figsize=(3.375, 3.0))
X0, X1, Y0, Y1 = 0.01, 30, 0.04, 40
xs = np.logspace(np.log10(X0), np.log10(X1), 50)
a.fill_between(xs, 9*xs, 12*xs, color=BOS, alpha=0.18, lw=0, zorder=0)
a.plot(xs, QS*xs, color=CONF, lw=0.9, ls="--", zorder=1)
for q in (1, 0.1):
    a.plot(xs, q*xs, color="0.6", lw=0.55, ls="--", zorder=1)
def diag_label(x, q, txt, color, fac, fs=6.0):
    """Text along the diagonal y = q x, rotated to its on-screen angle."""
    p1 = a.transData.transform((x, q*x)); p2 = a.transData.transform((x*2, q*x*2))
    ang = np.degrees(np.arctan2(p2[1]-p1[1], p2[0]-p1[0]))
    a.text(x, q*x*fac, txt, color=color, fontsize=fs, ha="center", va="center", rotation=ang, rotation_mode="anchor", zorder=5)
a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(X0, X1); a.set_ylim(Y0, Y1)
fig.canvas.draw()
out = []
for name, fam, B, Blo, Bhi, V, q, lo, hi in R:
    c, m, fc = sty[fam]
    x = B/(V*NA); y = q*x
    a.errorbar(x, y, xerr=[[x*(1-Blo/B)], [x*(Bhi/B-1)]], yerr=[[y-lo*x], [hi*x-y]], fmt="none", ecolor=c,
               elinewidth=0.6, capsize=0, zorder=2)
    a.plot(x, y, m, ms=3.4 if m != "D" else 3.0, mfc=fc, mec=c if fam != "ko" else "k", mew=0.5 if fam != "cu_open" else 0.7, zorder=3)
    out.append(dict(material=name, family=fam, B_mJ_per_mol_ln=B, V_A3=V, B_per_cm3=x, alpha_gamma_b_per_cm3=y, Q=q, Q_lo=lo, Q_hi=hi))
P = {o["material"]: (o["B_per_cm3"], o["alpha_gamma_b_per_cm3"]) for o in out}
def lab(name, txt, dx, dy, color, ha="left", line=False):
    x, y = P[name]
    a.annotate(txt, (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=7, color=color, ha=ha, va="center",
               arrowprops=dict(arrowstyle="-", lw=0.35, color="0.5", shrinkA=0, shrinkB=2) if line else None, zorder=6,
               bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.85))
diag_label(0.15, 10.5, "Yukawa-SYK", BOS, 1.0, fs=6.2)
diag_label(0.2, QS, r"$Q=4.91$", CONF, 0.62, fs=6.2)
diag_label(17, 1, r"$Q=1$", "0.4", 1.45)
diag_label(17, 0.1, r"$Q=0.1$", "0.4", 1.45)
a.text(0.033, 0.075, "cuprates", color=CUP, fontsize=7.4, ha="center", va="center")
lab(r"Sr$_3$Ru$_2$O$_7$", r"Sr$_3$Ru$_2$O$_7$", -5, 4, RU, ha="right")
lab(r"CeCu$_{5.9}$Au$_{0.1}$", r"CeCu$_{5.9}$Au$_{0.1}$", -5, 0, KON, ha="right")
lab("YbAgGe", "YbAgGe", -5, 5, KON, ha="right")
lab(r"YbRh$_2$Si$_2$", r"YbRh$_2$Si$_2$", -14, -20, KON, ha="right", line=True)
lab(r"Ce$_3$Pd$_{20}$Si$_6$", r"Ce$_3$Pd$_{20}$Si$_6$", 5, 2, KON)
lab(r"CeCoIn$_5$", r"CeCoIn$_5$", 5, -7, KON)
lab(r"Ce$_2$PdIn$_8$", r"Ce$_2$PdIn$_8$", -5, -5, KON, ha="right")
lab(r"CeRh$_6$Ge$_4$", r"CeRh$_6$Ge$_4$ (FM)", 5, 0, FM)
fmt = matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}")
a.xaxis.set_major_formatter(fmt); a.yaxis.set_major_formatter(fmt)
a.set_xlabel(r"$B$ (mJ K$^{-2}$ cm$^{-3}$)")
a.set_ylabel(r"$\alpha\gamma_b$ (mJ K$^{-2}$ cm$^{-3}$)")
d = sys.argv[1] if len(sys.argv) > 1 else "."
fig.savefig(os.path.join(d, "fig_kw_v14.pdf")); fig.savefig(os.path.join(d, "fig_kw_v14.png"), dpi=200)
json.dump(out, open(os.path.join(d, "kw_points_v14.json"), "w"), indent=1)
for o in out: print(f"{o['material']:26s} x={o['B_per_cm3']:.4f} y={o['alpha_gamma_b_per_cm3']:.4f} Q={o['Q']:.3g} ({o['Q_lo']:.2g}-{o['Q_hi']:.2g})")

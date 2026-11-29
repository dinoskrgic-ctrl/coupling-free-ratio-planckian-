"""Fig. 3 of paper v12 (file fig1_map_v11.pdf): the simplified (beta, eta) map, unchanged since v11. Fewer elements than v10's fig1_map:
Q contours, conformal point, Yukawa-SYK boson, one family of slow baths with own dynamics (MFL point),
LSCO p = 0.24 region, photoemission beta range as a vertical band. Nd-LSCO boxes and Kondo band removed
(they are in the Q figure and the text)."""
import os, sys, json
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scienceplots  # noqa
from scipy.spatial import ConvexHull
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
from bath import S0, QS, arctan_table, beta_of_Cb

plt.style.use(["science", "no-latex"])
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "mathtext.fontset": "cm", "savefig.dpi": 300})
CONF, BOS, DATA = "#009E73", "#0072B2", "0.2"
GAMMA_B, ALPHA, LAM, B_LSCO = 3.89, (5.0, 5.7), (0.40, 0.46), (1.9, 2.2, 2.5)

rs, be, cb = arctan_table(); o = np.argsort(be); be, cb = be[o], cb[o]
fig, a = plt.subplots(figsize=(3.375, 2.8))
xb = np.linspace(1.4, 5.25, 220); cbx = np.interp(xb, be, cb)

a.axhspan(1.0, 1.3, color="0.9", lw=0, zorder=0)
a.text(5.2, 1.15, r"not reachable ($\eta>1$)", fontsize=6.3, color="0.4", va="center", ha="right")
a.axvspan(3.0, 4.0, color="0.5", alpha=0.08, lw=0, zorder=0)
a.text(3.5, 0.04, "photoemission $\\beta$\n(Bi-based cuprates)", fontsize=5.8, color="0.35", ha="center", va="bottom")

for Q in (QS, 7, 10, 13):
    y = Q/cbx; m = y < 1.27
    conf = abs(Q-QS) < 1e-6
    a.plot(xb[m], y[m], color=CONF if conf else "0.6", lw=0.9 if conf else 0.55, ls="--", zorder=1)
    xl = float(np.interp(1.22, (Q/cbx)[::-1], xb[::-1])) if Q > 5 else None
    if xl is None:
        a.text(4.6, Q/np.interp(4.6, xb, cbx)+0.015, r"$Q=4.91$", fontsize=5.8, color=CONF, ha="left", va="bottom")
    else:
        a.text(xl+0.04, 1.22, rf"$Q={Q}$", fontsize=5.8, color="0.4", ha="left", va="center")

# slow baths with dynamics of their own: w = min(1, x/s); MFL point s = 1
ss = np.linspace(0.45, 1.6, 30)
bb = np.array([S0((lambda s_: (lambda x: min(1.0, x/s_)))(s_)) for s_ in ss]); ee = 1/(1+3*(ss**2/6)/np.pi**2)
m = (bb > 1.4) & (bb < 5.25)
a.plot(bb[m], ee[m], color="0.25", lw=0.9, ls=(0, (1, 1.2)), zorder=3)
bm = S0(lambda x: min(1.0, x)); em = 1/(1+0.5/np.pi**2)
a.plot(bm, em, "o", ms=3.4, mfc="white", mec="0.25", mew=0.7, zorder=7)
a.annotate("marginal Fermi liquid", (bm, em), xytext=(3.85, 0.865), fontsize=5.8, color="0.25", ha="left",
           va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color="0.4"), zorder=7)
a.text(2.25, 0.80, "slow baths with\ndynamics of their own", fontsize=5.8, color="0.25", ha="left", va="center")

# Yukawa-SYK boson along the large-M saddle
d = json.load(open(os.path.join(H, "..", "data", "universal_curves.json")))
for k in d:
    T = np.array(d[k]["T"])[2:-2]; mm = (T >= 1e-5) & (T <= 1e-2)
    b_ = np.array(d[k]["beta"])[2:-2][mm]; e_ = 1/(1+np.array(d[k]["delta"])[2:-2][mm])
    a.plot(b_, e_, color=BOS, lw=2.0 if k == "Ec1.0_u1000" else 0.8, alpha=0.9, solid_capstyle="round", zorder=4)
a.text(2.45, 1.035, "Yukawa-SYK boson", color=BOS, fontsize=6.3, ha="left", va="bottom")

# LSCO p = 0.24
pts = []
for al in np.linspace(*ALPHA, 25):
    for l in np.linspace(*LAM, 25):
        for B in np.linspace(B_LSCO[0], B_LSCO[2], 7):
            pts.append((float(beta_of_Cb(al/l)), GAMMA_B*l/B))
pts = np.array(pts); hull = ConvexHull(pts)
a.fill(*pts[hull.vertices].T, fc=DATA, ec=DATA, lw=0.6, alpha=0.18, zorder=2)
a.text(3.58, 0.575, "LSCO, $p=0.24$", color=DATA, fontsize=6.3, ha="center", va="center")

a.plot(2.0, 2/3, "*", color=CONF, ms=10, mec="k", mew=0.4, zorder=7)
a.text(1.47, 0.57, "conformal bath\n" r"($\beta=2$, $\eta=2/3$)", color=CONF, fontsize=6.2, ha="left", va="top")

a.set_xlim(1.4, 5.25); a.set_ylim(0, 1.27)
a.set_xlabel(r"$\beta$: how slowly the bath relaxes")
a.set_ylabel(r"$\eta=\gamma_b\lambda/B$")
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(H, "..", "figures")
fig.savefig(os.path.join(out, "fig1_map_v11.pdf")); fig.savefig(os.path.join(out, "fig1_map_v11.png"))

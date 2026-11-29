"""First-page schematic for paper I (v10): why the coupling cancels in Q, and where baths and materials sit."""
import sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
plt.rcParams.update({"font.size": 7.5, "mathtext.fontset": "cm", "font.family": "serif"})
out = sys.argv[1] if len(sys.argv) > 1 else "fig0_schematic.pdf"
fig = plt.figure(figsize=(3.4, 2.75))
# ---------- (a) the cancellation ----------
ax = fig.add_axes([0, 0.47, 1, 0.53]); ax.set_xlim(0, 10); ax.set_ylim(0, 5); ax.axis("off")
def box(x, y, w, h, txt, fc, ec, size=7.0):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.08,rounding_size=0.25", fc=fc, ec=ec, lw=0.8))
    ax.text(x + w/2, y + h/2, txt, ha="center", va="center", fontsize=size)
def arrow(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=7, lw=0.8, color="0.25"))
ax.text(0.05, 4.75, "(a)", fontsize=8, weight="bold", va="top")
box(0.3, 2.0, 2.5, 1.5, "local critical bath\ncoupling $\\lambda$\n(unknown)", "#eef2f7", "#5a6f8f")
box(3.85, 3.3, 2.6, 1.15, "resistivity slope\n$\\alpha=C_b\\,\\lambda$", "#fdf1e6", "#c47a2c")
box(3.85, 1.55, 2.6, 1.15, "$C/T$ logarithm\n$B=b\\,\\gamma_b\\lambda$", "#e9f4ea", "#3f8a4a")
box(7.35, 2.0, 2.45, 1.5, "$Q=\\alpha\\gamma_b/B=C_b/b$\n\n$\\lambda$ cancels", "#f5f5f5", "0.2")
arrow(2.9, 3.0, 3.8, 3.75); arrow(2.9, 2.5, 3.8, 2.1)
arrow(6.55, 3.75, 7.3, 3.1); arrow(6.55, 2.1, 7.3, 2.45)
ax.text(5.0, 0.6, "$C_b\\simeq3.6\\beta$: how slowly the bath relaxes\n$1/b=\\eta$: share of the critical entropy that relaxes current",
        ha="center", va="center", fontsize=6.3, color="0.3")
# ---------- (b) the ruler ----------
bx = fig.add_axes([0.06, 0.13, 0.9, 0.27]); bx.set_xscale("log"); bx.set_xlim(0.12, 30); bx.set_ylim(0, 3)
for s in ("left", "right", "top"): bx.spines[s].set_visible(False)
bx.set_yticks([]); bx.set_xticks([0.2, 0.5, 1, 2, 5, 10, 20]); bx.set_xticklabels(["0.2", "0.5", "1", "2", "5", "10", "20"])
bx.set_xlabel("$Q=\\alpha\\gamma_b/B$", labelpad=1)
bx.text(-0.04, 1.15, "(b)", transform=bx.transAxes, fontsize=8, weight="bold", va="top")
qc = 4*np.pi**3/(21*1.2020569031595942)
bx.axvspan(0.12, qc, color="#3f8a4a", alpha=0.10, lw=0)
bx.axvline(qc, color="#3f8a4a", lw=1.2)
bx.text(qc*0.93, 2.75, "conformal bath\n$Q=4\\pi^3/21\\zeta(3)=4.91$\n(two-band SYK: 0.2%)", ha="right", va="top", fontsize=6.0, color="#2d6a37")
bx.axvspan(9.2, 15.5, color="#3b6fb6", alpha=0.18, lw=0)
bx.text(12.0, 2.75, "self-damped\nfield, MFL", ha="center", va="top", fontsize=6.0, color="#24508f")
# materials
bx.errorbar([9.45], [0.95], xerr=[[9.45-6.1], [11.7-9.45]], fmt="o", ms=3.5, color="#24508f", capsize=1.5, lw=0.8)
bx.plot([8.8, 10.1], [0.95, 0.95], color="#24508f", lw=3, solid_capstyle="butt")
bx.text(9.45, 0.45, "LSCO $p\\!=\\!0.24$", ha="center", va="top", fontsize=6.0, color="#24508f")
bx.plot([0.2, 1.8], [0.95, 0.95], color="#c47a2c", lw=3, solid_capstyle="butt")
bx.text(0.6, 0.45, "Kondo lattices", ha="center", va="top", fontsize=6.0, color="#9a5a1c")
fig.savefig(out); print("wrote", out)

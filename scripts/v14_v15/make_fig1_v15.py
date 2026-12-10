"""Fig. 1 of v15: (a) schematic phase diagram showing where Q is defined, (b) the local critical bath
(same drawing and random seed as make_fig_lattice.py). Purely illustrative; no data.
Run: python3 make_fig1_v15.py [outdir]   (numpy, matplotlib). Writes fig1_v15.pdf/.png.
"""
import os, sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon

plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "mathtext.fontset": "cm", "savefig.dpi": 300})
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
W1 = 3.375
POS, NEG = "#d6604d", "#4393c3"
SM, PG, SC, FL, QC = "#f4a582", "0.80", "#92c5de", "#d9f0d3", "#b2182b"


def phase_diagram(a):
    ps, pc = 0.45, 0.63                       # p* and the end of the T-linear range (schematic units)
    PGc, SMc, FLc, SCc, Qc = "#3f4e6e", "#ec7a3c", "#2f9466", "#173a7a", "#a50f15"
    a.set_xlim(0, 1); a.set_ylim(0, 1)
    p = np.linspace(0, 1, 600)
    tstar = 0.95*np.clip((ps - p)/ps, 0, 1)**0.8                 # pseudogap/order boundary, ends at p*
    tfl = 0.9*np.clip((p - pc)/(1 - pc), 0, None)**1.2           # Fermi-liquid crossover
    low = np.maximum(tstar, tfl)
    # strange metal: vertical colour gradient, clipped above both boundaries
    grad = np.linspace(0, 1, 256)[:, None]
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("sm", ["#f7b07a", SMc])
    im = a.imshow(grad, extent=(0, 1, 0, 1), origin="lower", cmap=cmap, aspect="auto", zorder=0)
    poly = np.vstack([np.c_[p, low], [[1, 1], [0, 1]]])
    clip = Polygon(poly, closed=True, transform=a.transData, fc="none", ec="none"); a.add_patch(clip); im.set_clip_path(clip)
    a.fill_between(p, 0, tstar, where=p <= ps, color=PGc, lw=0, zorder=1)
    a.fill_between(p, 0, tfl, where=p >= pc, color=FLc, lw=0, zorder=1)
    a.plot(p[p <= ps], tstar[p <= ps], color="k", lw=1.0, zorder=2)
    a.plot(p[p >= pc], tfl[p >= pc], color="k", lw=1.0, ls=(0, (4, 2)), zorder=2)
    # superconducting dome, suppressed by a magnetic field (dashed)
    dome = 0.21*np.clip(1 - ((p - 0.47)/0.27)**2, 0, None)
    a.plot(p[dome > 0], dome[dome > 0], color="white", lw=1.3, ls=(0, (3, 2)), zorder=3)
    a.text(0.34, 0.05, "SC", color="white", ha="center", va="center", fontsize=9, fontweight="bold", zorder=4)
    # window where Q is defined, entirely in the strange metal
    x0, x1, yt = ps + 0.012, pc - 0.012, 0.52
    a.add_patch(Polygon([[x0, 0], [x1, 0], [x1, yt], [x0, yt]], closed=True, fc=(1, 1, 1, 0.30), ec=Qc, lw=2.0, zorder=5))
    a.text((x0 + x1)/2, yt/2, r"$Q$", color=Qc, ha="center", va="center", fontsize=20, zorder=6)
    # labels
    a.text(0.15, 0.30, "pseudogap/\norder", ha="center", va="center", fontsize=9.5, color="white", fontweight="bold", zorder=4)
    a.text(0.55, 0.80, "strange metal", ha="center", va="center", fontsize=10, color="white", fontweight="bold", zorder=4)
    a.text(0.90, 0.17, "Fermi\nliquid", ha="center", va="center", fontsize=9.5, color="white", fontweight="bold", zorder=4)
    a.plot([ps], [0], marker="o", ms=5, color="k", clip_on=False, zorder=7)
    a.set_xticks([ps]); a.set_xticklabels([r"$p^{*}$"], fontsize=11); a.set_yticks([])
    #a.set_xlabel("doping, pressure or field", fontsize=10, labelpad=1)
    a.set_ylabel(r"$T$", rotation=0, fontsize=11, labelpad=8)
    for s_ in ("top", "right"): a.spines[s_].set_visible(False)
    for s_ in ("left", "bottom"): a.spines[s_].set_linewidth(1.0)
    a.text(-0.11, 1.0, "(a)", transform=a.transAxes, fontsize=10, va="top")


def lattice(a):
    a.set_xlim(-0.75, 6.15); a.set_ylim(-0.45, 4.85); a.set_aspect("equal"); a.axis("off")
    rng = np.random.default_rng(7)
    xs = np.linspace(-0.8, 6.2, 300)
    for j in np.arange(-0.25, 4.6, 0.62):
        a.plot(xs, j + 0.06*np.sin(5.5*xs + 3*j), color="0.80", lw=0.7, zorder=0)
    for (x, y) in rng.uniform([-0.4, -0.3], [5.4, 4.3], (11, 2)):
        s = rng.choice([-1, 1]); c = POS if s > 0 else NEG
        a.add_patch(Circle((x, y), 0.48, fc=c, ec="none", alpha=0.20, zorder=1))
        a.plot(x, y, marker="+" if s > 0 else "_", ms=6, mew=1.3, color=c, zorder=2)
    for i in range(6):
        for j in range(5):
            th = rng.normal(0, 0.35) + (0 if rng.random() < 0.5 else np.pi)
            dx, dy = 0.28*np.sin(th), 0.28*np.cos(th)
            a.annotate("", xy=(i+dx, j+dy), xytext=(i-dx, j-dy), zorder=4,
                       arrowprops=dict(arrowstyle="-|>", color="k", lw=0.9, mutation_scale=6, shrinkA=0, shrinkB=0))
            a.add_patch(Circle((i, j), 0.06, fc="k", ec="none", zorder=5))
    for i in range(6): a.plot([i, i], [0, 4], color="0.6", lw=0.5, zorder=3)
    for j in range(5): a.plot([0, 5], [j, j], color="0.6", lw=0.5, zorder=3)
    a.text(-0.75, 4.85, "(b)", fontsize=10, va="top")


def lattice_compact(a, nx=7, ny=3):
    """Same picture as lattice(), drawn natively on a short 7 x 3 patch so the one-column figure stays low."""
    a.set_xlim(-0.6, nx - 0.4); a.set_ylim(-0.55, ny - 0.45); a.set_aspect("equal"); a.axis("off")
    rng = np.random.default_rng(7)
    xs = np.linspace(-0.8, nx, 300)
    for j in np.arange(-0.3, ny, 0.62):
        a.plot(xs, j + 0.06*np.sin(5.5*xs + 3*j), color="0.80", lw=0.7, zorder=0)
    spots = [(0.45, 0.25, 1), (1.55, 0.80, -1), (2.50, 0.15, -1), (3.45, 0.75, 1),
             (4.40, 0.20, 1), (5.35, 0.85, -1), (6.30, 0.30, -1), (6.95, 0.90, 1)]   # equal numbers of + and -: zero mean
    for (x, y, sg) in spots:
        c = POS if sg > 0 else NEG
        a.add_patch(Circle((x, y), 0.42, fc=c, ec="none", alpha=0.20, zorder=1))
        a.plot(x, y, marker="+" if sg > 0 else "_", ms=6, mew=1.3, color=c, zorder=2)
    for i in range(nx):
        for j in range(ny):
            th = rng.normal(0, 0.35) + (0 if rng.random() < 0.5 else np.pi)
            dx, dy = 0.28*np.sin(th), 0.28*np.cos(th)
            a.annotate("", xy=(i+dx, j+dy), xytext=(i-dx, j-dy), zorder=4,
                       arrowprops=dict(arrowstyle="-|>", color="k", lw=0.9, mutation_scale=6, shrinkA=0, shrinkB=0))
            a.add_patch(Circle((i, j), 0.06, fc="k", ec="none", zorder=5))
    for i in range(nx): a.plot([i, i], [0, ny - 1], color="0.6", lw=0.5, zorder=3)
    for j in range(ny): a.plot([0, nx - 1], [j, j], color="0.6", lw=0.5, zorder=3)


if __name__ == "__main__":
    # one column, panels stacked and kept low (~3.5 in) so the figure floats at the top of a column
    W1 = 3.375; ha, gap, hb = 1.62, 0.04, W1*2.0/8.0
    H = ha + gap + hb
    fig = plt.figure(figsize=(W1, H))
    a = fig.add_axes([0.11, (hb + gap + 0.47)/H, 0.86, (ha - 0.49)/H])
    b = fig.add_axes([0.0, 0.0, 1.0, hb/H])
    phase_diagram(a); lattice_compact(b, nx=8, ny=2)
    fig.text(0.005, (hb + 0.02)/H, "(b)", fontsize=10, va="bottom")
    fig.savefig(os.path.join(OUT, "fig1_v15.pdf")); fig.savefig(os.path.join(OUT, "fig1_v15.png"), dpi=300)
    print("height (in):", round(H, 2))

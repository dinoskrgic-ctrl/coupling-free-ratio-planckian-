"""First-page sketch for paper I (v10): electrons scattering off a local critical bath through random local couplings."""
import sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
plt.rcParams.update({"font.size": 7.5, "font.family": "serif", "mathtext.fontset": "cm"})
out = sys.argv[1] if len(sys.argv) > 1 else "fig0_bath_sketch.pdf"
dpi = float(sys.argv[2]) if len(sys.argv) > 2 else 300
rng = np.random.default_rng(7)
fig, ax = plt.subplots(figsize=(3.4, 2.8))
ax.set_xlim(-0.6, 5.6); ax.set_ylim(-1.0, 4.95); ax.set_aspect("equal"); ax.axis("off")
nx, ny = 6, 5
sites = [(i, j) for i in range(nx) for j in range(ny)]
# random local couplings g'(r): zero-mean, centred on sites, non-overlapping
hit = (2, 2)                       # site where the highlighted electron scatters
chosen = [hit]
for k in rng.permutation(len(sites)):
    s = sites[k]
    if all((s[0]-c[0])**2 + (s[1]-c[1])**2 >= 2 for c in chosen): chosen.append(s)
    if len(chosen) == 9: break
signs = [1] + list(rng.permutation([1, 1, 1, 1, -1, -1, -1, -1]))
for (x, y), sg in zip(chosen, signs):
    c = "#d9534f" if sg > 0 else "#3b7dc4"
    ax.add_patch(Circle((x, y), 0.46, color=c, alpha=0.17, lw=0, zorder=1))
    ax.text(x + 0.27, y + 0.24, "+" if sg > 0 else "\u2212", color=c, ha="center", va="center", fontsize=9, zorder=2, weight="bold")
# conduction electrons: plane waves
xs = np.linspace(-0.6, 5.6, 400)
for y0 in np.arange(-0.5, 4.6, 0.5):
    ax.plot(xs, y0 + 0.04*np.sin(9*xs + 3*y0), color="0.75", lw=0.65, zorder=0)
# lattice and local bath units: each a fluctuating local degree of freedom (random orientation and amplitude)
for i in range(nx):
    for j in range(ny):
        if i < nx-1: ax.plot([i, i+1], [j, j], color="0.82", lw=0.5, zorder=0)
        if j < ny-1: ax.plot([i, i], [j, j+1], color="0.82", lw=0.5, zorder=0)
        th = rng.uniform(0, 2*np.pi); L = rng.uniform(0.38, 0.62)
        ax.annotate("", xy=(i + 0.5*L*np.cos(th), j + 0.5*L*np.sin(th)), xytext=(i - 0.5*L*np.cos(th), j - 0.5*L*np.sin(th)),
                    arrowprops=dict(arrowstyle="-|>,head_length=0.28,head_width=0.15", lw=1.0, color="k"), zorder=3)
        ax.add_patch(Circle((i, j), 0.055, color="k", zorder=4))
# one electron, scattered locally into a random direction at the coupling patch of site `hit`
p0, p1, p2 = np.array([-0.5, 1.45]), np.array([1.93, 1.93]), np.array([2.62, 3.5])
ax.annotate("", xy=tuple(p1), xytext=tuple(p0), arrowprops=dict(arrowstyle="-|>", lw=1.5, color="#e08a1e", shrinkA=0, shrinkB=0), zorder=5)
ax.annotate("", xy=tuple(p2), xytext=tuple(p1), arrowprops=dict(arrowstyle="-|>", lw=1.5, color="#e08a1e", shrinkA=0, shrinkB=0), zorder=5)
ax.text(-0.45, 1.05, "$e^-$", color="#b4650b", fontsize=8.5, ha="left", va="bottom", zorder=6)
# labels
lab = dict(fontsize=6.6, ha="center", va="bottom")
ax.annotate("local critical bath, one unit per site", xy=(4.0, 4.06), xytext=(3.9, 4.45), **lab,
            arrowprops=dict(arrowstyle="-", lw=0.5, color="0.35"))
ax.annotate("conduction electrons", xy=(0.35, 3.52), xytext=(0.75, 4.45), **lab,
            arrowprops=dict(arrowstyle="-", lw=0.5, color="0.35"))
ax.annotate("random local coupling, zero mean", xy=(chosen[1][0], chosen[1][1]-0.42) if chosen[1][1] < 2 else (2.0, 1.55),
            xytext=(2.5, -0.95), **lab, arrowprops=dict(arrowstyle="-", lw=0.5, color="0.35"))
fig.subplots_adjust(0, 0, 1, 1)
fig.savefig(out, dpi=dpi); print("wrote", out)

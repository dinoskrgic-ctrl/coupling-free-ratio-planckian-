"""Fig. (v12): Q from the full large-N 2D Yukawa-SYK solution, no Q formula used.
Inputs: ../ysyk_direct/out/v2/q_direct.json (g^2=10), ../ysyk_direct/out/g20/q_direct.json (g^2=20). Output: ../figures/."""
import json, os, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scienceplots  # noqa
plt.style.use(["science", "no-latex"])
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 6.5, "mathtext.fontset": "cm", "savefig.dpi": 300})
CONF, BOS, KON = "#009E73", "#0072B2", "#D55E00"
base = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "ysyk_direct", "out")
outdir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
runs = [("v2", r"$g^{2}=10$ ($\lambda=0.51$)", "o"), ("g20", r"$g^{2}=20$ ($\lambda=1.01$)", "s")]
fig, (a, b) = plt.subplots(2, 1, figsize=(3.375, 3.9), sharex=True, gridspec_kw={"height_ratios": [1.5, 1]})
for key, lab, mk in runs:
    d = json.load(open(os.path.join(base, key, "q_direct.json")))
    R = [r for r in d["rows"] if r["x"] <= 1.9e-3]
    lam, gb = d["lam"], d["gamma_b"]
    x = [r["x"] for r in R]
    a.plot(x, [r["Q"] for r in R], mk, ms=3.2, mfc="none" if mk == "s" else BOS, mec=BOS, mew=0.8, label="full solution, " + lab)
    a.plot(x, [r["Q_formula_same_r"] for r in R], "-" if mk == "o" else "--", color=BOS, lw=0.8)
    b.plot(x, [r["alpha"] / (r["Cb"] * lam) for r in R], mk, ms=3.0, mfc="none" if mk == "s" else KON, mec=KON, mew=0.8)
    b.plot(x, [r["B"] / (gb * lam) for r in R], mk, ms=3.0, mfc="none" if mk == "s" else "0.35", mec="0.35", mew=0.8)
    if key == "v2":
        a.plot(x, [r["Q_paper"] for r in R], ":", color="0.3", lw=1.0, label=r"formula on the saddle $r(T)$ of App. C")
a.plot([], [], "-", color=BOS, lw=0.8, label=r"formula $C_{b}(r)/b$ on the same $r(T)$")
a.axhline(4.913, color=CONF, lw=1.0); a.text(9e-5, 5.2, r"conformal, $4\pi^{3}/21\zeta(3)=4.913$", color=CONF, fontsize=6.5)
a.set_xscale("log"); a.set_ylim(4, 13.5); a.set_ylabel(r"$Q=\alpha\gamma_{b}/B$")
h, l = a.get_legend_handles_labels(); o=[0,2,3,1]; h=[h[i] for i in o]; l=[l[i] for i in o]
a.legend(h, l, loc="center left", bbox_to_anchor=(0.0, 0.42), frameon=False, handlelength=1.6)
a.text(0.02, 0.93, "(a)", transform=a.transAxes)
b.axhline(1, color="0.6", lw=0.6)
b.text(1.1e-4, 0.965, r"$\alpha/C_{b}(r)\lambda$", color=KON, fontsize=7)
b.text(1.1e-4, 1.075, r"$B/\gamma_{b}\lambda$", color="0.35", fontsize=7)
b.set_ylim(0.95, 1.11); b.set_xlabel(r"$cT/\Lambda$"); b.set_ylabel("ratio")
b.text(0.02, 0.86, "(b)", transform=b.transAxes)
fig.tight_layout(h_pad=0.3)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(outdir, "fig_ysyk_direct." + ext))
print("ok")

"""Fig. 3 for v14d. (a) unchanged from make_figures_v6.fig3. (b) LSCO p = 0.24 optical rate (Michon 2023 Fig. 2b, grey)
against a local bath on the LSCO tight-binding band of Michon 2023 (t = 0.3 eV, t'/t = -0.17, n = 0.76) at T = 50 K,
lambda = 0.46 from the optical mass, spectrum cut off at 1 eV; local self-energy bubble without vertex corrections
(same code as calcs/n3_band_optics.py). Bar: inelastic zero-frequency rate, 4.1-4.7 (elastic part removed)."""
import json, os, sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scienceplots  # noqa
from scipy.signal import hilbert
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
from bath import w_conf, w_arc
plt.style.use(["science", "no-latex"])
plt.rcParams.update({"font.size": 8, "axes.labelsize": 10.5, "xtick.labelsize": 9, "ytick.labelsize": 9,
                     "legend.fontsize": 7.5, "mathtext.fontset": "cm", "savefig.dpi": 300})
CONF, BOS, KON, DATA = "#009E73", "#0072B2", "#D55E00", "0.2"
D = lambda f: os.path.join(H, "..", "..", "data", f)
kB = 8.617333e-5; LAM, TK, CUT = 0.46, 50.0, 1.0
de = 0.0005; E = 10.0; e = np.arange(-E, E+de/2, de); nfft = 1 << int(np.ceil(np.log2(2*e.size)))

def band_phi(nxi=700):
    t = 0.3; tp = -0.17*t; N = 1600
    k = (np.arange(N)+0.5)/N*2*np.pi - np.pi; KX, KY = np.meshgrid(k, k)
    ek = -2*t*(np.cos(KX)+np.cos(KY)) - 4*tp*np.cos(KX)*np.cos(KY)
    vx = 2*t*np.sin(KX) + 4*tp*np.sin(KX)*np.cos(KY)
    mu = np.sort(ek.ravel())[int(0.76/2*ek.size)]
    edges = np.linspace(ek.min()-mu-1e-6, ek.max()-mu+1e-6, nxi+1)
    w, _ = np.histogram((ek-mu).ravel(), bins=edges, weights=(vx**2).ravel())
    return 0.5*(edges[1:]+edges[:-1]), w/ek.size

def imsigma(wfun, kT):
    W = np.arange(de/2, CUT, de); a2f = 0.5*LAM*wfun(W/kT); nb = 1/np.expm1(W/kT)
    f = lambda x: 0.5*(1-np.tanh(x/(2*kT)))
    out = np.empty_like(e)
    for i in range(0, e.size, 2000):
        x = e[i:i+2000][:, None]
        out[i:i+2000] = -np.pi*np.sum(a2f*(2*nb + f(W+x) + f(W-x)), axis=1)*de
    return out

def rate(wfun, xi, phi):
    kT = kB*TK; ims = imsigma(wfun, kT)
    res = -np.imag(hilbert(ims - ims[0])); res -= np.interp(0, e, res)
    f = 0.5*(1 - np.tanh(e/(2*kT)))
    D0 = np.sum(phi*0.25/kT/np.cosh(xi/(2*kT))**2)
    acc = np.zeros(nfft, complex)
    for j in range(0, xi.size, 40):
        X = xi[j:j+40][:, None]; GR = 1.0/(e - X - (res + 1j*ims)); A = -GR.imag/np.pi
        Fa = np.fft.fft(A*f, nfft, axis=1); Fg = np.fft.fft(GR, nfft, axis=1)
        acc += (phi[j:j+40][:, None]*(np.fft.ifft(np.conj(Fa)*Fg, axis=1) + np.fft.ifft(np.conj(Fg)*Fa, axis=1))).sum(0)
    Pi = acc*de; K = np.arange(1, int(0.45/de)); w = K*de
    sig = (1j/w)*(Pi[K] - Pi[0])
    return w/kT, np.real(D0/sig)/kT

fig, ax = plt.subplots(2, 1, figsize=(3.375, 4.3))
c = json.load(open(D("michon2019_curves.json"))); a = ax[0]
for key, col, lab in (("Nd_p24", "0.6", "Nd-LSCO"), ("Eu_p24", DATA, "Eu-LSCO")):
    T = np.array(c[key]["T"]); C = np.array(c[key]["CT"]); o = np.argsort(T); T, C = T[o], C[o]
    keep = (T > 0.5) & (T < 10.2); a.plot(T[keep][::6], C[keep][::6], ".", ms=1.5, color=col, label=f"{lab}, $p=0.24$")
T = np.array(c["Eu_p24"]["T"]); C = np.array(c["Eu_p24"]["CT"]); m = (T > 0.55) & (T < 10)
x = np.log(T[m]); A_ = np.vstack([-x, np.ones_like(x)]).T; (B, a0), *_ = np.linalg.lstsq(A_, C[m], rcond=None)
pp = np.polyfit(x, np.log(C[m]), 1); tt = np.logspace(np.log10(0.5), 1, 100)
a.plot(tt, a0 - B*np.log(tt), color=BOS, lw=1.2, label=rf"$B\ln(T_0/T)$, $B={B:.2f}$")
a.plot(tt, np.exp(np.polyval(pp, np.log(tt))), color=KON, lw=1.0, ls="--", label=rf"$\propto T^{{{pp[0]:.2f}}}$")
a.set_xscale("log"); a.set_xlabel(r"$T$ (K)"); a.set_ylabel(r"$C_{\rm el}/T$ (mJ K$^{-2}$ mol$^{-1}$)")
a.set_xticks([0.5, 1, 2, 5, 10]); a.set_xticklabels(["0.5", "1", "2", "5", "10"])
a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); a.set_ylim(10, 23.5)
a.legend(frameon=False, loc="upper right"); a.text(0.03, 0.12, "(a)", transform=a.transAxes, fontsize=9.6, va="top")
b = ax[1]; dd = json.load(open(D("michon2023_fig2b_curves.json")))
for k, cc in enumerate(dd):
    p = np.array(cc["pts"]); p = p[np.argsort(p[:, 0], kind="stable")]
    b.plot(p[::5, 0], p[::5, 1], color=plt.cm.Greys(0.35+0.08*k), lw=0.7, label="LSCO $p=0.24$, 50–300 K" if k == 0 else None)
xi, phi = band_phi(); res = {}
for wfun, col, lab, ls, key in ((w_conf, CONF, "conformal", "-", "conf"), (w_arc(0.45), BOS, r"Yukawa-SYK, $r=0.45$", "-", "r045"),
                                (w_arc(0.60), BOS, r"Yukawa-SYK, $r=0.60$", "--", "r060")):
    xw, r = rate(wfun, xi, phi); mm = xw <= 90
    b.plot(xw[mm], r[mm], color=col, lw=1.2, ls=ls, label=lab)
    sl = np.polyfit(xw[(xw >= 20) & (xw <= 80)], r[(xw >= 20) & (xw <= 80)], 1)[0]
    res[key] = dict(rate0=float(r[np.searchsorted(xw, 0.3)]), slope_20_80=float(sl))
    print(key, res[key])
b.plot([0, 0], [4.1, 4.7], color=DATA, lw=4, solid_capstyle="butt", clip_on=False, zorder=5)
b.set_xlim(0, 90); b.set_ylim(0, 62); b.set_xlabel(r"$\hbar\omega/k_BT$"); b.set_ylabel(r"$\hbar/\tau(\omega)k_BT$")
b.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.06, 1.0)); b.text(0.88, 0.12, "(b)", transform=b.transAxes, fontsize=9.6, va="top")
fig.tight_layout(pad=0.3, h_pad=0.6)
out = sys.argv[1] if len(sys.argv) > 1 else "."
fig.savefig(os.path.join(out, "fig3_data.pdf")); fig.savefig(os.path.join(out, "fig3_data.png"), dpi=200)
json.dump(res, open(os.path.join(out, "fig3b_model_numbers.json"), "w"), indent=1)

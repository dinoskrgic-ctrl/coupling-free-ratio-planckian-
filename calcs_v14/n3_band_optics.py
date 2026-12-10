"""N3 check: extended-Drude rate of a conformal local bath with the LSCO tight-binding band (Michon 2023: t = 0.3 eV,
t'/t = -0.17, n = 0.76), compared with the flat-band formulas used in the paper: high-frequency slope (pi/2) lambda and
R_opt = 2 C_b/pi = 4.69.  sigma1(w) = (pi/w) int de [f(e)-f(e+w)] int dxi Phi(xi) A(xi,e) A(xi,e+w)  (local Sigma, no vertex),
sigma2 by Kramers-Kronig, 1/tau = Re[D0/sigma] with D0 = int Phi (-f') (band Drude weight, i.e. the band's sum-rule weight).
ImSigma = -(pi/2) lam e coth(e/2T) up to |e| = Lam, constant beyond (Michon's cutoff convention); ReSigma by KK.
Usage: python3 n3_band_optics.py [flat]"""
import sys, numpy as np
from scipy.signal import hilbert
kB = 8.617333e-5
lam = 0.40
de = 0.0005; E = 10.0
e = np.arange(-E, E+de/2, de); Ne = e.size
nfft = 1 << int(np.ceil(np.log2(2*Ne)))

def band_phi(flat, nxi=700):
    if flat:
        xi = np.linspace(-8, 8, 1601); return xi, np.ones_like(xi)*(xi[1]-xi[0])
    t = 0.3; tp = -0.17*t; N = 1600
    k = (np.arange(N)+0.5)/N*2*np.pi - np.pi; KX, KY = np.meshgrid(k, k)
    ek = -2*t*(np.cos(KX)+np.cos(KY)) - 4*tp*np.cos(KX)*np.cos(KY)
    vx = 2*t*np.sin(KX) + 4*tp*np.sin(KX)*np.cos(KY)
    mu = np.sort(ek.ravel())[int(0.76/2*ek.size)]
    edges = np.linspace(ek.min()-mu-1e-6, ek.max()-mu+1e-6, nxi+1)
    w, _ = np.histogram((ek-mu).ravel(), bins=edges, weights=(vx**2).ravel())
    return 0.5*(edges[1:]+edges[:-1]), w/ek.size

def run(T, Lam, flat):
    kT = kB*T
    x = e/kT
    with np.errstate(divide='ignore', invalid='ignore'):
        S = np.where(np.abs(x) < 1e-9, 2.0, x/np.tanh(x/2))
    xl = Lam/kT; SL = xl/np.tanh(xl/2)
    S = np.where(np.abs(e) > Lam, SL, S)
    ims = -(np.pi/2)*lam*kT*S
    res = -np.imag(hilbert(ims - ims[0])); res -= np.interp(0, e, res)   # retarded: ReS = -H[ImS]; dReS/de < 0
    f = 0.5*(1 - np.tanh(e/(2*kT)))
    xi, phi = band_phi(flat)
    D0 = np.sum(phi*0.25/kT/np.cosh(xi/(2*kT))**2)
    acc = np.zeros(nfft, complex)
    for j in range(0, xi.size, 40):
        X = xi[j:j+40][:, None]
        GR = 1.0/(e - X - (res + 1j*ims))
        A = -GR.imag/np.pi
        Fa = np.fft.fft(A*f, nfft, axis=1); Fg = np.fft.fft(GR, nfft, axis=1)
        # Pi(k) = sum_e fA(e) [GR(e+k) + GA(e-k)]
        t1 = np.fft.ifft(np.conj(Fa)*Fg, axis=1); t2 = np.fft.ifft(np.conj(Fg)*Fa, axis=1)
        acc += (phi[j:j+40][:, None]*(t1 + t2)).sum(0)
    Pi = acc*de
    K = np.arange(1, int(3.0/de)); w = K*de
    sig = (1j/w)*(Pi[K] - Pi[0])
    rate = np.real(D0/sig)
    return w, rate/kT, D0, sig

flat = len(sys.argv) > 1 and sys.argv[1] == 'flat'
Cb = 2*np.pi**3/(7*1.2020569031595942)
print(f"{'flat band' if flat else 'LSCO tight-binding band'}, lambda = {lam}; flat-band targets: slope {np.pi/2*lam:.3f}, rate(0)/kT {Cb*lam:.3f}, R_opt {2*Cb/np.pi:.3f}")
for Lam in ([1.0, 4.0] if flat else [0.4, 1.0, 4.0]):
    for T in (50, 100, 200, 300):
        w, r, D0, sg = run(T, Lam, flat)
        kT = kB*T; xw = w/kT
        r0 = np.interp(1.0, xw, r)                     # 1/tau at w = kT (extrapolation proxy) and lowest point
        rlow = r[np.searchsorted(xw, 0.3)]
        out = []
        for lo, hi in ((20, 80), (20, 40)):
            m = (xw >= lo) & (xw <= hi)
            p = np.polyfit(xw[m], r[m], 1)
            out.append((p[0], p[1]))
        sl, ic = out[0]
        print(f"Lam {Lam:3.1f} eV  T {T:3d} K  rate(w->0)/kT {rlow:5.2f}  slope[20-80] {sl:5.3f} (lambda_fit {2*sl/np.pi:5.3f})  "
              f"slope[20-40] {out[1][0]:5.3f}  R_opt[20-80] {rlow/sl:5.2f}  R_opt[20-40] {rlow/out[1][0]:5.2f}  window {20*kT:.2f}-{80*kT:.2f} eV")

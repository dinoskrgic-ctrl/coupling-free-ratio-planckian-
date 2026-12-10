"""Low-frequency optical mass m*(w->0,T)/m from the same model (n3_band_optics.py): its ln T slope gives lambda without the high-frequency window."""
import sys, numpy as np
src = open('n3_band_optics.py').read().split("flat = len(sys.argv)")[0]
ns = {}; exec(src, ns)
for flat in (True, False):
    for Lam in (1.0, 4.0):
        Ts = np.array([50, 75, 100, 150, 200, 300.]); ms = []; r0 = []
        for T in Ts:
            w, r, D0, sg = ns['run'](T, Lam, flat)
            kT = ns['kB']*T; j = np.searchsorted(w, 0.5*kT)
            ms.append(np.real(-np.imag(D0/sg[j])/w[j])); r0.append(r[j])
        p = np.polyfit(np.log(Ts), ms, 1)
        print(f"{'flat' if flat else 'LSCO TB'} Lam {Lam}: m*(0)/m at T={list(Ts.astype(int))}: {np.round(ms,3)}  -> lambda_mass = -dm/dlnT = {-p[0]:.3f} (input 0.40)")

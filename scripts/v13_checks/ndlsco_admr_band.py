"""Nd-LSCO p=0.24: put the ADMR rate and the in-plane resistivity on ONE band (v13 check).
Band: Grissonnanche et al., Nature 595, 667 (2021), Extended Data Table 1 (same numbers as repro/scripts/band_dos.py):
t = 160 meV, t' = -0.1364 t, t'' = 0.0682 t, tz = 0.0651 t, mu = -0.8243 t,
eps = -mu - 2t(cx+cy) - 4t' cx cy - 2t''(c2x+c2y) - 2tz cos(kx/2)cos(ky/2)cos(kz c/2)(cx-cy)^2,
kz c/2 over a full period (body-centred tetragonal).
Isotropic rate hbar/tau = alpha kB T. Sheet resistance per CuO2 plane: rho_sq = (hbar/e^2) * hbar/tau / K,
K = 2 <(d eps/d kx)^2 delta(eps)> per Cu (energy units, a = 1). Sommerfeld gamma = (pi^2/3) kB^2 N(EF) N_A."""
import numpy as np
t = 0.160; tp, tpp, tz, mu = -0.1364*t, 0.0682*t, 0.0651*t, -0.8243*t
N, Nz, eta = 900, 24, 0.004*t/0.16*0.16   # eta in eV
k = (np.arange(N)+0.5)/N*2*np.pi - np.pi
KX, KY = np.meshgrid(k, k, indexing='ij')
cx, cy = np.cos(KX), np.cos(KY)
e2d = -mu - 2*t*(cx+cy) - 4*tp*cx*cy - 2*tpp*(np.cos(2*KX)+np.cos(2*KY))
v2d = 2*t*np.sin(KX) + 4*tp*np.sin(KX)*cy + 4*tpp*np.sin(2*KX)
ff = np.cos(KX/2)*np.cos(KY/2)*(cx-cy)**2
dff = -0.5*np.sin(KX/2)*np.cos(KY/2)*(cx-cy)**2 - 2*np.cos(KX/2)*np.cos(KY/2)*(cx-cy)*np.sin(KX)
occ = Nt = Kt = 0.0
for z in (np.arange(Nz)+0.5)/Nz*2*np.pi - np.pi:          # z = kz c/2 over (-pi, pi]
    E = e2d - 2*tz*np.cos(z)*ff
    V = v2d - 2*tz*np.cos(z)*dff
    occ += (E < 0).mean(); w = np.exp(-(E/eta)**2)/(np.sqrt(np.pi)*eta)
    Nt += 2*w.mean(); Kt += 2*(V**2*w).mean()
occ /= Nz; Nt /= Nz; Kt /= Nz
n = 2*occ
kB, hbar_e2 = 8.617e-5, 4108.24          # eV/K, Ohm
gam = np.pi**2/3*kB**2*Nt*96485.3*1e3     # mJ/K^2/mol Cu  (kB^2 [eV^2/K^2] * N [1/eV] * N_A e)
print(f"filling n = {n:.4f}  (p = {1-n:.4f}; Grissonnanche fit p = 0.248)")
print(f"N(EF) = {Nt:.3f} /eV/Cu (both spins)  ->  gamma_b = {gam:.2f} mJ/K^2/mol")
print(f"K = {Kt*1e3:.1f} meV")
for alpha in (1.2, 0.8, 1.6):
    print(f"alpha = {alpha}: predicted A_sq = {hbar_e2*alpha*kB/Kt:.2f} Ohm/K per plane")
A_meas, dA = 7.4, 0.8                       # Legros 2019 / Daou 2009, Nd-LSCO p = 0.24
a_res = A_meas*Kt/(hbar_e2*kB)
print(f"measured A_sq = {A_meas} -> alpha from resistivity on this band = {a_res:.2f} +- {a_res*dA/A_meas:.2f}")
for B in (2.87, 3.02):
    print(f"B = {B}: Q(ADMR, alpha=1.2+-0.4) = {1.2*gam/B:.2f} +- {0.4*gam/B:.2f};  Q(resistivity, same band) = {a_res*gam/B:.2f} +- {a_res*gam/B*dA/A_meas:.2f}")
print(f"ratio of the two alphas: {a_res/1.2:.2f}")

# ---- Eu-LSCO p = 0.24 (same doping, same structure; resistivity and C/T on the same crystal, Michon 2019)
d = 6.6e-10                                  # layer spacing (m), as in the paper
for name, A_ucm, B in [("Nd-LSCO", 0.487, 2.87), ("Eu-LSCO", 0.33, 2.63)]:
    Asq = A_ucm*1e-8/d                       # Ohm/K per plane
    a = Asq*Kt/(hbar_e2*kB)
    print(f"{name}: A1 = {A_ucm} uOhm cm/K -> A_sq = {Asq:.2f} Ohm/K, alpha = {a:.2f}, Q (ADMR band) = {a*gam/B:.2f} (+-12%: {0.12*a*gam/B:.2f})")
# ---- band dependence: the resistivity route depends on N(EF)*K only (scale-free). Michon et al. 2023 LSCO band:
def NK_2d(tp_t, tpp_t, n_target=0.76, N=1200, eta=0.004):
    kk = (np.arange(N)+0.5)/N*2*np.pi - np.pi
    X, Y = np.meshgrid(kk, kk, indexing='ij')
    e = -2*(np.cos(X)+np.cos(Y)) - 4*tp_t*np.cos(X)*np.cos(Y) - 2*tpp_t*(np.cos(2*X)+np.cos(2*Y))
    v = 2*np.sin(X) + 4*tp_t*np.sin(X)*np.cos(Y) + 4*tpp_t*np.sin(2*X)
    mu_ = np.sort(e.ravel())[int(n_target/2*e.size)]
    w = np.exp(-((e-mu_)/eta)**2)/(np.sqrt(np.pi)*eta)
    return (2*w.mean())*(2*(v**2*w).mean())
nk_admr = Nt*Kt
nk_mich = NK_2d(-0.17, 0.0)
print(f"N*K: ADMR band (with kz) = {nk_admr:.3f}, Michon LSCO band = {nk_mich:.3f}; ratio Michon/ADMR = {nk_mich/nk_admr:.3f}")

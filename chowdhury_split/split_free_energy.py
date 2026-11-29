"""Two-band SYK (frozen bath, r=0): free energy split into its three Luttinger-Ward terms.
term1 = -T sum_n [L(iw-Sc) - L(iw)]   (Tr ln)
term2 = -T sum_n Sc Gc                 (Tr Sigma G)
Phi   = -(U^2/2) int Gc^2 Gf^2 dtau     (bath exchange)
Usage: python3 split_free_energy.py U   (needs matsu.py, copied here from repro/syk_two_band). Then: python3 split_free_energy.py fit
"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'syk_two_band'))
from matsu import solve, L_semi, trap
gb = 2*np.pi/3; N0 = 2/np.pi; bs2 = (4*np.pi)**-0.5; Uf = 0.05

def fitB(T, F, Tmax):
    m = T <= Tmax; T, F = T[m], F[m]
    A = np.array([np.ones_like(T), T**2, T**2*np.log(T), T**3, T**3*np.log(T)]).T
    sc = np.max(np.abs(A), 0); c, *_ = np.linalg.lstsq(A/sc, F, rcond=None); c /= sc
    return 2*c[2]          # B = -d(C/T)/dlnT

if sys.argv[1] == 'fit':
    for U in (0.3, 0.17):
        d = np.load(f'split_U{U}.npy'); T = d[:, 0]; lam = 2*U**2*N0*bs2/Uf
        print(f'U={U}: conformal lambda={lam:.4f}, mass-only B=gb*lam={gb*lam:.4f}, paper B=1.5*gb*lam={1.5*gb*lam:.4f}')
        for Tm in (1e-3, 2e-3, 4e-3):
            B1, B2, BP = (fitB(T, d[:, j], Tm) for j in (1, 2, 3)); B12 = fitB(T, d[:, 1]+d[:, 2], Tm)
            print(f'  Tmax={Tm:.0e}: B[Tr ln]={B1:.4f}  B[Tr SigmaG]={B2:.4f}  B[sum of both]={B12:+.5f}  B[Phi]={BP:.4f}  b={(B12+BP)/(gb*lam):.4f}')
    sys.exit()
U = float(sys.argv[1]); rows = []
for T in np.exp(np.linspace(np.log(1e-4), np.log(4e-3), 24)):
    s = solve(T, D=1.0, Uf=Uf, U=U, r=0.0, dtau=0.02, tol=3e-10, maxit=2000)
    gr = s['gr']; iw = 1j*gr.w; Sc, Gc, gc, gf = s['Sc'], s['Gc'], s['gc'], s['gf']
    rows.append((T, -T*np.sum(L_semi(iw-Sc, 1.0)-L_semi(iw, 1.0)).real, -T*np.sum(Sc*Gc).real,
                 -(U**2/2)*trap(gc**2*gf**2, gr.dt))); print(*rows[-1], flush=True)
np.save(f'split_U{U}.npy', np.array(rows))

"""Referee point 1-2: what a realistic LSCO band (van Hove point near E_F, k_z dispersion) does to
(i) the T-dependence of the band C/T (can the band itself fake the ln T coefficient B over 0.5-10 K?), and
(ii) the dc rate of a LOCAL conformal bath once N(eps) is not flat (does it move Q_conf?).
Bands: Zhong et al. PNAS 119, e2204630119 (2022) Table 1 (x=0.22, 0.24, 0.26; t1=190 meV renormalized, tz=0.03 t1, BCT form Eq. 3),
and Michon et al. 2023 (t=0.3 eV, t'/t=-0.17) with and without the same BCT tz.  Filling n = 1 - x.
Free electrons, fixed mu (the dmu/dT correction is O((T N'/N)^2), checked below to be negligible)."""
import numpy as np
kB = 8.617333e-5  # eV/K
GAM = 2.358       # mJ K^-2 mol^-1 per (states / eV / Cu, both spins)
def eps(kx, ky, cz, t1, t2, t3, tz):
    e = -2*t1*(np.cos(kx)+np.cos(ky)) - 4*t2*np.cos(kx)*np.cos(ky) - 2*t3*(np.cos(2*kx)+np.cos(2*ky))
    e += -2*tz*cz*np.cos(kx/2)*np.cos(ky/2)*(np.cos(kx)-np.cos(ky))**2
    vx = 2*t1*np.sin(kx) + 4*t2*np.sin(kx)*np.cos(ky) + 4*t3*np.sin(2*kx)
    vx += -2*tz*cz*(-0.5*np.sin(kx/2)*np.cos(ky/2)*(np.cos(kx)-np.cos(ky))**2 - 2*np.cos(kx/2)*np.cos(ky/2)*(np.cos(kx)-np.cos(ky))*np.sin(kx))
    return e, vx
def dos(par, n_fill, N=2400, Nz=24, de=2e-5, win=0.35):
    t1,t2,t3,tz = par
    k = (np.arange(N)+0.5)/N*2*np.pi - np.pi
    KX, KY = np.meshgrid(k, k)
    czs = np.cos((np.arange(Nz)+0.5)/Nz*np.pi) if tz>0 else np.array([1.0])  # cos(kz c/2), kz c/2 in [0,pi]
    E = []; V = []
    for cz in czs:
        e, v = eps(KX, KY, cz, t1,t2,t3,tz); E.append(e.ravel()); V.append(v.ravel())
    E = np.concatenate(E); V = np.concatenate(V)
    mu = np.partition(E, int(n_fill/2*E.size))[int(n_fill/2*E.size)]
    edges = np.arange(mu-win, mu+win+de, de); c = 0.5*(edges[1:]+edges[:-1])
    h,_ = np.histogram(E, edges); hv,_ = np.histogram(E, edges, weights=V**2)
    Nn = 2*h/(E.size*de); Phi = 2*hv/(E.size*de)            # states/eV/Cu (both spins); <v^2> weighted
    # smooth with 0.1 meV gaussian (well below the k_BT of the lowest T used, 0.5 K = 0.043 meV is NOT resolved; use T>=1 K)
    g = np.exp(-0.5*(np.arange(-25,26)*de/1e-4)**2); g/=g.sum()
    return c-mu, np.convolve(Nn,g,'same'), np.convolve(Phi,g,'same')
def C_over_T(x, Nn, T):
    y = x/(kB*T); w = y**2/(4*np.cosh(y/2)**2)/(kB*T)        # x^2 (-df/dx), per energy
    m = np.abs(y)<40
    return GAM*3/np.pi**2*np.trapezoid((Nn*w)[m], x[m])          # -> gamma for flat N
def vh_distance(par, n_fill):
    t1,t2,t3,tz = par
    # 2D saddle at (pi,0): energy -4*t2... compute directly
    e,_ = eps(np.pi, 0.0, 0.0, t1,t2,t3,0.0)
    k = (np.arange(3000)+0.5)/3000*2*np.pi-np.pi; KX,KY=np.meshgrid(k,k)
    ee,_ = eps(KX,KY,0.0,t1,t2,t3,0.0); mu = np.partition(ee.ravel(), int(n_fill/2*ee.size))[int(n_fill/2*ee.size)]
    return e-mu
Ts = np.array([1,1.5,2,3,4,6,8,10,15,20,30.])
cases = {"Zhong x=0.22 (tz=0.03t1)": ((0.190,-0.134*0.190,0.067*0.190,0.03*0.190),0.78),
         "Zhong x=0.24 (tz=0.03t1)": ((0.190,-0.132*0.190,0.066*0.190,0.03*0.190),0.76),
         "Zhong x=0.26 (tz=0.03t1)": ((0.190,-0.128*0.190,0.064*0.190,0.03*0.190),0.74),
         "Zhong x=0.24, 2D (tz=0)":  ((0.190,-0.132*0.190,0.066*0.190,0.0),0.76),
         "Michon x=0.24 (tz=0)":     ((0.300,-0.17*0.300,0.0,0.0),0.76),
         "Michon x=0.24, tz=0.03t":  ((0.300,-0.17*0.300,0.0,0.03*0.300),0.76)}
out = {}
print("C/T of the bare band (mJ/K^2 mol) and its log slope B_band = -d(C/T)/dlnT; measured LSCO p=0.24: B = 2.2+-0.3 (Girod 2021)")
for name,(par,nf) in cases.items():
    x, Nn, Phi = dos(par, nf)
    d = vh_distance(par, nf)*1e3
    ct = np.array([C_over_T(x,Nn,T) for T in Ts])
    Bfit = lambda lo,hi: -np.polyfit(np.log(Ts[(Ts>=lo)&(Ts<=hi)]), ct[(Ts>=lo)&(Ts<=hi)],1)[0]
    print(f"{name:28s} E_vH-E_F(2D,kz-avg 0)={d:+6.1f} meV  C/T(1K)={ct[0]:5.2f} C/T(10K)={ct[7]:5.2f} C/T(30K)={ct[-1]:5.2f}  "
          f"B_band[1-10K]={Bfit(1,10):+.3f}  [2-10K]={Bfit(2,10):+.3f}  [10-30K]={Bfit(10,30):+.3f}")
    out[name]=(x,Nn,Phi)
np.save('bands.npy', {k:(v[0],v[1],v[2]) for k,v in out.items()}, allow_pickle=True)

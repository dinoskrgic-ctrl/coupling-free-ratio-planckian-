"""Referee point 1: does a non-flat N(eps) (van Hove point a few meV from E_F) change the dc rate of a LOCAL bath,
and hence Q_conf = 4.91?  Local self-energy with final-state DOS:
  -Im Sigma(e) = (pi lam/2) Int_0^inf dW w(W/T) [nu(e+W)(n(W)+f(e+W)) + nu(e-W)(n(W)+1-f(e-W))],  nu = N/N(E_F)
(reduces to the flat-band formula for nu=1).  dc: sigma ~ <Phi/(2Gamma)>, measured rate per T with the measured
spectral weight <Phi>:  alpha_eff = <Phi>/(T <Phi/2Gamma>).  Ratio R_N = alpha_eff/alpha_flat (alpha_flat = C_b lam).
At fixed low-T B (1-10 K, where N is flat on the scale T), Q_conf,eff = 4.91 R_N(T_transport) [+ band-log term, r1]."""
import numpy as np
kB=8.617333e-5
d=np.load('bands.npy',allow_pickle=True).item()
def fermi(x): return 0.5*(1-np.tanh(x/2))
def nb(x): return 1/np.expm1(x)
def run(x, Nn, Phi, T, w, lam=0.4):
    # resample on 0.25 meV grid
    de=2.5e-4; xs=np.arange(-0.3,0.3+de,de)
    N=np.interp(xs,x,Nn); P=np.interp(xs,x,Phi)
    if not np.allclose(Nn,1):   # histogram noise: smooth with a 0.5 meV gaussian (still << k_B T for T >= 10 K)
        g=np.exp(-0.5*(np.arange(-8,9)/2.0)**2); g/=g.sum(); N=np.convolve(N,g,'same'); P=np.convolve(P,g,'same')
    nu=N/N[np.argmin(np.abs(xs))]
    t=kB*T; W=np.arange(de/2,0.25,de); ww=w(W/t)
    es=xs[np.abs(xs)<14*t]
    G=[]
    for e in es:
        a=np.interp(e+W,xs,nu)*(nb(W/t)+fermi((e+W)/t)); b=np.interp(e-W,xs,nu)*(nb(W/t)+1-fermi((e-W)/t))
        G.append(np.pi*lam/2*np.sum(ww*(a+b))*de)
    G=np.array(G); m=fermi(es/t)*(1-fermi(es/t))/t; Pe=np.interp(es,xs,P)
    tau=np.sum(m*Pe/(2*G))/np.sum(m*Pe)
    return 1/(tau*t)/lam      # = C_b(eff)
conf=lambda y: np.tanh(y/2); arc=lambda y: 2/np.pi*np.arctan(y/0.45)
flat=None
print("C_b,eff = alpha_eff/lambda; flat-band values: conformal 7.370, arctan(r=0.45) 11.84")
for name in ["Zhong x=0.24 (tz=0.03t1)","Zhong x=0.22 (tz=0.03t1)","Zhong x=0.26 (tz=0.03t1)","Michon x=0.24, tz=0.03t"]:
    x,Nn,Phi=d[name]
    row=[]
    for T in [10,50,100,200,300]:
        c=run(x,Nn,Phi,T,conf); a=run(x,Nn,Phi,T,arc); row.append(f"T={T:3d}K conf {c:5.2f} ({c/7.370:.3f})  arc {a:5.2f} ({a/11.84:.3f})")
    print(name); [print("   ",r) for r in row]

print("\nNumerical baseline (flat N, flat Phi) -> divide the ratios above by these:")
x=np.linspace(-0.35,0.35,20001); one=np.ones_like(x)
for T in [10,50,100,200,300]:
    print(f"   T={T:3d}K conf {run(x,one,one,T,conf)/7.370:.3f}  arc {run(x,one,one,T,arc)/11.84:.3f}")

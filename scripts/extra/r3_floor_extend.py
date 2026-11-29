"""Referee point 6: the fixed-amplitude floor beyond gamma T/E_L = 1e-2 (300 K with E_L/gamma ~ 1 eV is ~0.026-0.03).
Same saddle as paper/v6/repro/scripts/universal_thermal_mass.py (units gamma=E_L=rho=1), extended to 5e-2."""
import numpy as np, sys, warnings
warnings.filterwarnings('ignore')
import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))  # [v10]
import bath
from scipy.integrate import quad
from scipy.optimize import brentq
rho=1.0; EL=1.0
for Ec,u in [(1.0,1e3),(0.3,1e3),(3.0,1e3),(1.0,1.0)]:
    def phi2_0(m): return rho/np.pi*quad(lambda e: np.log((m+e+Ec)/(m+e)),0,EL,limit=200,points=[max(m,1e-12)*10])[0]
    def phi2_T(T,m):
        h=lambda W: 2/np.expm1(W/T)*(np.arctan((m+EL)/W)-np.arctan(m/W))
        return rho/np.pi*(quad(h,1e-14,50*T,limit=400,points=[m,T])[0])
    P00=rho/np.pi*quad(lambda e: np.log((e+Ec)/e),0,EL,limit=200)[0]
    print(f"Ec={Ec} u*rho={u:g}")
    for T in [3e-3,1e-2,2e-2,3e-2,5e-2]:
        m=brentq(lambda m: m/u-(phi2_0(m)+phi2_T(T,m)-P00),1e-16,300*T); r=m/T
        w=bath.w_arc(r); print(f"   gamma T/E_L={T:.0e}: r={r:.3f} beta={bath.S0(w):.2f} C_b={bath.Cb(w):.2f}")

import numpy as np, json
from ysyk_direct import Model
from ysyk_real import RGrid, solve_real
T=0.012; ref=json.load(open("out/g10_dt0.02/ref.json"))
m=Model(g2=10.0,dtau=0.02); m.phi0sq=ref["phi0sq"]
s=m.solve(T,tol=1e-11); print("r",s["r"])
for N in (2**20, 2**21):
    g=RGrid(16.0,N); re=solve_real(T,s["r"],grid=g,tol=1e-9)
    rS=-re["S"].imag/np.pi; rP=re["PiR"].imag/np.pi; w=g.w
    gr=s["gr"]; idx=np.argsort(gr.n)
    for n in (0,1,3,10,50):
        wn=(2*n+1)*np.pi*T; k=np.where(gr.n==n)[0][0]
        Sm=np.trapezoid(rS/(1j*wn-w),w)
        print(N,"n",n,"Sigma matsu",s["S"][k].imag,"from real",Sm.imag)
    for n in (0,1,3,10):
        vn=2*n*np.pi*T; k=np.where(gr.n==n)[0][0]
        Pm=np.trapezoid(rP*(-1)*(-w)/(vn**2+w**2),w) # Pi(iv) = -int rho_P(x)/(iv - x) -> real part int rho_P x/(v^2+x^2)
        print(N,"n",n,"Pi(0)-Pi(iv) matsu",s["P"][k],"real", re["PiR"][g.i0].real - Pm, " Pi(iv) real",Pm, "matsu", s["Pi0"]-s["P"][k])

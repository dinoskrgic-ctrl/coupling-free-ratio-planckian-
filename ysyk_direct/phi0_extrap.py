import numpy as np, json
from scipy.interpolate import interp1d
from ysyk_direct import Model
m=Model(g2=10.0); res={}
for T0 in (4e-4,2e-4,1e-4):
    d=np.load(f"out/Pref_{T0:g}.npz"); vv,PP=d["v"],d["P"]
    Pf=interp1d(np.r_[0,vv],np.r_[0,PP],bounds_error=False,fill_value=(0,PP[-1]))
    res[T0]=[m.phi2_T0(lambda x: Pf(x), npts=n) for n in (40000,80000)]
    print(T0, res[T0])
T=np.array([4e-4,2e-4,1e-4]); p=np.array([res[t][1] for t in T])
lin=np.polyfit(T[1:],p[1:],1)[-1]; quad=np.polyfit(T,p,2)[-1]
print("extrap linear(2 lowest)",lin,"quadratic(3)",quad)
json.dump(dict(phi0sq=float(0.5*(lin+quad)), phi0sq_lin=float(lin), phi0sq_quad=float(quad), refs={str(k):v for k,v in res.items()},
     note="T=0 <phi^2> at r=0, from P(nu) of T0 solves, extrapolated T0 -> 0"), open("out/phi0_extrap.json","w"), indent=1)

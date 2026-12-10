"""phi0^2 (critical point, r(T=0) = 0): T=0 <phi^2> from P(nu) of solves at T0 = 4e-4, 2e-4, 1e-4, extrapolated to T0 -> 0.
usage: python3 make_ref.py outjson g2 dtau"""
import sys, json, numpy as np
from scipy.interpolate import interp1d
from ysyk_direct import Model
outj, g2, dtau = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
m = Model(g2=g2, dtau=dtau); T = np.array([4e-4, 2e-4, 1e-4]); p = []
for T0 in T:
    s = m.solve(T0, tol=1e-10, maxit=800)
    v = s["gr"].v; i = v > 0; vv, PP = v[i], s["P"][i]; o = np.argsort(vv); vv, PP = vv[o], PP[o]
    Pf = interp1d(np.r_[0, vv], np.r_[0, PP], bounds_error=False, fill_value=(0, PP[-1]))
    p.append(m.phi2_T0(lambda x: Pf(x))); print(T0, p[-1], s["it"], s["err"], flush=True)
p = np.array(p); lin = np.polyfit(T[1:], p[1:], 1)[-1]; quad = np.polyfit(T, p, 2)[-1]
json.dump(dict(phi0sq=float(0.5*(lin + quad)), phi0sq_lin=float(lin), phi0sq_quad=float(quad), T0=T.tolist(), phi2=p.tolist(), g2=g2, dtau=dtau), open(outj, "w"), indent=1)

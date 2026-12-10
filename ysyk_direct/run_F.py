"""Dense free-energy ladder (Matsubara only). usage: python3 run_F.py outfile g2 dtau phi0sq_ref_json [part nparts [Tlo Thi]]
Temperatures are snapped so that beta/0.02 is an even integer (hence also beta/0.01): the time step is then exactly the
same at every T and the O(dtau^2) error is a smooth function of T. Resumable: rows already in outfile are skipped."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from ysyk_direct import Model
out, g2, dtau, ref = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
part, nparts = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 else (0, 1)
Tlo, Thi = (float(sys.argv[7]), float(sys.argv[8])) if len(sys.argv) > 8 else (2e-4, 1.6e-2)
m = Model(g2=g2, dtau=dtau); m.phi0sq = json.load(open(ref))["phi0sq"]
Ns = np.unique(2*np.round(np.exp(np.linspace(np.log(1/(0.02*Tlo)), np.log(1/(0.02*Thi)), 41))/2).astype(int))
Ts = (1.0/(0.02*Ns))[part::nparts]                       # high T first
rows = [list(r) for r in np.load(out)] if os.path.exists(out) else []
done = {round(r[0], 15) for r in rows}
for T in Ts:
    if round(T, 15) in done: continue
    s = m.solve(T, tol=1e-11, maxit=600); assert abs(s["gr"].dt - dtau) < 1e-12*dtau
    F, p = m.free_energy(s); vv = s["gr"].v; k = np.argsort(np.abs(vv))[1]
    rows.append([T, F, s["r"], s["Pi0"], s["P"][k]/abs(vv[k]), s["it"], s["err"]])
    np.save(out, np.array(sorted(rows))); print(rows[-1], flush=True)

"""Q, r_p, alpha/(C_b lam), B/(gamma_b lam) for g^2 = 10 and 20 at common cT/Lam (universality check)."""
import json, numpy as np
gb = 2*np.pi/3
A = json.load(open("out/v2/q_direct.json")); Bj = json.load(open("out/g20/q_direct.json"))
def col(d, k): return np.array([r[k] for r in d["rows"]])
xa, xb = col(A, "x"), col(Bj, "x")
print("cT/Lam    r_p(10) r_p(20)  Q(10)  Q(20)  diff%   B/(gb lam) 10, 20   Q_formula(10, 20)  Q_paper")
for x in (7.6e-5, 1.5e-4, 3e-4, 6e-4, 1.2e-3, 1.8e-3):
    f = lambda d, xx, k: float(np.interp(np.log(x), np.log(xx), col(d, k)))
    qa, qb = f(A, xa, "Q"), f(Bj, xb, "Q")
    print(f"{x:.1e}   {f(A,xa,'r_p'):.3f}   {f(Bj,xb,'r_p'):.3f}   {qa:5.2f}  {qb:5.2f}  {100*(qb/qa-1):+.1f}   {f(A,xa,'B')/(gb*A['lam']):.3f} {f(Bj,xb,'B')/(gb*Bj['lam']):.3f}   {f(A,xa,'Q_formula_same_r'):.2f} {f(Bj,xb,'Q_formula_same_r'):.2f}   {f(A,xa,'Q_paper'):.2f}")

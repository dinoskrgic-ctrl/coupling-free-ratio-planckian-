"""Referee point 4: beta with the alpha scatter AND the lambda tension propagated.  C_b = alpha/lambda, beta from the
arctan family (other shapes within 5%).  alpha: optics 4.4-5.9 (our extraction, 100-300 K), quoted 5, dc 5.7 (A=0.63),
field-suppressed 20-40 K slope 0.61 -> 5.5.  lambda: 0.40 (optical slope), 0.46 (mass log), and lambda=0.43+-0.03 as one
systematic.  Conformal: C_b=7.37, beta=2, r=1.104."""
import numpy as np, sys
import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..")); import bath  # [v10] path made relative
from scipy.optimize import brentq
def r_of_Cb(c): return brentq(lambda r: bath.Cb(bath.w_arc(r))-c, 0.05, 5)
rows=[]
for a in [4.4,5.0,5.5,5.7,5.9]:
    for lam in [0.40,0.43,0.46]:
        c=a/lam; r=r_of_Cb(c); b=bath.S0(bath.w_arc(r)); rows.append((a,lam,c,r,b))
        print(f"alpha={a:.1f} lambda={lam:.2f}: C_b={c:5.2f} R_opt={2*c/np.pi:5.2f} (conf 4.69) r={r:.3f} beta={b:.2f} slower than conformal by {1.104/r:.2f}x")
cs=[x[2] for x in rows]; bs=[x[4] for x in rows]; rs=[x[3] for x in rows]
print(f"FULL ENVELOPE: C_b {min(cs):.1f}-{max(cs):.1f}, beta {min(bs):.2f}-{max(bs):.2f}, relaxation 1.104/r = {1.104/max(rs):.2f}-{1.104/min(rs):.2f}x")

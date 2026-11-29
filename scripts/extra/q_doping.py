"""Q across the LSCO doping series and the Planckian coefficient alpha*(T).
Inputs (all published):
  A1sq(p): Legros et al., Nat. Phys. 15, 142 (2019), Methods Table 3 (LSCO, d = 6.57 A):
           p = 0.21: 15.2 +- 1.5 Ohm/K (48 T, MR-corrected); 0.23: 11.4 +- 1.3 (48 T); 0.26: 8.2 +- 1.0 (18 T).
           p = 0.24: Michon et al. 2023 crystal, 0.61 uOhm cm/K at 16 T, 20-40 K -> 9.3 Ohm/K (d = 6.57 A).
  B(p):    Girod et al., PRB 103, 214506 (2021), Table 1: p = 0.22: 2.0, 0.24: 2.2, 0.25: 2.1 (+-0.3) mJ/K^2 mol.
           For p = 0.21, 0.23, 0.26 (no measurement) we use the flat value 2.1 +- 0.3 and flag it.
  gamma(T): Girod: B ln T0 = 16-19 mJ/K^2 mol in La-based cuprates, i.e. C/T = B ln(T0/T).
  Legros Table 2: LSCO p = 0.26 gamma = 14 +- 2, m* = 9.8 m0, alpha* = 0.9 +- 0.3;
                  Nd-LSCO p = 0.24 gamma = 17 (average of 12 at 10 K and 22 at 0.5 K), alpha* = 0.7 +- 0.4 (A1sq = 7.4, B = 2.87).
Formulas (SI):  Q = pi^2 e^2 kB N_A (K N_tot) A1sq / (3 hbar B)   [tight-binding; K N_tot dimensionless]
                Q = pi e^2 kB N_A n A1sq / (3 hbar B), n = 1 - p            [parabolic]
                alpha*(T) = Q_par B / gamma(T)                               [Legros convention]
"""
import numpy as np
e=1.602176634e-19; kB=1.380649e-23; NA=6.02214076e23; hb=1.054571817e-34
C0 = np.pi*e**2*kB*NA/(3*hb)          # SI prefactor; multiply by n*A1sq[Ohm/K]/B[J/K^2 mol]

def band_KN(tp_t, tpp_t, n, N=1400, eta=0.01):
    k=(np.arange(N)+0.5)/N*2*np.pi-np.pi; KX,KY=np.meshgrid(k,k)
    E=-2*(np.cos(KX)+np.cos(KY))-4*tp_t*np.cos(KX)*np.cos(KY)-2*tpp_t*(np.cos(2*KX)+np.cos(2*KY))
    vx=2*np.sin(KX)+4*tp_t*np.sin(KX)*np.cos(KY)+4*tpp_t*np.sin(2*KX)
    mu=np.sort(E.ravel())[int(n/2*E.size)]
    w=np.exp(-((E-mu)/eta)**2)/(np.sqrt(np.pi)*eta)
    Ntot=2*w.mean(); K=2*(vx**2*w).mean()
    return K*Ntot, mu            # t drops out of the product

data=[(0.21,15.2,1.5,None),(0.22,None,None,2.0),(0.23,11.4,1.3,None),(0.24,9.3,0.9,2.2),(0.25,None,None,2.1),(0.26,8.2,1.0,None)]
Bflat=2.1
bands=[("Michon TB (t'/t=-0.17)",-0.17,0.0),("Yoshida-type (-0.15,+0.075)",-0.15,0.075)]
rows=[]
print("p   A1sq   B(used)  n_eff[Michon]  n_eff[Yoshida]  Q_par   Q_TB(Michon)  Q_TB(Yoshida)   mu/t(Michon)")
for p,A,dA,Bm in data:
    if A is None: continue
    B = Bm if Bm else Bflat
    n=1-p
    ne=[]; 
    for name,tp,tpp in bands:
        KN,mu=band_KN(tp,tpp,n); ne.append((np.pi*KN,mu))
    Qp=C0*n*A/(B*1e-3)
    Qt=[C0*x[0]*A/(B*1e-3) for x in ne]
    rel=np.hypot(dA/A,0.3/B)
    rows.append((p,A,dA,B,Qp,Qt[0],Qt[1],rel))
    print(f"{p:.2f}  {A:5.1f}  {B:4.2f}{'' if Bm else '*'}    {ne[0][0]:6.3f}        {ne[1][0]:6.3f}       {Qp:5.2f}   {Qt[0]:6.2f}        {Qt[1]:6.2f}       {ne[0][1]:+.3f}")
print("* B not measured at this doping; flat value 2.1 +- 0.3 used. Relative errors (A and B in quadrature):",[f"{r[7]:.2f}" for r in rows])
np.save('q_doping_rows.npy',np.array(rows))

# alpha*(T): Legros convention, C/T = B ln(T0/T)
print("\nalpha*(T) = Q_par*B/gamma(T)")
for lab,Qp,B,BlnT0 in [("LSCO p=0.26",rows[-1][4],Bflat,(16,19)),("LSCO p=0.24",rows[2][4],2.2,(16,19))]:
    for T in (0.5,2,10,30):
        g=[b0-B*np.log(T) for b0 in BlnT0]
        print(f"  {lab}: T={T:5.1f} K  gamma={g[0]:.1f}-{g[1]:.1f}  alpha*={Qp*B/g[1]:.2f}-{Qp*B/g[0]:.2f}")
QpNd=C0*0.76*7.4/2.87e-3
for T,g in ((0.5,22),(10,12)):
    print(f"  Nd-LSCO p=0.24: T={T} K gamma={g} alpha*={QpNd*2.87/g:.2f}   (Q_par={QpNd:.2f}; Legros used gamma=17 -> {QpNd*2.87/17:.2f}, quoted 0.7+-0.4)")
print(f"  Legros check LSCO p=0.26: gamma=14 -> alpha*={rows[-1][4]*Bflat/14:.2f} (quoted 0.9+-0.3)")

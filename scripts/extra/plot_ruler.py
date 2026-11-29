"""The ruler figure: Q = alpha gamma_b / B for every system with published inputs, against the marks
derived in the paper.  Inputs: outputs/q_doping_rows.npy (LSCO doping series, from q_doping.py) and the
other-materials values typed in below (see NUMBERS.md, "Not recomputed").  Output: figures/fig_ruler.pdf"""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":8,"axes.linewidth":0.6,"font.family":"serif","mathtext.fontset":"cm"})
CU,RU,KO,SY,GR="#2a78d6","#6250d6","#eb6834","#1baf7a","#6b6a66"
QC=4*np.pi**3/(21*1.2020569031595942); CB2=2*np.pi**3/(7*1.2020569031595942)
rows=np.load("q_doping_rows.npy")   # p,A,dA,B,Qpar,QTB,QTBy,rel
R=[]  # label, Q, lo, hi, colour, hollow-companion (Q,lo,hi) or None
R.append(("two-band SYK, large $N$ (numerics)",QC*1.002,QC*1.001,QC*1.003,SY,None))
for r in rows:
    p,Qt,Qp,rel=r[0],r[5],r[4],r[7]
    if abs(p-0.24)<1e-3:
        R.append((f"LSCO $p={p:.2f}$ (TB, all systematics)",9.4,6.1,11.7,CU,(Qp,Qp*(1-rel),Qp*(1+rel))))
    else:
        R.append((f"LSCO $p={p:.2f}$"+("" if abs(p-0.24)<1e-3 else r"$^{\dagger}$"),Qt,Qt*(1-rel),Qt*(1+rel),CU,(Qp,Qp*(1-rel),Qp*(1+rel))))
R.append(("Nd-LSCO $p=0.24$, in-plane",8.34,6.97,9.71,CU,(4.35,4.15,4.5)))
R.append(("Nd-LSCO $p=0.24$, ADMR",4.58,2.95,6.21,CU,None))
R.append((r"Sr$_3$Ru$_2$O$_7$, 7.9 T",4.7,3.7,6.1,RU,None))
R.append((r"CeCu$_{5.9}$Au$_{0.1}$",1.83,0.39,3.6,KO,None))
R.append((r"YbRh$_2$Si$_2$",0.43,0.17,1.09,KO,None))
R.append((r"CeCoIn$_5$",0.35,0.18,1.17,KO,None))
R.append((r"Ce$_3$Pd$_{20}$Si$_6$",0.27,0.22,0.32,KO,None))
fig,a=plt.subplots(figsize=(6.8,3.3))
# marks
a.axvspan(0.08,QC,color=SY,alpha=0.07,lw=0)
a.axvspan(9,15.5,color=CU,alpha=0.10,lw=0)
a.axvline(QC,color=SY,lw=1.3); a.axvline(CB2,color=SY,lw=0.9,ls="--")
a.axvline(11.7,color=GR,lw=0.9,ls=":")
n=len(R); top=n+1.55
a.text(QC*0.96,top,"conformal, own dynamics\n$Q_{\\rm conf}=4\\pi^3/21\\zeta(3)$ (exact)",ha="right",va="top",fontsize=6.3,color="#11795a")
a.text(CB2*1.03,top,"conformal,\nany $\\eta\\leq1$",ha="left",va="top",fontsize=6.3,color="#11795a")
a.text(15.8,top,"self-damped\nfield",ha="left",va="top",fontsize=6.3,color=CU)
a.text(12.0,-0.55,"MFL ansatz",ha="left",va="center",fontsize=6.3,color=GR)
a.text(0.09,n-3.2,"$\\eta=Q/C_b\\lesssim0.25$:\nmost critical entropy\ndoes not relax current\n(Kondo lattices)",fontsize=6.3,color=GR,va="center")
ys=[]
for i,(lab,q,lo,hi,c,hol) in enumerate(R):
    y=n-1-i; ys.append(y)
    a.errorbar(q,y,xerr=[[q-lo],[hi-q]],fmt="o",ms=4,color=c,capsize=1.5,lw=0.9)
    if hol: a.errorbar(hol[0],y-0.18,xerr=[[hol[0]-hol[1]],[hol[2]-hol[0]]],fmt="o",ms=3.5,mfc="white",color=c,capsize=1.2,lw=0.7)
a.set_yticks(ys); a.set_yticklabels([r[0] for r in R],fontsize=6.6); a.tick_params(axis="y",length=0)
a.set_xscale("log"); a.set_xlim(0.08,40); a.set_ylim(-0.8,n+1.7)
a.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v,_: f"{v:g}"))
a.set_xlabel(r"$Q=\alpha\gamma_b/B$")
fig.tight_layout(pad=0.3); fig.savefig("../figures/fig_ruler.pdf"); fig.savefig("../figures/fig_ruler_preview.png",dpi=200)

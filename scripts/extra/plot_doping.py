"""Two-panel figure: (a) Q(p) across LSCO p = 0.21-0.26; (b) alpha*(T) = Q B / gamma(T).
Reads q_doping_rows.npy written by q_doping.py.  Output: ../fig_doping_alphastar.pdf"""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":8,"axes.labelsize":10.5,"xtick.labelsize":9,"ytick.labelsize":9,"axes.linewidth":0.6,"xtick.major.width":0.6,"ytick.major.width":0.6,
                     "font.family":"serif","mathtext.fontset":"cm","legend.frameon":False})
C1,C2,C3,GR="#2a78d6","#eb6834","#1baf7a","#6b6a66"
rows=np.load("q_doping_rows.npy")       # p,A,dA,B,Qpar,QTB_Michon,QTB_Yoshida,rel
measB={0.24}
Qconf=4*np.pi**3/(21*1.2020569031595942)
fig,(a,b)=plt.subplots(2,1,figsize=(3.4,4.6))
for col,(lab,ci,c,m,dx) in enumerate([("parabolic, $n=1-p$",4,C1,"o",-0.0015),("tight binding (Michon)",5,C2,"s",0.0015)]):
    for r in rows:
        p,Q,rel=r[0],r[ci],r[7]; filled=round(p,2) in measB
        a.errorbar(p+dx,Q,yerr=rel*Q,fmt=m,ms=5,color=c,mfc=c if filled else "white",mew=1.2,capsize=2,lw=1)
    a.plot(rows[:,0]+dx,rows[:,ci],"-",color=c,lw=0.8,alpha=0.6,label=lab)
a.axhline(Qconf,ls="--",color=GR,lw=1); a.text(0.2095,Qconf+0.5,r"$Q_{\rm conf}=4.91$",color=GR,fontsize=8.4)
a.set_xlim(0.205,0.265); a.set_ylim(0,25); a.set_xlabel("doping $p$"); a.set_ylabel("$Q=\\alpha\\gamma_b/B$")
a.legend(loc="upper right",fontsize=8.4,handlelength=1.5); a.text(0.012,0.92,"(a) LSCO",transform=a.transAxes)
a.text(0.207,1.2,"filled: $B$ measured; open: $B=2.1\\pm0.3$ assumed",fontsize=7.2,color=GR)
# (b) alpha*(T)
T=np.logspace(np.log10(0.4),np.log10(40),200)
for lab,Q,B,c in [("LSCO $p=0.24$",rows[2,4],2.2,C1),("LSCO $p=0.26$",rows[3,4],2.1,C2)]:
    lo=Q*B/(19-B*np.log(T)); hi=Q*B/(16-B*np.log(T))
    b.fill_between(T,lo,hi,color=c,alpha=0.25,lw=0); b.plot(T,np.sqrt(lo*hi),color=c,lw=1.2,label=lab)
QNd=np.pi*1.602176634e-19**2*1.380649e-23*6.02214076e23/(3*1.054571817e-34)*0.76*7.4/2.87e-3
TNd=np.logspace(np.log10(0.5),1,100); gNd=22-(10/np.log(20))*np.log(TNd/0.5)
b.plot(TNd,QNd*2.87/gNd,color=C3,lw=1.2,ls="-.",label="Nd-LSCO $p=0.24$")
# Legros et al. values, placed where their gamma holds
t1,t2=np.exp((16-14)/2.1),np.exp((19-14)/2.1)    # gamma=14 for B lnT0 = 16..19
Tc=np.sqrt(t1*t2); b.errorbar(Tc,0.9,yerr=0.3,xerr=[[Tc-t1],[t2-Tc]],fmt="D",ms=5,color=C2,mfc="white",mew=1.2,capsize=2,lw=1)
TNdL=0.5*np.exp((22-17)/(10/np.log(20)))
b.errorbar(TNdL,0.7,yerr=0.4,fmt="^",ms=5,color=C3,mfc="white",mew=1.2,capsize=2,lw=1)
b.text(0.6,1.72,"open: Legros et al. $\\alpha^*$",fontsize=7.2,color=GR)
b.set_xscale("log"); b.set_xlim(0.4,40); b.set_ylim(0.2,2.0)
b.set_xlabel("$T$ (K)"); b.set_ylabel("$\\alpha^*(T)$")
b.legend(loc="upper left",bbox_to_anchor=(0.0,0.9),fontsize=8,handlelength=1.8); b.text(0.012,0.92,"(b)",transform=b.transAxes)
fig.tight_layout(pad=0.3); fig.savefig("../figures/fig_doping_alphastar.pdf"); fig.savefig("../figures/fig_doping_alphastar_preview.png",dpi=200)
print("T(gamma=14) range",t1,t2,"Nd gamma=17 at",TNdL,"QNd",QNd)

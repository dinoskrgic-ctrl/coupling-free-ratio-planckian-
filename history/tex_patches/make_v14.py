"""Build entropy_v14.tex from Dino's Mac v13 (md5 594cc357...) by additive edits. Usage: python make_v14.py v13.tex bib13 outdir"""
import sys, hashlib
src, bibsrc, out = sys.argv[1:4]
s = open(src, encoding='utf-8').read(); b = open(bibsrc, encoding='utf-8').read()
print('v13 md5', hashlib.md5(s.encode()).hexdigest())
E = []
def rep(old, new):
    n = s.count(old)
    if n != 1: sys.exit('ABORT: %d matches for: %s' % (n, old[:80]))
    E.append((old, new))

# 1. abstract: one data sentence
rep(r"""two to four times more slowly than a conformal bath. %For La""",
r"""two to four times more slowly than a conformal bath. Published data on twelve strange metals sort by family: $Q\approx5$-$10$ in hole-doped cuprates, $4.7$ in Sr$_{3}$Ru$_{2}$O$_{7}$, and $0.04$-$1.8$ in Kondo lattices, where most of the logarithmic entropy does not scatter the current. %For La""")

# 2. intro: cross-material sentence after the LSCO paragraph
rep(r"""They are consistent with the Yukawa-SYK boson but do not distinguish it from other slow baths.
""",
r"""They are consistent with the Yukawa-SYK boson but do not distinguish it from other slow baths.

Across twelve strange metals with both laws, $Q$ separates the families (Sec.~\ref{sec:across}). Hole-doped cuprates lie at or above the conformal value, Sr$_{3}$Ru$_{2}$O$_{7}$ at it, and Kondo lattices three to a hundred times below it. Since $Q$ contains no mass, it also removes the choice of mass that divides the claims for and against Planckian scattering in heavy fermions~\cite{Bruin2013,TaupinPaschen2022}.
""")

# 3. band-free product near Eq. Qmeas
rep(r"""The dependence on the band is quantified in Sec.~\ref{sec:data}.
""",
r"""The dependence on the band is quantified in Sec.~\ref{sec:data}. The product is also unchanged by a mass renormalization that is the same everywhere on the Fermi surface, since the Drude weight falls by the factor by which the Sommerfeld coefficient rises. It can therefore be measured on the renormalized quasiparticles, for example from the areas and masses of quantum-oscillation pockets, as long as all pockets are renormalized by the same factor. This fails when light and heavy pockets coexist, as in heavy fermions. Nor is it the measured Drude weight times the measured $C/T$ in the logarithmic regime: $C/T$ then also contains the entropy of the bath, and the product comes out too large by up to $1/\eta$.
""")

# 4. Skrlec-Hlubina fix (prior art on beta)
rep(r"""To our knowledge, $\beta$ has so far been treated as a fit parameter: Ref.~\cite{Reber2019} compared it with the value $\pi$ of a Fermi liquid, and the semi-holographic model of Ref.~\cite{Smit2021} gives $\beta=2$-$3$. In the class of Sec.~\ref{sec:model}, $\beta$ has a direct meaning.""",
r"""Ref.~\cite{Reber2019} compared it with the value $\pi$ of a Fermi liquid, and the semi-holographic model of Ref.~\cite{Smit2021} gives $\beta=2$-$3$. Ref.~\cite{SkrlecHlubina2024} showed in Eliashberg theory that the same coefficient is set by the shape of $\aF$, for temperature-independent spectra $\aF\propto\Omega^{s}$, which give a rate $\propto T^{1+s}$; as $s\to0$ their coefficient diverges. A finite $\beta$ together with a $T$-linear rate therefore requires a spectrum that scales with $\Omega/T$, as in the class of Sec.~\ref{sec:model}. In this class $\beta$ has a direct meaning, which to our knowledge has not been noted.""")

# 5. map figure: v14 file + caption
rep(r"""\includegraphics[width=\columnwidth]{fig1_map_v11.pdf}""", r"""\includegraphics[width=\columnwidth]{fig_map_v14.pdf}""")
rep(r"""Vertical band: the range of $\beta$ from photoemission on Bi-based cuprates. No bath with $w\le1$ reaches the grey area above $\eta=1$.}""",
r"""Vertical band: the range of $\beta$ from photoemission on Bi-based cuprates. Orange square: YbRh$_{2}$Si$_{2}$, with $\beta$ from its optical rate~\cite{Kimura2006} and $\eta=Q/C_{b}$, a rough estimate (Sec.~\ref{sec:across}). No bath with $w\le1$ reaches the grey area above $\eta=1$.}""")

# 6. IV.E -> new Sec. V "Q across strange metals"
rep(r"""\subsection{Other materials}
\label{sec:materials}

\label{sec:ruler}
""",
r"""%=====================================================================
\section{$Q$ across strange metals}
\label{sec:across}
\label{sec:materials}
\label{sec:ruler}
""")
rep(r"""Figure~\ref{fig:ruler} places the published values on a single scale.""", r"""Figure~\ref{fig:kw} places the published values on a single scale.""")

NEW = r"""Whether their bath is local has not been established.

Figure~\ref{fig:kw} plots the two halves of $Q$ against each other, as the Kadowaki-Woods plot does for Fermi liquids: the logarithmic coefficient $B$ and the product $\alpha\gamma_{b}$, both per unit volume, so that lines of constant $Q$ are diagonals. Besides the materials above, it includes three more Kondo lattices with both laws: YbAgGe~\cite{Niklowitz2006,Tokiwa2006}, Ce$_{2}$PdIn$_{8}$~\cite{Dong2011,Tokiwa2011} and the ferromagnetic CeRh$_{6}$Ge$_{4}$~\cite{Shen2020} (Appendix~\ref{app:datadetails}). Per unit volume, $B$ is about a hundred times larger in the Kondo lattices than in the cuprates, while $\alpha\gamma_{b}$ is at most a few times larger, except in CeCu$_{5.9}$Au$_{0.1}$. The points fall into families. Hole-doped cuprates lie at $Q\approx5$-$10$, between the conformal value and the Yukawa-SYK band; Sr$_{3}$Ru$_{2}$O$_{7}$ lies on the conformal line; the antiferromagnetic Kondo lattices lie at $0.2$-$1.8$, five of them at $0.2$-$0.4$ while their $B$ varies sevenfold; and the ferromagnetic CeRh$_{6}$Ge$_{4}$ lies lowest, at $0.04$. The gap of one to two decades between the cuprates and the Kondo lattices survives every choice of band. The finer split inside the upper group does not, since the band moves the cuprate values by a factor $1.5$-$2$. In LSCO the band cannot be much larger than assumed: $\eta\le1$ with the optical $\lambda=0.40$-$0.46$ and $B=2.2\pm0.3$ allows at most $1.06$-$1.6$ times the band product of Ref.~\cite{Michon2023}. Each heavy-fermion bar spans a factor of about $5$, because the carrier density enters as $n^{4/3}$, so the clustering near $0.3$ is suggestive only.

\textit{Why the families sort.} By Eq.~(\ref{eq:Q}), a low $Q$ means either a fast bath, which lowers $C_{b}$, or a logarithm that sits mostly outside the electrons that carry the current, which lowers $\eta$. The optical ratio of Eq.~(\ref{eq:Ropt}) measures $C_{b}$ alone and tells the two apart. For LSCO at $p=0.24$ it gives $C_{b}=9.7$-$15.1$ and $\eta=0.62$-$0.97$. For YbRh$_{2}$Si$_{2}$, the optical rate of Ref.~\cite{Kimura2006} gives roughly $R_{\rm opt}\approx5$ ($4$-$8$), so $C_{b}\approx8$ ($6$-$13$) and $\beta\approx2.2$ ($1.7$-$3.6$), comparable to LSCO and consistent with a conformal spectrum. With $Q=0.43$ this gives $\eta\approx0.05$ ($0.014$-$0.17$) (Fig.~\ref{fig:map}). The low $Q$ of YbRh$_{2}$Si$_{2}$ is therefore not a fast bath: about $95\%$ of its logarithmic entropy sits in degrees of freedom that do not relax the current, in a Kondo lattice naturally the local $f$ moments. In the cuprates most of the logarithm is in the conducting electrons. Across families $Q$ thus sorts mainly by $\eta$, and within a family by $C_{b}$. The ferromagnetic CeRh$_{6}$Ge$_{4}$ has the lowest value, as expected for fluctuations near zero momentum, which carry entropy but relax little current (Sec.~\ref{sec:model}). The optical ratio is a change of variables, not a fit: the extended-Drude rate and mass are read from the measured conductivity. The test of a single local bath is that the high-frequency slope of the rate and the logarithm of the optical mass give the same $\lambda$. In LSCO they agree to $15\%$ (Sec.~\ref{sec:local}). In YbRh$_{2}$Si$_{2}$ the mass logarithm between $2$ and $10$~meV is about three times the rate slope, probably because the edge of the hybridization gap at $10$-$20$~meV distorts it, so this point is a rough estimate from one material.

\textit{Which mass.} Because $Q$ contains no mass, it settles a disagreement about heavy fermions that is only about the mass. With masses from quantum oscillations, the heavy-fermion compounds of Ref.~\cite{Bruin2013} scatter at the Planckian rate; with the much larger masses implied by the specific heat and the Fermi-liquid $T^{2}$ coefficient, they scatter far below it~\cite{TaupinPaschen2022}. In $Q$ the mass is replaced by $B$, and the Kondo lattices lie one to two decades below the cuprates. By Eq.~(\ref{eq:alphastar}), $Q\simeq\alpha^{*}\ln(T_{0}/T)$ with the mass read at temperature $T$, so this is the sub-Planckian result of Ref.~\cite{TaupinPaschen2022} without the choice of temperature, and with values from theory to compare it to. What $Q$ adds is the reading: the critical entropy of the Kondo lattices is large, but most of it does not scatter the current.

\textit{Which materials show both laws.} Only three families do: hole-doped cuprates near $p^{*}$, Sr$_{3}$Ru$_{2}$O$_{7}$, and Ce- and Yb-based Kondo lattices. Many strange metals have a $T$-linear resistivity, but to our knowledge no logarithm in $C/T$ at low temperature has been reported for the electron-doped cuprates, Bi$_{2}$Sr$_{2}$CaCu$_{2}$O$_{8+\delta}$, Tl$_{2}$Ba$_{2}$CuO$_{6+\delta}$, YBa$_{2}$Cu$_{3}$O$_{7-\delta}$, BaFe$_{2}$(As$_{1-x}$P$_{x}$)$_{2}$, K-doped SrFe$_{2}$As$_{2}$, the organic conductors, twisted bilayer graphene or the infinite-layer nickelates~\cite{HartnollMackenzie2022,Phillips2022}; there $Q$ cannot yet be formed. Others show the logarithm with $\rho-\rho_{0}\propto T^{3/2}$, such as NbFe$_{2}$~\cite{Brando2008}, YFe$_{2}$Ge$_{2}$~\cite{Zou2014} and CeNi$_{2}$Ge$_{2}$~\cite{Gegenwart1999}. For a local bath a logarithm comes with a $T$-linear rate (Appendix~\ref{app:outside}), so these lie outside the class. The specific heat at low temperature and high field of La$_{2-x}$Ce$_{x}$CuO$_{4}$ or Pr$_{2-x}$Ce$_{x}$CuO$_{4}$ at the critical doping, or an entropy measurement in twisted graphene, could add a family (Table~\ref{tab:tests}).

\begin{figure}[t]
\includegraphics[width=\columnwidth]{fig_kw_v14.pdf}
\caption{Strange metals on a Kadowaki-Woods-type plot. Horizontal: the coefficient $B$ of $\ln(1/T)$ in $C/T$; vertical: $\alpha\gamma_{b}$; both per unit volume, so that $Q=\alpha\gamma_{b}/B$ is constant on the diagonals. Green dashed: the conformal value $4.91$; blue band: the Yukawa-SYK boson with a purely random coupling, $Q=9$-$12$; grey dashed: $Q=1$ and $0.1$. Circles: hole-doped cuprates (LSCO at $p=0.24$ and $0.25$, Nd-LSCO, Eu-LSCO and Bi$_{2}$Sr$_{2}$CuO$_{6+\delta}$; open, Nd-LSCO with the ADMR rate). Diamond: Sr$_{3}$Ru$_{2}$O$_{7}$. Squares: antiferromagnetic Kondo lattices; triangle: the ferromagnetic CeRh$_{6}$Ge$_{4}$. Horizontal bars: the error on $B$; vertical bars: the range of $Q$, set mainly by the band for the cuprates and by the carrier density for the heavy fermions. Outside the cuprates the inputs come from different samples, and several were read from published figures (Appendix~\ref{app:datadetails}).}
\label{fig:kw}
\end{figure}
"""
rep("Whether their bath is local has not been established.\n", NEW)

# ruler figure: keep commented out so it can be restored
i0 = s.index(r"\includegraphics[width=\columnwidth]{fig_ruler_v13.pdf}")
fb = s.rindex(r"\begin{figure}[t]", 0, i0); fe = s.index(r"\end{figure}", i0) + len(r"\end{figure}")
ruler = s[fb:fe]
rep(ruler, "%v14: ruler figure replaced by Fig.~\\ref{fig:kw}; kept here commented out.\n" + "\n".join("%" + l for l in ruler.split("\n")))

# 7. discussion: contributions + closing sentence
rep(r"""and the analysis of the published data with its systematics.""",
r"""the analysis of the published data with its systematics; and the comparison of twelve strange metals on one plot.""")
rep(r"""so its bath is not a conformal bath of this class. The measurement""",
r"""so its bath is not a conformal bath of this class. Across twelve strange metals, $Q$ separates hole-doped cuprates, Sr$_{3}$Ru$_{2}$O$_{7}$ and Kondo lattices by up to two decades. The measurement""")

# 8. tests table rows
rep(r"""Quantum-oscillation mass vs $C/T$ & Uniform coupling vs reservoir & - & mass short of $C/T$ for a reservoir & - \\
""",
r"""Quantum-oscillation mass vs $C/T$ & Uniform coupling vs reservoir & - & mass short of $C/T$ for a reservoir & - \\
Optical rate of Sr$_{3}$Ru$_{2}$O$_{7}$ at its critical field & $\beta$, given $Q=4.7$ & $2.0$ & $3.2$ ($\eta\approx0.4$) & $>2$ \\
Optical rate of CeCoIn$_{5}$ at $H_{c2}$ & $R_{\rm opt}$, hence $\eta=Q/C_{b}$ & $4.69$ & $\ge6.4$ & $>4.69$ \\
Hall coefficient of CeRh$_{6}$Ge$_{4}$ at $p_{c}$ & Carrier density, hence $Q$ & \multicolumn{3}{l}{fixes $Q$, now $0.01$-$0.12$} \\
High-field $C/T$ of La$_{2-x}$Ce$_{x}$CuO$_{4}$ or Pr$_{2-x}$Ce$_{x}$CuO$_{4}$ at the critical doping & $B$, hence $Q$ & $\le4.91$-$5.17$ & $9$-$16$ & $>4.91$ \\
""")

# 9. appendix: other materials
rep(r"""For heavy fermions we obtain $Q$ from the slope, $B$ and a carrier density $n$: CeCoIn$_{5}$ $0.35$ ($0.18$-$1.17$, $n=10$-$12.5$~nm$^{-3}$),""",
r"""For heavy fermions we obtain $Q$ from the slope, $B$ and a carrier density $n$: CeCoIn$_{5}$ $0.19$ ($0.10$-$0.64$, $n=10$-$12.5$~nm$^{-3}$),""")
rep(r"""a measurement of $\gamma$ in LaCoIn$_{5}$ would fix it.
""",
r"""a measurement of $\gamma$ in LaCoIn$_{5}$ would fix it.

\textit{Checks of $B$ for the heavy fermions.} We compared $B$ with the original specific-heat data. For YbRh$_{2}$Si$_{2}$ the data give $0.14$-$0.17$~J\,K$^{-2}$\,mol$^{-1}$~\cite{Gegenwart2002,Custers2003}, against the $0.151$ we use. For Ce$_{3}$Pd$_{20}$Si$_{6}$ they give $1.39$ per formula unit~\cite{Custers2012}, against $1.33$; the logarithm was measured at $1$~T, near the first critical field of $0.9$~T, while the slope of Ref.~\cite{TaupinPaschen2022} refers to the second critical point near $2$~T, and the slope at $1$~T, about $25~\mu\Omega$\,cm/K, gives $Q\approx0.37$. For CeCu$_{5.9}$Au$_{0.1}$ we use $0.578$~\cite{Lohneysen2007}. For CeCoIn$_{5}$ at $5$~T~\cite{Bianchi2003}, $C/T$ gives $B=0.40$ between $0.1$ and $1$~K, where the resistivity is $T$-linear, but $0.22$ between $1$ and $2.5$~K; we use $0.40$, and the higher window would give $Q=0.35$.

\textit{Three more Kondo lattices.} YbAgGe, with the field in the basal plane at $4.5$-$7$~T: slope $27$-$59~\mu\Omega$\,cm/K~\cite{Niklowitz2006,TaupinPaschen2022}, $n=1.6$~nm$^{-3}$ from the Hall effect (we take $1.0$-$2.5$)~\cite{TaupinPaschen2022}, and $B=0.22$-$0.46$~J\,K$^{-2}$\,mol$^{-1}$~\cite{Tokiwa2006}, whose $C/T$ flattens below about $0.4$~K so that the logarithm spans only a decade; $Q=0.29$ ($0.07$-$1.1$). Ce$_{2}$PdIn$_{8}$ near its upper critical field: slope $2.0$-$2.2~\mu\Omega$\,cm/K~\cite{Dong2011} and $B=0.19$-$0.20$~J\,K$^{-2}$\,mol$^{-1}$ at $2$~T~\cite{Tokiwa2011}, with $n$ unknown and taken as $1.5$-$12$~nm$^{-3}$; $Q=0.38$ ($0.10$-$1.8$). CeRh$_{6}$Ge$_{4}$ at its critical pressure of $0.8$~GPa: slope $0.33~\mu\Omega$\,cm/K, linear from $0.04$ to $5$~K, and $B=0.28$-$0.30$~J\,K$^{-2}$\,mol$^{-1}$~\cite{Shen2020}, with $n$ taken as $2$-$12$~nm$^{-3}$; $Q=0.04$ ($0.01$-$0.12$). For Fig.~\ref{fig:kw}, $B$ of Sr$_{3}$Ru$_{2}$O$_{7}$ is $36$~mJ\,K$^{-2}$\,mol-Ru$^{-1}$ at $7.9$~T~\cite{Rost2011}. These values, and those for YbAgGe, Ce$_{2}$PdIn$_{8}$ and CeRh$_{6}$Ge$_{4}$, were read from published figures by eye.

\textit{Optics of YbRh$_{2}$Si$_{2}$.} From the optical scattering rate of Ref.~\cite{Kimura2006}, the high-frequency slope is about $5.2$ and the low-frequency rate at $1.8$~meV about $27\,\kB T$, so $R_{\rm opt}\approx5$ ($4$-$8$), $C_{b}=\pi R_{\rm opt}/2\approx8$ ($6$-$13$) and $\beta\approx2.2$ ($1.7$-$3.6$). The same rate with the dc slope implies $\hbar\omega_{p}\approx3.1$~eV, consistent with the Hall carrier density. The spectrum comes from reflectivity and Kramers-Kronig with an extrapolation below $2$~meV, and its lowest frequency is about $4\,\kB T$ at $5.5$~K, so these numbers are rough.
""")

for o, n in E: s = s.replace(o, n, 1)
s = s.replace(r"\bibliography{refs_v13}", r"\bibliography{refs_v14}")

bib_new = r"""
@article{SkrlecHlubina2024,
  author  = {\v{S}krlec, A. and Hlubina, R.},
  title   = {Temperature dependence of the quasiparticle weight in metals with local self-energy},
  journal = {Phys. Rev. B}, volume = {110}, pages = {155136}, year = {2024},
  doi     = {10.1103/PhysRevB.110.155136}
}
@article{Niklowitz2006,
  author  = {Niklowitz, P. G. and Knebel, G. and Flouquet, J. and Bud'ko, S. L. and Canfield, P. C.},
  title   = {Field-induced non-{F}ermi-liquid resistivity of stoichiometric {YbAgGe} single crystals},
  journal = {Phys. Rev. B}, volume = {73}, pages = {125101}, year = {2006},
  doi     = {10.1103/PhysRevB.73.125101}
}
@article{Tokiwa2006,
  author  = {Tokiwa, Y. and Pikul, A. and Gegenwart, P. and Steglich, F. and Bud'ko, S. L. and Canfield, P. C.},
  title   = {Low-temperature thermodynamic properties of the heavy-fermion compound {YbAgGe} close to the field-induced quantum critical point},
  journal = {Phys. Rev. B}, volume = {73}, pages = {094435}, year = {2006},
  doi     = {10.1103/PhysRevB.73.094435}, eprint = {cond-mat/0511125}, archivePrefix = {arXiv}
}
@article{Dong2011,
  author  = {Dong, J. K. and Zhang, H. and Qiu, X. and Pan, B. Y. and Dai, Y. F. and Guan, T. Y. and Zhou, S. Y. and Gnida, D. and Kaczorowski, D. and Li, S. Y.},
  title   = {Field-induced quantum critical point and nodal superconductivity in the heavy-fermion superconductor {Ce$_2$PdIn$_8$}},
  journal = {Phys. Rev. X}, volume = {1}, pages = {011010}, year = {2011},
  doi     = {10.1103/PhysRevX.1.011010}, eprint = {1008.0679}, archivePrefix = {arXiv}
}
@article{Tokiwa2011,
  author  = {Tokiwa, Y. and Gegenwart, P. and Gnida, D. and Kaczorowski, D.},
  title   = {Quantum criticality near the upper critical field of {Ce$_2$PdIn$_8$}},
  journal = {Phys. Rev. B}, volume = {84}, pages = {140507(R)}, year = {2011},
  doi     = {10.1103/PhysRevB.84.140507}, eprint = {1108.2362}, archivePrefix = {arXiv}
}
@article{Shen2020,
  author  = {Shen, B. and Zhang, Y. and Komijani, Y. and Nicklas, M. and Borth, R. and Wang, A. and Chen, Y. and Nie, Z. and Li, R. and Lu, X. and Lee, H. and Smidman, M. and Steglich, F. and Coleman, P. and Yuan, H.},
  title   = {Strange-metal behaviour in a pure ferromagnetic {K}ondo lattice},
  journal = {Nature}, volume = {579}, pages = {51}, year = {2020},
  doi     = {10.1038/s41586-020-2052-z}, eprint = {1907.10470}, archivePrefix = {arXiv}
}
@article{Custers2012,
  author  = {Custers, J. and Lorenzer, K.-A. and M\"uller, M. and Prokofiev, A. and Sidorenko, A. and Winkler, H. and Strydom, A. M. and Shimura, Y. and Sakakibara, T. and Yu, R. and Si, Q. and Paschen, S.},
  title   = {Destruction of the {K}ondo effect in the cubic heavy-fermion compound {Ce$_3$Pd$_{20}$Si$_6$}},
  journal = {Nat. Mater.}, volume = {11}, pages = {189}, year = {2012},
  doi     = {10.1038/nmat3214}, eprint = {1212.3166}, archivePrefix = {arXiv}
}
@article{Brando2008,
  author  = {Brando, M. and Duncan, W. J. and Moroni-Klementowicz, D. and Albrecht, C. and Gr\"uner, D. and Ballou, R. and Grosche, F. M.},
  title   = {Logarithmic {F}ermi-liquid breakdown in {NbFe$_2$}},
  journal = {Phys. Rev. Lett.}, volume = {101}, pages = {026401}, year = {2008},
  doi     = {10.1103/PhysRevLett.101.026401}
}
@article{Zou2014,
  author  = {Zou, Y. and Feng, Z. and Logg, P. W. and Chen, J. and Lampronti, G. I. and Grosche, F. M.},
  title   = {Fermi liquid breakdown and evidence for superconductivity in {YFe$_2$Ge$_2$}},
  journal = {Phys. Status Solidi RRL}, volume = {8}, pages = {928}, year = {2014},
  doi     = {10.1002/pssr.201409418}
}
@article{Gegenwart1999,
  author  = {Gegenwart, P. and Kromer, F. and Lang, M. and Sparn, G. and Geibel, C. and Steglich, F.},
  title   = {Non-{F}ermi-liquid effects at ambient pressure in a stoichiometric heavy-fermion compound with very low disorder: {CeNi$_2$Ge$_2$}},
  journal = {Phys. Rev. Lett.}, volume = {82}, pages = {1293}, year = {1999},
  doi     = {10.1103/PhysRevLett.82.1293}
}
"""
for k in ['SkrlecHlubina2024','Niklowitz2006','Tokiwa2006','Dong2011','Tokiwa2011','Shen2020','Custers2012','Brando2008','Zou2014','Gegenwart1999']:
    if '{'+k+',' in b: sys.exit('ABORT bib key exists '+k)
b2 = b.rstrip('\n') + '\n' + bib_new
open(out+'/entropy_v14.tex','w',encoding='utf-8').write(s); open(out+'/refs_v14.bib','w',encoding='utf-8').write(b2)
print('edits', len(E), 'v14 md5', hashlib.md5(s.encode()).hexdigest())

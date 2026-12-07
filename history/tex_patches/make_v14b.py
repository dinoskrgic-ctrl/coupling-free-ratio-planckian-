"""v14 -> v14 (b): answers to the three referee-style objections (2026-12-01). Usage: python make_v14b.py tex bib"""
import sys, hashlib
tex, bib = sys.argv[1:3]
s = open(tex, encoding='utf-8').read(); b = open(bib, encoding='utf-8').read()
print('in md5', hashlib.md5(s.encode()).hexdigest())
E = []
def rep(old, new):
    n = s.count(old)
    if n != 1: sys.exit('ABORT %d: %s' % (n, old[:90]))
    E.append((old, new))

# --- Objection 1: quasi-elastic channel without logarithmic entropy
rep(r"""In this class this means a bath that relaxes at""", r"""In this class, if no other channel adds a $T$-linear rate, this means a bath that relaxes at""")
rep(r"""A channel that remains $T$-linear with $\omega/T$ scaling down to $1$~K has, by Kramers-Kronig, a logarithmic mass enhancement and hence logarithmic entropy, so it contributes to $B$. This leaves scatterers that are effectively static down to the lowest temperatures. Such scatterers carry their own entropy, which would appear as a Curie- or Schottky-like term in $C/T$ at low temperature.""",
r"""A channel whose rate is $T$-linear and depends on $\omega/T$ has, by Kramers-Kronig, a logarithmic mass enhancement and hence logarithmic entropy, so it contributes to $B$. A rate that is $T$-linear and flat in frequency escapes this argument. A quasi-elastic local bath gives such a rate, for example a glass of two-level systems with a flat distribution of splittings, which relax slowly compared with $\kB T/\hbar$. Its heat capacity is linear in $T$, so it adds a constant to $C/T$ that cannot be told apart from the constant in $B\ln(T_{0}/T)$, and it raises $Q$ without changing $B$. Such a channel is not excluded by $Q$ alone; it is tested by the shape of the optical rate at $\hbar\omega\lesssim5\kB T$ and by the Lorenz ratio (Table~\ref{tab:tests}).""")
rep(r"""or static scatterers, which would show in $C/T$.""", r"""or a quasi-elastic channel that carries no logarithmic entropy (Sec.~\ref{sec:Q}).""")
rep(r"""Both exclude a conformal bath of the class of Sec.~\ref{sec:model} in LSCO at $p=0.24$.""",
r"""Both exclude a conformal bath of the class of Sec.~\ref{sec:model} in LSCO at $p=0.24$, unless a quasi-elastic channel without logarithmic entropy (Sec.~\ref{sec:Q}) supplies $41$-$48\%$ of the zero-frequency optical rate and a fifth to a half of the resistivity slope. Such a channel adds a constant to $\hbar/\tau(\omega)$ and changes neither the high-frequency slope nor the optical mass, so the agreement of the two values of $\lambda$ in Sec.~\ref{sec:local} does not rule it out. It would be seen as an excess rate that stays constant down to $\hbar\omega\to0$, whereas the excess of a slow bath falls off above a few $\kB T$, and as an inelastic Lorenz ratio pushed toward $L_{0}$. In that case $\beta$ below describes the whole local spectrum, not only its critical part.""")
rep(r"""Inelastic Lorenz ratio & $L/L_{0}$ & $0.713$ & $0.76$-$0.80$ & shape dependent \\""",
r"""Inelastic Lorenz ratio & $L/L_{0}$ & $0.713$ & $0.76$-$0.80$ & shape dependent \\
Optical rate at $\hbar\omega\lesssim5\kB T$, same crystal & Excess over the conformal rate & constant if a quasi-elastic channel is present & falls off above a few $\kB T$ & falls off above a few $\kB T$ \\""")

# --- Objection 3: b = 3/2 needs factorization; band-free C_b = alpha/lambda
rep(r"""The tests show that LSCO at $p=0.24$ has, within $15$-$30\%$, the three properties on which the cancellation rests.""",
r"""The tests show that LSCO at $p=0.24$ has, within $15$-$30\%$, the three properties on which the cancellation rests.

These properties make the coupling cancel, but the ceiling $4.91$ also needs $b=\frac32$, the bath's share of the logarithm. That value holds when the bath correlators factorize, as they do at large $N$, and none of the tests above checks it. A conformal bath with $b$ between $1$ and $\frac32$ would raise the ceiling to between $4.91$ and $7.37$. A comparison that does not need $b$ follows from Eqs.~(\ref{eq:Q}) and (\ref{eq:eta}): $Q/\eta=\alpha/\lambda=C_{b}$, in which $B$ and $\gamma_{b}$ cancel. With the measured $\alpha=5$-$5.7$, it gives $C_{b}=12.6$-$14.3$ for $\lambda=0.40$ and $10.9$-$12.4$ for $\lambda=0.46$, above $7.37$ for any $b$ and above $7.37$-$7.44$ at the residual resistivity of this crystal. This is the content of route~1 with the dc rate in place of the optical one, and it is open only to the quasi-elastic channel of Sec.~\ref{sec:Qdata}.""")

# --- Objection 2: multiband bias in the Kondo lattices
rep(r"""five of them at $0.2$-$0.4$ while their $B$ varies sevenfold;""", r"""most of them at $0.2$-$0.9$ while their $B$ varies sevenfold;""")
rep(r"""The gap of one to two decades between the cuprates and the Kondo lattices survives every choice of band. The finer split""",
r"""For the cuprates, the band choices of Sec.~\ref{sec:data} move $Q$ by a factor $1.5$-$2$. The finer split""")
rep(r"""Each heavy-fermion bar spans a factor of about $5$, because the carrier density enters as $n^{4/3}$, so the clustering near $0.3$ is suggestive only.""",
r"""For the Kondo lattices the band is the larger uncertainty. A single parabolic band with the total carrier density is a lower bound on $\omega_{p}^{2}\gamma_{b}$: with several pockets of different mass, the product is larger, by a factor $8.8$ for two pockets of equal density and masses $1$ and $20$ in three dimensions. We take as the band of a Kondo lattice that of its sister compound without $f$ electrons, since the $f$ electrons belong to the bath. For CeCoIn$_{5}$ the optical sum rule gives $\hbar\omega_{p}\approx3.7$~eV~\cite{Lee2023}, with no assumption about masses, and the masses of LaCoIn$_{5}$ are at most $1.2\,m_{e}$~\cite{Hall2009}; for $\gamma_{b}=3.3$-$10$~mJ\,K$^{-2}$\,mol$^{-1}$ this gives $Q=0.18$ ($0.10$-$0.40$), and $Q=4.91$ would need $\gamma_{b}\approx140$. For YbRh$_{2}$Si$_{2}$, the measured $\gamma=6.5$~mJ\,K$^{-2}$\,mol$^{-1}$ of LuRh$_{2}$Si$_{2}$~\cite{Friedemann2013}, with all carriers given the free-electron mass, gives $Q\approx1.7$ ($0.85$-$3.4$ for $n=5$-$20$~nm$^{-3}$); this is an upper estimate, since heavier carriers carry less Drude weight, and the single parabolic band, $0.43$ ($0.17$-$1.09$), is a lower bound. The other Kondo lattices use a single parabolic band, so their values are lower bounds and could be several times larger. Even so, all of them except CeCu$_{5.9}$Au$_{0.1}$ stay well below the conformal value.""")
rep(r"""With $Q=0.43$ this gives $\eta\approx0.05$ ($0.014$-$0.17$)""", r"""With $Q=0.85$ ($0.17$-$3.4$) this gives $\eta\approx0.1$ ($0.014$-$0.54$)""")
rep(r"""The low $Q$ of YbRh$_{2}$Si$_{2}$ is therefore not a fast bath: about $95\%$ of its logarithmic entropy sits in degrees of freedom that do not relax the current, in a Kondo lattice naturally the local $f$ moments.""",
r"""The low $Q$ of YbRh$_{2}$Si$_{2}$ is therefore not a fast bath: most of its logarithmic entropy sits in degrees of freedom that do not relax the current, in a Kondo lattice naturally the local $f$ moments.""")
rep(r"""Kondo lattices lie one to two decades below the cuprates""", r"""Kondo lattices lie about a decade or more below the cuprates""")
rep(r"""Horizontal bars: the error on""", r"""YbRh$_{2}$Si$_{2}$ and CeCoIn$_{5}$ use the band of the sister compound without $f$ electrons; the other Kondo lattices use a single parabolic band, a lower bound on $Q$. Horizontal bars: the error on""")

for o, n in E: s = s.replace(o, n, 1)
new = r"""
@article{Lee2023,
  author  = {Lee, M. and Seo, Y.-S. and Roh, S. and Lee, S. and Kim, J. and Kim, J. and Park, T. and Shim, J. H. and Hwang, J.},
  title   = {Temperature-dependent $f$-electron evolution in {CeCoIn$_5$} via a comparative infrared study with {LaCoIn$_5$}},
  journal = {Results Phys.}, volume = {47}, pages = {106376}, year = {2023},
  eprint  = {2308.06881}, archivePrefix = {arXiv}
}
@article{Hall2009,
  author  = {Hall, D. and Balicas, L. and Fisk, Z. and Goodrich, R. G. and Alver, U. and Sarrao, J. L.},
  title   = {High-field de {H}aas-van {A}lphen studies of the {F}ermi surfaces of {LaMIn$_5$} ({M}={Co}, {Rh}, {Ir})},
  journal = {Phys. Rev. B}, volume = {79}, pages = {033106}, year = {2009},
  doi     = {10.1103/PhysRevB.79.033106}, eprint = {0807.2590}, archivePrefix = {arXiv}
}
@article{Friedemann2013,
  author  = {Friedemann, S. and Goh, S. K. and Rourke, P. M. C. and Reiss, P. and Sutherland, M. L. and Grosche, F. M. and Zwicknagl, G. and Fisk, Z.},
  title   = {Electronic structure of {LuRh$_2$Si$_2$}: `small' {F}ermi surface reference to {YbRh$_2$Si$_2$}},
  journal = {New J. Phys.}, volume = {15}, pages = {093014}, year = {2013},
  doi     = {10.1088/1367-2630/15/9/093014}, eprint = {1305.4555}, archivePrefix = {arXiv}
}
"""
for k in ['Lee2023','Hall2009','Friedemann2013']:
    if '{'+k+',' in b: sys.exit('ABORT key '+k)
b = b.rstrip('\n') + '\n' + new
open(tex, 'w', encoding='utf-8').write(s); open(bib, 'w', encoding='utf-8').write(b)
print('edits', len(E), 'out md5', hashlib.md5(s.encode()).hexdigest())

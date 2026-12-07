"""v14 (c) -> (d): Route 1 on lambda from the optical mass with the inelastic rate (N3 band calculation),
Route 2 from the resistivity slope, systematics redone, beta range 2.5-4. Usage: python make_v14d.py tex"""
import sys, hashlib
tex = sys.argv[1]; s = open(tex, encoding='utf-8').read()
print('in md5', hashlib.md5(s.encode()).hexdigest()); E = []
def rep(o, n):
    c = s.count(o)
    if c != 1: sys.exit('ABORT %d: %s' % (c, o[:90]))
    E.append((o, n))

# --- Sec. II definition of R_opt: lambda also from the optical mass
rep(r"""is independent of $K$ and $\lambda$, since rescaling either multiplies both quantities by the same factor.""",
r"""is independent of $K$ and $\lambda$, since rescaling either multiplies both quantities by the same factor. The slope $\frac{\pi}{2}\lambda$ can also be obtained from the low-frequency optical mass, which in the same units grows as $\lambda\ln(1/T)$; on a real band this is less sensitive to the band and the cutoff than the high-frequency slope (Sec.~\ref{sec:Qdata}).""")

# --- abstract (live sentence + commented sentence)
rep(r"""In cuprates, optics and photoemission give $\beta\approx3$-$4$ for the ratio of the thermal and energy slopes of the electron decay rate. In this class, if no other channel adds a $T$-linear rate, this means a bath that relaxes at $0.3$-$0.6\,\kB T/\hbar$, two to four times more slowly than a conformal bath.""",
r"""In cuprates, optics and photoemission give $\beta\approx2.5$-$4$ for the ratio of the thermal and energy slopes of the electron decay rate. In this class, if no other channel adds a $T$-linear rate, this means a bath that relaxes at $0.3$-$0.8\,\kB T/\hbar$, up to four times more slowly than a conformal bath.""")
rep(r"""and $Q=8.8$-$10.1$, at least $6.1$ for every tight-binding band,""", r"""and $Q=9.8$-$10.1$, at least $6.8$ for every tight-binding band,""")

# --- introduction
rep(r"""and $Q=8.8$-$10.1$, which stays above $6.1$ for every tight-binding band. The optical rate and nodal photoemission give $\beta\approx3$-$4$, which in this class means a bath that relaxes at $0.3$-$0.6\,\kB T/\hbar$, two to four times more slowly than a conformal bath.""",
r"""and $Q=9.8$-$10.1$, which stays above $6.8$ for every tight-binding band. The optical rate gives $\beta\approx2.5$-$2.8$ and nodal photoemission $3$-$4$, which in this class means a bath that relaxes at $0.3$-$0.8\,\kB T/\hbar$, up to four times more slowly than a conformal bath.""")

# --- Route 1
rep(r"""It requires no band, no specific heat and no sample dimensions, and it is independent of the coupling. The measured high-frequency slope of the optical rate, $0.616$-$0.635$, gives $\lambda=0.40$, and the zero-frequency value then gives $R_{\rm opt}=8.0$-$9.1$, which corresponds to $\beta=3.6$-$4.1$ (Fig.~\ref{fig:data}b). The optical mass enhancement reported in Ref.~\cite{Michon2023} gives instead $\lambda=0.46$, $R_{\rm opt}=6.9$-$7.9$ and $\beta=3.1$-$3.5$. Including the scatter of the zero-frequency value, the two estimates span $R_{\rm opt}=6.2$-$9.6$ and $\beta=2.7$-$4.2$. A conformal bath gives $R_{\rm opt}=4.69$, and at most $4.70$ at the residual resistivity of this crystal at $100$-$300$~K ($\rho_{0}/\rho=0.07$-$0.18$); even the dirty limit gives only $\pi^{2}/2=4.93$. The measured zero-frequency rate, however, is the total rate and includes the elastic part, so the conformal value to compare it with is $4.69/(1-\rho_{0}/\rho)=5.0$-$5.7$. The measured range lies above this, but by only about $10\%$ at its low end. Michon et al.\ already noted that the zero-frequency rate exceeds the conformal value~\cite{Michon2023}. The main uncertainty of this route is the background dielectric constant, which enters the high-frequency slope.""",
r"""It requires no band, no specific heat and no sample dimensions, and it is independent of the coupling. We take $\lambda=0.46$ from the logarithmic optical mass~\cite{Michon2023}. The measured zero-frequency rate is the total rate; with the elastic part removed using the residual resistivity of the same crystal ($\rho_{0}/\rho=0.07$-$0.18$ at $100$-$300$~K), it gives $\alpha=4.1$-$4.7$. Then $R_{\rm opt}=5.7$-$6.4$, which corresponds to $\beta=2.5$-$2.8$. A conformal bath gives $R_{\rm opt}=4.69$, and at most $4.70$ at this residual resistivity; even the dirty limit gives only $\pi^{2}/2=4.93$. The measured value lies $21$-$37\%$ above it. For a conformal bath on the tight-binding band of this crystal, with the spectrum cut off anywhere between $0.4$ and $4$~eV, the same ratio is $4.6$-$4.8$, so the band does not account for the difference (Appendix~\ref{app:datadetails}). The high-frequency slope of the optical rate, $0.616$-$0.635$ at $\hbar\omega/\kB T=20$-$80$, would give $\lambda=0.40$ and, with the total rate, $R_{\rm opt}=8.0$-$9.1$ (Fig.~\ref{fig:data}b). This window, however, reaches $0.3$-$2$~eV, where the band and the cutoff lower the slope. For the conformal bath on this band the fitted slope lies $8$-$17\%$ below $\pi\lambda/2$ already at $50$~K, and further below at higher temperatures. Corrected at $50$~K, the slope gives $\lambda=0.43$-$0.48$, consistent with the optical mass, and $R_{\rm opt}=5.4$-$6.9$. Michon et al.\ already noted that the zero-frequency rate exceeds the conformal value~\cite{Michon2023}. The main uncertainties of this route are the elastic part and the background dielectric constant, which enters both the optical mass and the slope.""")

# --- Route 2
rep(r"""For the transport rate, the optical conductivity gives $\alpha=5$ in the zero-frequency limit, independent of the sample dimensions, while the resistivity slope gives $\alpha=5.7$ with the conversion of Ref.~\cite{Michon2023}; the $14\%$ difference is within the usual uncertainty of the sample geometry.""",
r"""For the transport rate we use the resistivity slope, $\alpha=5.7$ with the conversion of Ref.~\cite{Michon2023}, so that this route does not use the optics. The inelastic optical rate of route~1, $\alpha=4.1$-$4.7$, is independent of the sample dimensions and lies $16$-$28\%$ lower; the difference measures the combined uncertainty of the sample geometry and of the optical spectral weight. With the optical value, $Q=7.3$-$8.2$.""")
rep(r"""Q=\frac{\alpha\gamma_{b}}{B}=8.8\text{-}10.1\quad(7.8\text{-}11.7\text{ including the error on }B),""",
r"""Q=\frac{\alpha\gamma_{b}}{B}=10.1\quad(8.9\text{-}11.7\text{ including the error on }B),""")
rep(r"""A parabolic band, which has no van Hove point and underestimates $\gamma_{b}$, gives $Q=6.1$-$7.0$. Combining all the least favorable choices for a tight-binding band gives $Q=6.1$, still above the ceiling; with the parabolic band the same combination reaches $4.9$, at the ceiling. The conclusion would fail only if $B$ on the transport crystal exceeded $3.4$-$4.0$~mJ\,K$^{-2}$\,mol$^{-1}$, compared with the measured $2.2\pm0.3$, or if a static scatterer without logarithmic entropy produced a fifth to a half of the resistivity slope.""",
r"""A parabolic band, which has no van Hove point and underestimates $\gamma_{b}$, gives $Q=6.8$-$7.0$. Combining all the least favorable choices for a tight-binding band gives $Q=6.8$, still above the ceiling; with the parabolic band the same combination gives $5.4$, also above it. The conclusion would fail only if $B$ on the transport crystal exceeded $3.8$-$4.5$~mJ\,K$^{-2}$\,mol$^{-1}$, compared with the measured $2.2\pm0.3$, or if a quasi-elastic channel without logarithmic entropy produced a quarter to a half of the resistivity slope.""")

# --- two routes
rep(r"""Route~1 uses the optics alone; route~2 works with the dc resistivity alone and uses the specific heat and the band, which route~1 does not. Both exclude a conformal bath of the class of Sec.~\ref{sec:model} in LSCO at $p=0.24$, unless a quasi-elastic channel without logarithmic entropy (Sec.~\ref{sec:Q}) supplies $41$-$48\%$ of the zero-frequency optical rate and a fifth to a half of the resistivity slope.""",
r"""Route~1 uses the optics and the residual-resistivity ratio of the crystal; route~2 works with the dc resistivity slope and uses the specific heat and the band, which route~1 does not. Both exclude a conformal bath of the class of Sec.~\ref{sec:model} in LSCO at $p=0.24$, unless a quasi-elastic channel without logarithmic entropy (Sec.~\ref{sec:Q}) supplies $17$-$27\%$ of the inelastic zero-frequency optical rate and a quarter to a half of the resistivity slope.""")

# --- how slowly
rep(r"""and finds $\beta=3$-$4$ in Bi-based cuprates~\cite{Reber2019,Smit2021}, close to the optical $\beta=2.7$-$4.2$ of LSCO from route~1.""",
r"""and finds $\beta=3$-$4$ in Bi-based cuprates~\cite{Reber2019,Smit2021}, somewhat above the optical $\beta=2.5$-$2.8$ of LSCO from route~1 ($3.5$ with the resistivity slope in place of the optical rate).""")
rep(r"""$\beta=3$-$4$ means that the spectrum reaches half of its plateau at $\hbar\Omega=0.3$-$0.6\,\kB T$, compared with $1.1\,\kB T$ for the conformal bath. The bath therefore relaxes two to four times more slowly than a conformal bath. It is also slower than the measured relaxation of charge-order fluctuations in YBa$_{2}$Cu$_{3}$O$_{7-\delta}$-family films, $0.65$-$0.9\,\kB T$~\cite{Arpaia2019,Arpaia2023}, and of spin fluctuations in LSCO, $2.9\,\kB T$~\cite{Radaelli2026} (Appendix~\ref{app:outside}).""",
r"""$\beta=2.5$-$4$ means that the spectrum reaches half of its plateau at $\hbar\Omega=0.3$-$0.8\,\kB T$, compared with $1.1\,\kB T$ for the conformal bath. The bath therefore relaxes up to four times more slowly than a conformal bath. This is comparable to or slower than the measured relaxation of charge-order fluctuations in YBa$_{2}$Cu$_{3}$O$_{7-\delta}$-family films, $0.65$-$0.9\,\kB T$~\cite{Arpaia2019,Arpaia2023}, and slower than that of spin fluctuations in LSCO, $2.9\,\kB T$~\cite{Radaelli2026} (Appendix~\ref{app:outside}).""")

# --- Fig. 3 caption
rep(r"""Lines: a local bath with the measured high-frequency slope ($\lambda=0.40$),""",
r"""Lines: a local bath on a flat band with the measured high-frequency slope ($\lambda=0.40$; on the band of LSCO this slope underestimates $\lambda$, Appendix~\ref{app:datadetails}),""")

# --- IV.B local
rep(r"""$R_{\rm opt}\simeq2.3\beta$, and the two agree (Sec.~\ref{sec:Qdata}). With a single $\aF$, the couplings read from the high-frequency optical slope, $\lambda=0.40$, and from the logarithmic optical mass, $\lambda=0.46$~\cite{Michon2023}, agree to $15\%$. The same $\lambda$ then requires $B\ge\gamma_{b}\lambda$ for every bath with $w\le1$ (Sec.~\ref{sec:model}). With $\gamma_{b}=3.89$, $\gamma_{b}\lambda=1.6$-$1.8$, compared with the measured $B=2.2\pm0.3$, which gives $\eta=0.70$-$0.81$.""",
r"""$R_{\rm opt}\simeq2.3\beta$; the optical $\beta=2.5$-$2.8$ lies somewhat below the $3$-$4$ that photoemission finds in other cuprates (Sec.~\ref{sec:Qdata}). With a single $\aF$, the high-frequency optical slope and the logarithmic optical mass give the same $\lambda$: $0.46$ from the mass~\cite{Michon2023}, and $0.43$-$0.48$ from the slope once the band is included ($0.40$ without it). The same $\lambda$ then requires $B\ge\gamma_{b}\lambda$ for every bath with $w\le1$ (Sec.~\ref{sec:model}). With $\gamma_{b}=3.89$, $\gamma_{b}\lambda=1.8$, compared with the measured $B=2.2\pm0.3$, which gives $\eta=0.81$ ($0.72$-$0.94$).""")
rep(r"""it gives $C_{b}=10.3$-$14.3$ for $\lambda=0.40$ and $8.9$-$12.4$ for $\lambda=0.46$,""",
r"""it gives $C_{b}=8.9$-$12.4$ for $\lambda=0.46$,""")

# --- what the data leave open / across materials
rep(r"""The fraction $\eta=0.70$-$0.81$ lies somewhat below""", r"""The fraction $\eta=0.81$ ($0.72$-$0.94$) lies somewhat below""")
rep(r"""$\eta\le1$ with the optical $\lambda=0.40$-$0.46$ and $B=2.2\pm0.3$ allows at most $1.06$-$1.6$ times""",
r"""$\eta\le1$ with the optical $\lambda=0.46$ and $B=2.2\pm0.3$ allows at most $1.06$-$1.40$ times""")
rep(r"""For LSCO at $p=0.24$ it gives $C_{b}=9.7$-$15.1$ and $\eta=0.62$-$0.97$.""",
r"""For LSCO at $p=0.24$ it gives $C_{b}=8.9$-$10.1$ ($12.4$ with the resistivity slope) and $\eta=0.72$-$0.94$.""")
rep(r"""In LSCO they agree to $15\%$ (Sec.~\ref{sec:local}).""", r"""In LSCO they agree once the band is included (Sec.~\ref{sec:local}).""")

# --- appendix: inputs table
rep(r"""Linear fits at $\hbar\omega/\kB T=20$-$80$; crystal O \\""",
r"""Linear fits at $\hbar\omega/\kB T=20$-$80$; check of $\lambda$ only, lowered by the band; crystal O \\
Coupling from the optical mass & $\lambda=2g=0.46$ & Ref.~\cite{Michon2023} & Quoted, $g=0.23$ from $m^{*}(0)/m$ and its $\ln T$ dependence; crystal O \\""")

# --- appendix: optical estimates of beta + new band/cutoff paragraph
rep(r"""\textit{Optical estimates of $\beta$.} From the high-frequency slope, $\lambda=2\times0.625/\pi=0.40$, and the zero-frequency value gives $C_{b}=\alpha/\lambda=12.6$-$14.3$, $r=0.29$-$0.40$ and $\beta=3.6$-$4.1$. Ref.~\cite{Michon2023} quotes a zero-frequency rate of about $5$, which is $1.47$ times the conformal value $C_{b}\lambda=3.40$ at their coupling $g=0.23$, and a measured slope $1.66$ times their model's. This corresponds to $\lambda=2g=0.46$, $C_{b}=10.9$-$12.4$, $r=0.41$-$0.54$ and $\beta=3.1$-$3.5$.""",
r"""\textit{Optical estimates of $\beta$.} Ref.~\cite{Michon2023} quotes a zero-frequency rate of about $5$, which is $1.47$ times the conformal value $C_{b}\lambda=3.40$ at their coupling $g=0.23$, and a measured slope $1.66$ times their model's. Their $g$ is fixed by the optical mass, $\lambda=2g=0.46$. With the elastic part removed ($\rho_{0}/\rho=0.07$-$0.18$ at $100$-$300$~K), the zero-frequency rate gives $\alpha=4.1$-$4.7$, $C_{b}=\alpha/\lambda=8.9$-$10.1$, $r=0.62$-$0.78$ and $\beta=2.5$-$2.8$; the resistivity slope, $\alpha=5.7$, gives $C_{b}=12.4$, $r=0.41$ and $\beta=3.5$. The high-frequency slope gives $\lambda=2\times0.625/\pi=0.40$ for a flat band, and with the total rate $C_{b}=12.6$-$14.3$ and $\beta=3.6$-$4.1$; the next paragraph shows why we do not use it.""")
rep(r"""so the optical $\alpha$ and $\lambda$ quoted here are on the normalization of the band, and the assumption $b=1$ does not enter them.""",
r"""so the optical $\alpha$ and $\lambda$ quoted here are on the normalization of the band, and the assumption $b=1$ does not enter them.

\textit{Band and cutoff in the optical rate.} We computed the extended-Drude rate $\hbar/\tau(\omega)={\rm Re}[D_{0}/\sigma(\omega)]$ and mass $m^{*}/m=-{\rm Im}[D_{0}/\sigma(\omega)]/\omega$, with $D_{0}$ the Drude weight of the band, for the conformal bath with $\lambda=0.40$ on the tight-binding band of Ref.~\cite{Michon2023} ($t=0.3$~eV, $t'=-0.17t$, $n=0.76$). The conductivity is the current bubble with the local self-energy and no vertex correction, and the bath spectrum is cut off at $\Lambda=0.4$, $1$ or $4$~eV. The zero-frequency rate stays within $1\%$ of $C_{b}\lambda\kB T$, and the $\ln T$ dependence of the low-frequency mass between $50$ and $300$~K gives $\lambda=0.39$-$0.41$. The slope fitted at $\hbar\omega/\kB T=20$-$80$, however, is $0.52$-$0.58$ at $50$~K instead of $\pi\lambda/2=0.63$, because the window extends to $0.34$~eV; at $100$-$300$~K, where it extends to $0.7$-$2$~eV, it is $24$-$69\%$ low for $\Lambda\ge1$~eV. For a conformal bath the ratio of the zero-frequency rate to this fitted slope would then be $5.1$-$5.7$ at $50$~K and $6.2$-$15$ at $100$-$300$~K, while its ratio to $\pi\lambda/2$ with $\lambda$ from the mass stays at $4.6$-$4.8$. The measured rate scales with $\hbar\omega/\kB T$ over this window from $50$ to $300$~K with nearly the same slope~\cite{Michon2023}, which a local bath on this band with a fixed cutoff does not reproduce. The high-frequency part of the spectrum is therefore outside this model, and we take $\lambda$ from the mass.""")
rep(r"""\textit{The fraction $\eta$.} $\eta=0.70$ ($0.62$-$0.82$) for $\lambda=0.40$ and $0.81$ ($0.72$-$0.94$) for $\lambda=0.46$.""",
r"""\textit{The fraction $\eta$.} $\eta=0.81$ ($0.72$-$0.94$) for $\lambda=0.46$, and $0.70$ ($0.62$-$0.82$) for the uncorrected slope, $\lambda=0.40$.""")
rep(r"""LSCO at $p=0.24$ gives $Q=6.1$-$7.0$ for the optical and resistivity slopes and $6.8$ for the low-temperature slope;""",
r"""LSCO at $p=0.24$ gives $Q=7.0$ for the resistivity slope and $6.8$ for the low-temperature slope ($5.0$-$5.7$ with the inelastic optical rate);""")

# --- appendix H
rep(r"""is faster than the $0.3$-$0.6\,\kB T$ of Sec.~\ref{sec:Qdata}.""", r"""is at the fast end of the $0.3$-$0.8\,\kB T$ of Sec.~\ref{sec:Qdata} or faster.""")
rep(r"""far below the measured $8.0$-$9.1$.""", r"""far below the measured $5.7$-$6.4$.""")

for o, n in E: s = s.replace(o, n, 1)
open(tex, 'w', encoding='utf-8').write(s); print('edits', len(E), 'out md5', hashlib.md5(s.encode()).hexdigest())

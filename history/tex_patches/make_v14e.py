"""v14 (d) -> (e): five further concerns (charge response, boson-vs-slow-bath tests, overshoot bound, fields, Kondo eta
wording) and the redrawn Fig. 3b (lambda = 0.46 on the LSCO band). Usage: python make_v14e.py tex"""
import sys, hashlib
tex = sys.argv[1]; s = open(tex, encoding='utf-8').read()
print('in md5', hashlib.md5(s.encode()).hexdigest()); E = []
def rep(o, n):
    c = s.count(o)
    if c != 1: sys.exit('ABORT %d: %s' % (c, o[:90]))
    E.append((o, n))

# ---------------- 1. charge response
rep(r"""(b)~Low-frequency weight of the local charge response, $T\chi''_{\rm loc}(\Omega)/\Omega$, normalized to the plateau, for the same spectra.}""",
r"""(b)~Low-frequency weight of the local spectrum of the bath, $T\chi''_{\rm loc}(\Omega)/\Omega$, normalized to the plateau, for the same spectra. This is the correlator of the bath operators, not the electron density response (Sec.~\ref{sec:discussion}).}""")
rep(r"""Two signatures beyond $Q$ also distinguish the conformal bath from the boson. The boson appears in the local charge response as a quasi-elastic continuum that is broad in momentum: $\chi''_{\rm loc}$ reaches half its plateau at $\hbar\omega\approx r\kB T\approx0.45\,\kB T$, and at low frequency $\chi''_{\rm loc}/\omega$ is $4/\pi r\approx2.8$ times the conformal value and falls to half at $\hbar\omega\approx2.33\,r\kB T\approx1.05\,\kB T$ (Fig.~\ref{fig:spectra}b), within reach of electronic Raman, resonant inelastic x-ray and electron energy-loss spectroscopies~\cite{Mitrano2018,Husain2019}.""",
r"""Two signatures beyond $Q$ also distinguish the conformal bath from the boson. The first is the local spectrum of the bath itself. For the boson it is a quasi-elastic continuum that is broad in momentum: $\chi''_{\rm loc}$ reaches half its plateau at $\hbar\omega\approx r\kB T\approx0.45\,\kB T$, and at low frequency $\chi''_{\rm loc}/\omega$ is $4/\pi r\approx2.8$ times the conformal value and falls to half at $\hbar\omega\approx2.33\,r\kB T\approx1.05\,\kB T$ (Fig.~\ref{fig:spectra}b). This is the correlator of the bath operators, not the electron density response $\chi_{\rho\rho}$ that electronic Raman, resonant inelastic x-ray and electron energy-loss spectroscopies measure~\cite{Mitrano2018,Husain2019}. A neutral boson couples to the electron density only through the diagonal couplings, which average to zero, so it enters $\chi_{\rho\rho}$ at order $1/N$ relative to the electron bubble. These probes see the bath at leading order only if the bath carries charge itself, as the island fermions of model~(A) would if they are electrons, or through a uniform part of the coupling, which also lowers $Q$ (Sec.~\ref{sec:moves}). Within the class, a strong signature in the charge response and a high $Q$ therefore pull in opposite directions. We have not computed $\chi_{\rho\rho}$ at the order at which a neutral boson enters it.""")
rep(r"""Local charge response (Raman, RIXS, EELS) & Half-plateau frequency &""",
r"""Local bath spectrum (Raman, RIXS, EELS, only if the bath carries charge) & Half-plateau frequency &""")

# ---------------- 2. boson vs slow independent bath
rep(r"""\textit{Telling the boson from a slow independent bath.} $Q$, $\beta$ and $\eta$ do not separate the two, but two other quantities do. The boson makes the resistivity slope rise slowly on cooling, so that $\rho-\rho_{0}\propto T^{n}$ with $n\approx0.93$-$0.99$ rather than $n=1$, and it changes how the high-energy photoemission rate approaches its linear asymptote (Appendix~\ref{app:separate} and Table~\ref{tab:tests}).""",
r"""\textit{Telling the boson from a slow independent bath.} $Q$, $\beta$ and $\eta$ do not separate the two. Two other quantities separate a spectrum with the tail of an overdamped mode, $1-w\propto1/x$, from spectra whose tail converges. The boson makes the resistivity slope rise slowly on cooling, so that $\rho-\rho_{0}\propto T^{n}$ with $n\approx0.93$-$0.99$ rather than $n=1$, and it changes how the high-energy photoemission rate approaches its linear asymptote (Appendix~\ref{app:separate} and Table~\ref{tab:tests}). Neither test shows that the electrons do the damping: a boson damped mainly by a reservoir behaves the same way. A slightly singular spectrum, $\aF\propto\Omega^{s}w(\Omega/T)$ with $s\approx-0.01$ to $-0.07$, also gives $n=0.93$-$0.99$.""")
rep(r"""Measurement & Quantity & Conformal & Yukawa-SYK boson & Slow independent bath \\ \hline""",
r"""Measurement & Quantity & Conformal & Yukawa-SYK boson & Slow independent bath\footnotemark[2] \\ \hline""")
rep(r"""\footnotetext[1]{Zero-mean random coupling at large $M$, $\gamma\kB T/E_{L}\le10^{-2}$; a uniform coupling or a reservoir lowers $\eta$ and $Q$ at nearly fixed $\beta$.}""",
r"""\footnotetext[1]{Zero-mean random coupling at large $M$, $\gamma\kB T/E_{L}\le10^{-2}$; a uniform coupling or a reservoir lowers $\eta$ and $Q$ at nearly fixed $\beta$.}
\footnotetext[2]{With a convergent tail, $\int(1-w)\,dx<\infty$. A boson damped mainly by a reservoir keeps the tail $1-w\propto1/x$ and the logarithmic drift of $r$, and gives the boson's $n$ and $c'$. A spectrum $\aF\propto\Omega^{s}w(\Omega/T)$ gives $n=1+s$ (Appendix~\ref{app:separate}).}""")
rep(r"""$\beta^{2}T/2\varepsilon$ and represents neither.

%=====""",
r"""$\beta^{2}T/2\varepsilon$ and represents neither.

These two tests respond to the tail of the spectrum, not to who damps the boson. The reservoir-damped boson of Eq.~(\ref{eq:reservoir}) keeps the arctan form, so $c$ falls with $\ln|\varepsilon|$ as in Eq.~(\ref{eq:offset}), and its $r$ still drifts through the logarithm, so it also gives $n<1$. The tests therefore separate an overdamped mode from spectra with a convergent tail. The exponent $n$ has a second ambiguity. A spectrum $\aF\propto\Omega^{s}w(\Omega/T)$ gives $\rho\propto T^{1+s}$ and $C/T\propto T^{s}$ (Appendix~\ref{app:outside}), so $s\approx-0.01$ to $-0.07$ gives $n=0.93$-$0.99$, as the boson does. On top of a constant band term, such a $C/T$ differs from a logarithm by a curvature, $C/T\simeq{\rm const}+B\ell+\frac{1}{2}|s|B\ell^{2}$ with $\ell=\ln(1/T)$. For Eu-LSCO at $p=0.24$ over $0.55$-$10$~K the fitted curvature gives $s=+0.06\pm0.03$ (block jackknife), and sub-windows give values between $-0.01$ and $+0.15$. The data therefore do not exclude $|s|\approx0.05$. Excluding it at two standard deviations needs the curvature about twice as precisely, for example from a window extended down to about $0.1$~K. Only then does $n<1$ point to the boson rather than to a small power.

%=====""")

# ---------------- 3. overshoot and the beta bound
rep(r"""Since $\eta\le1$, $Q$ also bounds how slow the bath is, $\beta\gtrsim Q/3.6$.""",
r"""For spectra that do not overshoot their plateau, $w\le1$ and hence $\eta\le1$, $Q$ also bounds how slow the bath is, $\beta\gtrsim Q/3.6$. A spectrum that overshoots, such as the example of Sec.~\ref{sec:model} with $\eta=1.24$ or a bath with an underdamped resonance near $\kB T$, relaxes the bound by up to that factor; it would show as a peak in the local bath spectrum near $\kB T$.""")
rep(r"""At $p=0.21$ the tight-binding value $Q=19\pm3$ would require $\beta\gtrsim5$, slower than any bath we solved, unless $B$ at that doping is larger than assumed;""",
r"""At $p=0.21$ the tight-binding value $Q=19\pm3$ would require $\beta\gtrsim5$ for $w\le1$, slower than any bath we solved, and $\beta\approx4.4$ ($3.7$-$5.2$) for a spectrum that overshoots its plateau as much as the example of Sec.~\ref{sec:model}, $\eta=1.24$, unless $B$ at that doping is larger than assumed;""")

# ---------------- 4. magnetic field
rep(r"""by fitting $C_{\rm el}/T=B\ln(T_{0}/T)$ over at least a decade below about $10$~K~\cite{Michon2019,Girod2021}.""",
r"""by fitting $C_{\rm el}/T=B\ln(T_{0}/T)$ over at least a decade below about $10$~K~\cite{Michon2019,Girod2021}. We assume that $B$ does not depend on the field once superconductivity is suppressed; Appendix~\ref{app:datadetails} lists the field of every input and the evidence.""")
rep(r"""Quoted; range from the figure at $100$-$300$~K; total rate, elastic part ($7$-$18\%$) included; crystal O \\""",
r"""Quoted; range from the figure at $100$-$300$~K; total rate, elastic part ($7$-$18\%$) included; crystal O, $0$~T \\""")
rep(r"""Linear fits at $\hbar\omega/\kB T=20$-$80$; check of $\lambda$ only, lowered by the band; crystal O \\""",
r"""Linear fits at $\hbar\omega/\kB T=20$-$80$; check of $\lambda$ only, lowered by the band; crystal O, $0$~T \\""")
rep(r"""Quoted, $g=0.23$ from $m^{*}(0)/m$ and its $\ln T$ dependence; crystal O \\""",
r"""Quoted, $g=0.23$ from $m^{*}(0)/m$ and its $\ln T$ dependence; crystal O, $0$~T \\""")
rep(r"""$B$, LSCO $p=0.24$ & $2.2\pm0.3$~mJ\,K$^{-2}$\,mol$^{-1}$ & Ref.~\cite{Girod2021} & Quoted; a different crystal \\""",
r"""$B$, LSCO $p=0.24$ & $2.2\pm0.3$~mJ\,K$^{-2}$\,mol$^{-1}$ & Ref.~\cite{Girod2021} & Quoted; a different crystal; normal state in fields up to $35$~T ($H_{c2}\approx23$~T) \\""")
rep(r"""Eu-LSCO $p=0.24$: $B$ & $2.63$ & Ref.~\cite{Michon2019}, Fig.~2d & Read from figure and fitted, $0.55$-$10$~K \\""",
r"""Eu-LSCO $p=0.24$: $B$ & $2.63$ & Ref.~\cite{Michon2019}, Fig.~2d & Read from figure and fitted, $0.55$-$10$~K at $8$~T \\""")
rep(r"""\textit{Digitized curves.}""",
r"""\textit{Magnetic field.} The model contains no field, but the inputs are taken in different fields (Table~\ref{tab:inputs}). For LSCO, the optics and the high-temperature resistivity slope are at $0$~T, the low-temperature slope at $16$~T, and $B$ in the normal state in fields up to $35$~T~\cite{Girod2021}. For Nd-LSCO and Eu-LSCO, $B$ is at $18$ and $8$~T~\cite{Michon2019} and the slopes at $33$~T. If the bath carries spin, a field could change $B$ and $A_{1}$ by different amounts. The published data limit this. In Nd-LSCO at $p=0.23$, $C/T$ at $2$~K does not change with field between $9$ and $18$~T, and in Eu-LSCO at $p=0.24$ it reaches $99\%$ of its normal-state value by $8$~T~\cite{Michon2019}. In Bi$_{2}$Sr$_{2}$CuO$_{6+\delta}$ at $18$ and $32$~T the same logarithm is fitted with one $B$ and a slightly larger $T_{0}$ at the higher field~\cite{Girod2021}, so the field shifts the constant rather than $B$. In LSCO the slope at $16$~T and $20$-$40$~K, $0.61~\mu\Omega$\,cm/K, is within $3\%$ of the zero-field slope at $47$~K. None of these measures $B$ at zero field, which superconductivity hides, and a field dependence of $B$ would enter $Q$ in full.

\textit{Digitized curves.}""")

# ---------------- 5. Kondo eta wording
rep(r"""and $0.04$-$1.8$ in Kondo lattices, where most of the logarithmic entropy does not scatter the current.""",
r"""and $0.04$-$1.8$ in Kondo lattices, where most of the logarithmic entropy comes without a proportional coupling to the current.""")
rep(r"""only $2$-$25\%$ of the logarithm in $C/T$ comes from the mass enhancement of the conduction electrons, and most of the critical entropy resides in degrees of freedom that barely scatter them.""",
r"""only $2$-$25\%$ of the logarithm in $C/T$ comes from the mass enhancement of the conduction electrons, and most of the critical entropy is not accompanied by a proportional coupling to the current.""")
rep(r"""The low $Q$ of YbRh$_{2}$Si$_{2}$ is therefore not a fast bath: most of its logarithmic entropy sits in degrees of freedom that do not relax the current, in a Kondo lattice naturally the local $f$ moments. In the cuprates most of the logarithm is in the conducting electrons.""",
r"""The low $Q$ of YbRh$_{2}$Si$_{2}$ is therefore not a fast bath: most of its logarithmic entropy is not accompanied by a proportional coupling to the current. A low $\eta$ means only that $\gamma_{b}\lambda$ is small compared with $B$. In a Kondo lattice the $f$ moments, which are also the main scatterers, can hold most of the entropy while their coupling $\lambda$ is small compared with that entropy, and $\eta$ alone does not tell this apart from entropy in a sector that does not scatter at all. In the cuprates the logarithm is matched by the coupling to the current, $\eta\approx0.8$.""")

# ---------------- Fig. 3b redrawn
rep(r"""would give $\lambda=0.40$ and, with the total rate, $R_{\rm opt}=8.0$-$9.1$ (Fig.~\ref{fig:data}b).""",
r"""would give $\lambda=0.40$ and, with the total rate, $R_{\rm opt}=8.0$-$9.1$.""")
rep(r"""Corrected at $50$~K, the slope gives $\lambda=0.43$-$0.48$, consistent with the optical mass, and $R_{\rm opt}=5.4$-$6.9$.""",
r"""Corrected at $50$~K, the slope gives $\lambda=0.43$-$0.48$, consistent with the optical mass, and $R_{\rm opt}=5.4$-$6.9$. With $\lambda=0.46$ and a cutoff of $1$~eV, a local bath on this band reproduces the measured slope at $50$~K, $0.62$-$0.63$, and the measured zero-frequency rate lies between the conformal bath and the boson at $r=0.6$ (Fig.~\ref{fig:data}b).""")
rep(r"""Lines: a local bath on a flat band with the measured high-frequency slope ($\lambda=0.40$; on the band of LSCO this slope underestimates $\lambda$, Appendix~\ref{app:datadetails}), for the conformal bath (green) and for the Yukawa-SYK boson with $r=0.45$ (blue) and $0.30$ (dashed). The models differ mainly at zero frequency. Black bar: the measured zero-frequency value, $5$ from optics~\cite{Michon2023} to $5.7$ from the resistivity.}""",
r"""Lines: a local bath with $\lambda=0.46$ from the optical mass, on the tight-binding band of LSCO at $50$~K with the spectrum cut off at $1$~eV (Appendix~\ref{app:datadetails}), for the conformal bath (green) and for the Yukawa-SYK boson with $r=0.45$ (blue) and $0.60$ (dashed). All three reproduce the measured high-frequency slope and differ mainly at zero frequency. Black bar: the measured inelastic zero-frequency rate, $4.1$-$4.7$; the grey curves include the elastic part, $7$-$18\%$ of the total.}""")
rep(r"""The high-frequency part of the spectrum is therefore outside this model, and we take $\lambda$ from the mass.""",
r"""The high-frequency part of the spectrum is therefore outside this model, and we take $\lambda$ from the mass. With $\lambda=0.46$ and $\Lambda=1$~eV the fitted slope at $50$~K is $0.627$ for the conformal bath and $0.616$-$0.617$ for the boson at $r=0.45$-$0.6$, matching the measured $0.616$-$0.635$; their zero-frequency rates are $3.41$, $5.46$ and $4.75$ (Fig.~\ref{fig:data}b).""")

for o, n in E: s = s.replace(o, n, 1)
open(tex, 'w', encoding='utf-8').write(s); print('edits', len(E), 'out md5', hashlib.md5(s.encode()).hexdigest())

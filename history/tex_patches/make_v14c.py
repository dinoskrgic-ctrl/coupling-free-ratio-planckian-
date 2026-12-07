"""v14 (b) -> (c): objections N1 (elastic part in optical rate), N2 (normalization), N4 (boson floor). Usage: python make_v14c.py tex"""
import sys, hashlib
tex = sys.argv[1]; s = open(tex, encoding='utf-8').read()
print('in md5', hashlib.md5(s.encode()).hexdigest()); E = []
def rep(o, n):
    c = s.count(o)
    if c != 1: sys.exit('ABORT %d: %s' % (c, o[:90]))
    E.append((o, n))
# N1
rep(r"""A conformal bath gives $R_{\rm opt}=4.69$, and at most $4.70$ at the residual resistivity of this crystal at $100$-$300$~K ($\rho_{0}/\rho=0.07$-$0.18$); even the dirty limit gives only $\pi^{2}/2=4.93$.""",
r"""A conformal bath gives $R_{\rm opt}=4.69$, and at most $4.70$ at the residual resistivity of this crystal at $100$-$300$~K ($\rho_{0}/\rho=0.07$-$0.18$); even the dirty limit gives only $\pi^{2}/2=4.93$. The measured zero-frequency rate, however, is the total rate and includes the elastic part, so the conformal value to compare it with is $4.69/(1-\rho_{0}/\rho)=5.0$-$5.7$. The measured range lies above this, but by only about $10\%$ at its low end.""")
rep(r"""With the measured $\alpha=5$-$5.7$, it gives $C_{b}=12.6$-$14.3$ for $\lambda=0.40$ and $10.9$-$12.4$ for $\lambda=0.46$,""",
r"""With the inelastic rate, $\alpha=4.1$-$5.7$ (the optical value with its elastic part removed, and the resistivity slope), it gives $C_{b}=10.3$-$14.3$ for $\lambda=0.40$ and $8.9$-$12.4$ for $\lambda=0.46$,""")
rep(r"""Quoted; range from the figure at $100$-$300$~K; crystal O \\""", r"""Quoted; range from the figure at $100$-$300$~K; total rate, elastic part ($7$-$18\%$) included; crystal O \\""")
# N2
rep(r"""We use the band of Ref.~\cite{Michon2023} but not their normalization of the spectral weight, which assumes equal logarithms in the optical mass and in $C/T$, that is, $b=1$.""",
r"""We use the band of Ref.~\cite{Michon2023} but not their normalization of the spectral weight, which assumes equal logarithms in the optical mass and in $C/T$, that is, $b=1$. The two coincide numerically: their normalization gives $(m/m_{e})K=583$~meV and their tight-binding band $582$~meV~\cite{Michon2023}, so the optical $\alpha$ and $\lambda$ quoted here are on the normalization of the band, and the assumption $b=1$ does not enter them.""")
# N4
rep(r"""They are consistent with the Yukawa-SYK boson but do not distinguish it from other slow baths.""",
r"""They are consistent with the Yukawa-SYK boson only at the lower end of its pure form, $Q\ge9.2$, or with a uniform coupling or a reservoir added, and do not distinguish it from other slow baths.""")
rep(r"""The data exclude a conformal bath and are consistent with the Yukawa-SYK boson, but they do not single it out:""",
r"""The data exclude a conformal bath. The Yukawa-SYK boson with a purely random coupling gives $Q\ge9.2$ (Table~\ref{tab:floor}); LSCO on its tight-binding band reaches this, but Eu-LSCO and the parabolic-band values lie below it and need a uniform coupling or a reservoir, which lower $\eta$. The data therefore do not single the boson out:""")
for o, n in E: s = s.replace(o, n, 1)
open(tex, 'w', encoding='utf-8').write(s); print('edits', len(E), 'out md5', hashlib.md5(s.encode()).hexdigest())

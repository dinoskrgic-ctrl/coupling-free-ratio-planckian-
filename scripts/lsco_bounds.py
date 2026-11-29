"""LSCO p = 0.24: the derived bounds of Sec. IV.A and App. F that combine several inputs
(parabolic-band Q, the least favorable tight-binding combination, the B threshold, the static-scatterer fraction).
Every input is either published (with the source below) or printed by another script of this package (named below).
usage: python3 -I lsco_bounds.py"""
import numpy as np

# published inputs
gb = 3.89                      # gamma_b of the Michon 2023 tight-binding band, mJ/K^2/mol
a_opt, a_dc = 5.0, 5.7         # alpha from optics and from the resistivity slope, Michon 2023
a_lowT = 5.52                  # same crystal, 16 T, 20-40 K (lsco_numbers.txt)
B, dB = 2.2, 0.3               # Girod 2021, LSCO p = 0.24
# computed elsewhere in this package
f_min = 0.87                   # smallest band factor, t'/t = -0.12 (v6_numbers.txt, band_dos.txt)
neff = 1.095                   # n_eff of the Michon band at p = 0.24 (q_doping.txt)
B_band = (-0.170, -0.259)      # band log slope at x = 0.24, 1-10 K and 2-10 K (vanhove_band.txt)
B_EuLSCO = 2.631               # Eu-LSCO log fit, 0.55-10 K (fit_michon2019_B.txt). RECONSTRUCTED: the v6 audit hardcoded the
                               # Nd-LSCO parabolic range 4.15-4.5 in plot_ruler.py; B = 2.63 (Eu-LSCO, same doping) reproduces the 4.5
Qconf = 4*np.pi**3/(21*1.2020569031595942)
C0 = np.pi*1.602176634e-19**2*1.380649e-23*6.02214076e23/(3*1.054571817e-34)/1e-3  # Ohm/K, mJ/K^2/mol
pr = print

Q = lambda a, BB=B, f=1.0: a*gb*f/BB
par = (1 - 0.24)/neff          # parabolic / tight-binding ratio at p = 0.24
pr(f"Q (tight binding, B = 2.2): optics {Q(a_opt):.2f}, resistivity {Q(a_dc):.2f}")
pr(f"parabolic band, n = 1 - p: Q/Q_TB = {par:.3f}; optics {Q(a_opt)*par:.2f}, resistivity {Q(a_dc)*par:.2f}, low-T slope {Q(a_lowT)*par:.2f}")
pr(f"Nd-LSCO parabolic, A1sq = 7.4 Ohm/K, n = 0.76: B = 2.87 -> {C0*0.76*7.4/2.87:.2f}, B = {B_EuLSCO} -> {C0*0.76*7.4/B_EuLSCO:.2f}")
pr(f"band term subtracted: B -> {B-B_band[0]:.2f}-{B-B_band[1]:.2f}; Q lowered by {1-B/(B-B_band[0]):.1%}-{1-B/(B-B_band[1]):.1%}")
Bw = B + dB - B_band[1]
pr(f"least favorable tight binding (alpha = {a_opt}, B = {B+dB} + band term = {Bw:.2f}, band factor {f_min}): Q = {Q(a_opt, Bw, f_min):.2f}")
pr(f"same with the parabolic band: Q = {Q(a_opt, Bw, par):.2f}   (conformal {Qconf:.3f})")
pr(f"B on the transport crystal that would bring Q to {Qconf:.3f}: {a_opt*gb*f_min/Qconf:.2f} (band factor {f_min}) to {a_opt*gb/Qconf:.2f} (Michon band)")
lo, hi = Q(a_opt, Bw, f_min), Q(a_dc)
pr(f"fraction of the slope a static scatterer must supply to bring Q to {Qconf:.3f}: {1-Qconf/lo:.2f} (from Q = {lo:.2f}) to {1-Qconf/hi:.2f} (from Q = {hi:.2f})")

# Q with a uniform + random Yukawa coupling, on the correlated-paper lattice (2026-11-24)

Saddles: runs of the correlated-paper lattice code, 64x64, n = 0.80, G^2 = g^2 + g'^2 = 12, (pi,pi) boson, thermal-mass lock M^2 = 0.45 gamma_Q T,
xi_L = 0 (random part local). ell = g'^2/G^2: 0 (all uniform, n80/G12_l0_x0), 0.25 and 0.75 (grid/..._x0), 0.5 (n80/G12_l0.5_x0), 1 (qcp/l1x0/d0).
T = 0.005-0.028 t; the end temperatures are not used for B (derivative edges). Nothing was re-solved; only post-processing with the unchanged tb.py.

Per saddle (q_point.py, q_pk.py, q_frozen.py):
- a = Gamma_tr/T, linearised Boltzmann (uniform part momentum-resolved with in-scattering, random part local).
- B_PK = log coefficient of C/T from the electrons' mass enhancement at fixed boson spectrum (smooth cubic fit over T e^{+-0.6}), units of gamma_b = (2 pi^2/3) N0.
- B_bos = log coefficient from the boson determinant (phase formula, 64x64 modes) with the damping frozen and M^2 = r0 gamma_Q T, units of gamma_b.
- Q_once = a/B_PK (log counted once). Q_low = a/(B_PK + B_bos) (if the boson entropy adds on top).

| ell (random share) | T/t | a | B_PK | B_bos | b = B_bos/B_PK | Q_once | Q_low |
|---|---|---|---|---|---|---|---|
| 1 (all random) | 0.007 / 0.01 / 0.014 / 0.02 | 7.52-7.74 | 0.65-0.67 | 0.74-0.62 | 1.13-0.93 | 11.5-11.6 | (not meaningful: same heat) |
| 0.75 | same | 6.89-7.84 | 0.78-0.73 | 0.76-0.57 | 0.98-0.78 | 8.9 / 9.6 / 10.2 / 10.8 | 4.5-6.0 |
| 0.5 | same | 6.30-7.66 | 0.95-0.82 | 0.79-0.54 | 0.83-0.66 | 6.7 / 7.6 / 8.4 / 9.3 | 3.6-5.6 |
| 0.25 | same | 5.72-7.38 | 1.15-0.97 | 0.82-0.51 | 0.71-0.53 | 5.0 / 5.8 / 6.7 / 7.6 | 2.9-5.0 |
| 0 (all uniform) | same | 4.91-6.87 | 1.42-1.22 | 0.84-0.48 | 0.59-0.39 | 3.5 / 4.2 / 4.9 / 5.6 | 2.2-4.0 |

Per channel at T = 0.01 t: the random part gives a_leak/B_leak = 11.5-14 for every ell; the uniform part gives a_glue/B_glue = 3.6-4.2.
The uniform (pi,pi) coupling relaxes current only at hot spots (short-circuited by the cold parts of the Fermi surface) but its hot-spot mass
enhancement enters the log in full, so its own ratio is ~4. Q of the mix lies between the two, weighted by each channel's share of the log.

Checks: all-random case: a nearly T-independent (T-linear rate), B_PK constant, boson log equals the mass-enhancement log to +-13% (b = 0.93-1.13),
as in the paper's App. C. Q_once = 11.5 sits in the paper's 9-13 range. Boson entropy at the saddle T equals the interpolated one to 5 digits.

Caveats:
1. C/T is not yet logarithmic in this window: B_bos falls with T (C/T convex in ln T); these are local ratios, not asymptotic constants.
2. Along the saddle path the fitted damping gamma_q drifts by ~30% over the window; including that drift raises B_bos by up to 60% at the lowest T
   (q_entropy.py, q_uniform.json). The frozen-damping version is used because it reproduces b ~ 1 in the all-random case.
3. For ell < 1 the boson log and the electron log stop matching (b down to 0.4-0.6). The total log is then not settled: Q_once assumes it is counted once,
   Q_low that the two add. The true Q for strong uniform coupling lies in or near [Q_low, Q_once].
4. This is the correlated paper's (pi,pi) boson, not the q ~ 0 boson of Patel-Guo-Esterlis-Sachdev 2023, for which the uniform part relaxes almost no current.
5. Transport is Boltzmann on the continued two-frequency fit of the boson; beta (bath shape) not computed here.

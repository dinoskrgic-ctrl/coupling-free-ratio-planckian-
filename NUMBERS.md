# Where every number of paper v15 comes from

All outputs are in `outputs/<name>.txt`, written by `bash run_all.sh`. Scripts are in `scripts/` unless a folder is named.
`outputs/check_numbers.txt` lists every decimal and every integer above 12 in `paper/entropy_v15.tex`, with the output files that print it to the paper's precision.
That check matches by value, so a number can match by coincidence. This file gives the intended source for each result.
Current count (v15): 463 distinct numbers, 442 reproduced by the outputs, 21 published inputs or derived values (listed in `check_numbers.py`), 0 unexplained.

Section numbers below follow v15: I intro, II model, III two solvable baths, IV Q across strange metals, V LSCO, VI scope and assumptions, VII discussion.
The v12 version of this file is in `archive/v12/NUMBERS_v12.md`; the tables below keep its rows and add or replace the rows that changed in v13-v15.

## Added or changed in v13-v15
| Result | Source |
|---|---|
| Elastic ceiling with rho0/rho: C_b,eff 7.371-7.694, ceiling 4.914-5.129, at most pi^3/6 = 5.17 | `v13_conformal_ceiling.txt` (`scripts/v13_checks/conformal_ceiling.py`) |
| Nd-LSCO on the ADMR band (Sec. V.D): 9.0 +- 1.0, ADMR 4.5 +- 1.5 | `v13_ndlsco_admr_band.txt`, `data/kw_points_v14.json` |
| Route 1 (Sec. V.A): lambda = 0.46 from the optical mass; inelastic alpha 4.1-4.7; R_opt 5.7-6.4, 21-37% above 4.69 (4.6-4.8 on the TB band); beta 2.5-2.8 | `v14_n3_band.txt`, `v14_n3_mass.txt` (`calcs_v14/n3_band_optics.py`, `n3_mass.py`) |
| Route 2 (Sec. V.A): Q = 10.1 (8.9-11.7), 9.8 in 16 T; optical alpha Q 7.3-8.2; parabolic 6.8-7.0; least favorable TB 6.8, parabolic 5.4; B threshold 3.8-4.5; quasi-elastic share 0.27-0.51 of the slope; optical/dc 0.72-0.84 | `v14_route2.txt` |
| Fig. data (b): model slopes 0.62-0.63 with lambda = 0.46 on the TB band | `figures/fig3b_model_numbers.json` (`scripts/v14_v15/fig3_data_v14.py`), `calcs_v14/fig3b_model_numbers.json` |
| Q across materials (Sec. IV, Fig. kw): every plotted point and range | `data/kw_points_v14.json` (`scripts/v14_v15/fig_kw_v14.py`; inputs in the script, sources in App. data details) |
| Map figure (beta, eta), YbRh2Si2 point | `scripts/v14_v15/fig_map_v14.py`, `bath.py` |
| Fig. 1 (phase diagram sketch + lattice): illustrative, no numbers | `scripts/v14_v15/make_fig1_v15.py` |
| beta 2.5-4 -> bath relaxes at 0.3-0.8 kBT/hbar, up to 4x slower than conformal | derived in Sec. V.B from beta through the spectrum shapes of Table I (`v6_numbers.txt`, `fixed_slow_baths.txt`); optical beta from `v14_n3_band.txt`, photoemission beta is a published input |

Rows below that disagree with the table above are superseded by it (the LSCO values were revised in v14d).

## Abstract and Sec. I
| Result | Source |
|---|---|
| Q_conf = 4π³/21ζ(3) = 4.913, C_b = 7.370, b = 3/2 | `v6_numbers.txt` (S4), `v12_numbers_extra.txt` (closed forms) |
| Yukawa-SYK boson Q ≈ 9-12 (9.2-15.5 over all parameters) | `universal_thermal_mass.txt`, `v6_numbers.txt` (S5) |
| Two-band SYK reproduces 4.913 to 0.2% | `syk_two_band.txt`, `v12_numbers_extra.txt` (two-band SYK) |
| Full Yukawa-SYK Q = 9.5-11.9, within 2-7% of the formula, 2% under doubled coupling | `ysyk_summary.txt` |
| LSCO Q = 8.8-10.1; at least 6.1 for every tight-binding band | `v6_numbers.txt` (S6), `lsco_bounds.txt` |
| Heavy fermions Q ≈ 0.2-1.8 | inputs in `v6_numbers.py` (Q_Kondo), see "Not recomputed" below |

## Sec. II (local bath, Eliashberg, transport, logarithm, why the coupling cancels)
| Result | Source |
|---|---|
| Table I: β, C_b, R_opt, b, Q, c′ for each spectrum; C_b/β = 3.48-3.76 and 3.49-3.71 | `v6_numbers.txt` (S2-S3), `shape_table_checks.txt`, `fixed_slow_baths.txt`, `v12_numbers_extra.txt` (R_opt) |
| β for 1−e^{−x/0.7} = 3.38; r = 1.104 for β = 2 | `fixed_slow_baths.txt`, `v12_numbers_extra.txt` |
| Local charge response (1.099, 2.83, 2.33, 1.05) | `v12_numbers_extra.txt` |
| η = 1.237 for the overshoot spectrum; I_w values | `v12_numbers_extra.txt` (closed forms) |

## Sec. III (two solvable baths, what moves Q)
| Result | Source |
|---|---|
| III.A conformal bath, SYK check: λ, α₀ = 1.5300 / 4.7647 / 13.2351, Q/Q_conf = 1.002 ± 0.001 | `syk_two_band.txt`, `v12_numbers_extra.txt` |
| III.B boson: saddle r, β floor 2.78, δ, Q 9.2-15.5, drift per decade; Fig. 4 | `universal_thermal_mass.txt`, `floor_extend.txt`, `fig_main.txt` |
| III.C full Yukawa-SYK: λ = 0.507 / 1.013, Q ranges, α/(C_bλ), B/(γ_bλ), r excess 3-10%, c drift 4%, 2.2% coupling collapse, B vs boson formula +2 to +4%, Fig. 6 | `ysyk_summary.txt`, `ysyk_analyze_g10.txt`, `ysyk_analyze_g20.txt`, `ysyk_bos_formula.txt`, `ysyk_compare_g.txt`, `fig_ysyk_direct.txt` |
| III.D slow baths min(1,x/s), 1−e^{−x/s}: β, η, Q; marginal-Fermi-liquid point β = 3.44, Q = 11.7 | `fixed_slow_baths.txt`, `v6_numbers.txt` |
| III.D reservoir: β = 3.35, 3.26, 3.00, 2.69 at η = 1, 0.5, 0.1, 0.02 | `v12_numbers_extra.txt` |
| III.D uniform coupling: Q = 11.5, 9.6, 7.6, 5.8, 4.2; random channel 11.5-14.1, uniform 3.6-4.2 | `uniform_summary.txt`, `uniform_table.txt`, `uniform_frozen.txt` |
| III.D telling the boson from slow baths: high-energy slope c′, drift exponents n | `shape_discriminator.txt`, `drift_test.txt` |

## Sec. IV (LSCO)
| Result | Source |
|---|---|
| Q = 8.84-10.08 at B = 2.2; 7.78-11.67 with B = 1.9-2.5 | `v6_numbers.txt` (S6), `lsco_numbers.txt` |
| Band factors 0.87-2.0 | `band_dos.txt`, `v6_numbers.txt` |
| Band term lowers Q by at most 11% (7.2-10.5%) | `vanhove_band.txt`, `lsco_bounds.txt` |
| Parabolic band 6.1-7.0 and 6.8; least favorable tight binding 6.1; parabolic in that case 4.9 | `lsco_bounds.txt` |
| B threshold 3.4-4.0; static scatterer would need a fifth to a half of the slope | `lsco_bounds.txt` |
| Optics: slope 0.616-0.635, λ = 0.40, R_opt = 8.0-9.1, β = 3.6-4.1; release route β = 3.1-3.5; envelope 2.7-4.2 | `v6_numbers.txt` (S6), `beta_errors.txt` |
| Low-T Q = 9.8, slope change −3% | `lsco_numbers.txt` |
| Eq. (Qlab) prefactor 2.12 | `v12_numbers_extra.txt` |
| Nd-LSCO Q = 8.3 ± 1.4 and 4.6 ± 1.6 | `v6_numbers.txt` (S7) |

## Sec. V (discussion, tests table)
| Result | Source |
|---|---|
| Lorenz ratios 0.713, 0.764 / 0.779 / 0.798, 0.731, 0.819 | `v12_numbers_extra.txt` |
| Drift prediction n = 0.956-0.988 and 0.934-0.986 | `drift_test.txt`, `v6_numbers.txt` (S8) |

## Appendices
| Appendix | Source |
|---|---|
| A, transport integrals | `v6_numbers.txt`, `shape_table_checks.txt` |
| B, free energy: 1/sin³ result b = 3/2; Chowdhury split Tr ln +4.03, Tr ΣG −4.03 (cancel to 4×10⁻⁴), Φ 2.026, b = 1.497; digamma slopes 9.870 / 6.580 | `chowdhury_split.txt`, `v12_numbers_extra.txt` |
| C, saddle tables (all five u rows, fixed-amplitude table), Esterlis closed form r = 0.450, a₀/T = 926 | `v12_numbers_extra.txt`, `universal_thermal_mass.txt`, `v6_numbers.txt` (S5) |
| D, two-band SYK table and extrapolations | `syk_two_band.txt`, `figS_syk_table.txt`, `v12_numbers_extra.txt` |
| E, full Yukawa-SYK table at 8 temperatures, dt check 0.7%, c drift explains 2-18% overshoot | `ysyk_summary.txt`, `ysyk_analyze_g10_dt.txt`, `ysyk_bos_formula.txt` |
| F, data details: band C/T log, non-flat DOS factors, other bands, parabolic band, optics, η, drift, photoemission, Nd-LSCO, doping series | `vanhove_band.txt`, `nonflat_transport.txt`, `band_dos.txt`, `lsco_bounds.txt`, `v6_numbers.txt`, `shape_discriminator.txt`, `drift_test.txt`, `q_doping.txt`, `fit_michon2019_B.txt` |
| G, baths outside the class | `v6_numbers.txt`, `fixed_slow_baths.txt` |

## Not recomputed by this package
- **Published inputs**, such as the doping values, the published slopes, B values and γ_b, the published fit exponents and the experimental conditions. The full list, with the reason for each, is the `NOT_COMPUTED` table in `check_numbers.py`.
- **Other materials (Sec. IV.D, App. F, Fig. ruler).** The values for Sr₃Ru₂O₇ (Q = 4.7, 3.7-6.1) and the four heavy fermions (0.35, 0.43, 1.83, 0.22-0.32) were computed by hand in the v6 audit from published slopes, B values and carrier densities. They enter as fixed inputs in `v6_numbers.py` and `plot_ruler.py`, and no script recomputes them from the raw inputs.
- **Nd-LSCO parabolic band, 4.2-4.5.** 4.15 is computed (`q_doping.txt`, `lsco_bounds.txt`). The upper value 4.5 was hardcoded in `plot_ruler.py`. `lsco_bounds.py` reproduces it as 4.53 by using B = 2.63, the Eu-LSCO logarithm at the same doping. This is our reconstruction of the original choice.
- **Digitization checks 3.62 and 4.14.** These need the arXiv PDF of Michon 2019 (`extract_michon2019_curves.py`). Without it, the shipped curves in `data/` are used.

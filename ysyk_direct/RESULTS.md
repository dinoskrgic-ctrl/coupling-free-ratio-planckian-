# Direct test: Q from the full 2D Yukawa-SYK solution, with no Q formula

Date: 2026-11-24. Run in the cloud; scripts and outputs are in this folder.

## The question

The paper gets Q for the Yukawa-SYK boson (9-13) from a formula: the transport number C_b of the bath's spectral shape, times η.
Here we solve the full model directly and compute Q = α γ_b / B from the two measured-style quantities themselves:

- α: the transport rate divided by T, from the Kubo formula on the real-frequency self-energy.
- B: the coefficient of the log in C/T, from the free energy F(T).

Nothing in this calculation uses C_b, η or the paper's bath shape. This is the same kind of check as the two-band SYK test that gave Q_conf (4.913) to 0.2%.

## Model

- **Model:** 2D Yukawa-SYK at large N, after Esterlis et al. 2021: a flavour-random Yukawa coupling g' only, no uniform coupling, no potential disorder.
- **Electrons:** semicircle band of half-width 1, at half filling.
- **Bosons:** dispersion ν² + e, with mode energies e from 0 to 50 and flat mode density 1/(4π).
- **Damping:** Landau damping is computed self-consistently from the electrons, not put in by hand.
- **Thermal mass:** fixed-amplitude constraint (u → ∞), tuned to the critical point, where the thermal mass is zero at T = 0.
- **Coupling:** g² = 10. This gives Landau damping c = 12.7 and coupling λ = g²ρ₀ρ_b = 0.507.
- **Temperatures:** T = 3×10⁻⁴ to 1.2×10⁻² of the half-bandwidth. In the paper's variable cT/Λ, that is 7.6×10⁻⁵ to 2.9×10⁻³, inside the range of the paper's Fig. 4a.
- **Numerical checks:**
  - The imaginary-axis and real-axis solutions agree. The self-energy at the first Matsubara frequency matches to 0.03%, and Π(0) to 0.2%.
  - The free energy was computed with two time steps, 0.02 and 0.01. B changes by at most 0.65% (corrected 2026-11-25; `outputs/ysyk_summary.txt`).

## Result

| T | thermal mass r/(cT): direct / paper | α / (C_b(r) λ) | B direct (fit spread) | B from the paper's boson formula, same r(T) | **Q direct** | Q formula, same r | direct / formula |
|---|---|---|---|---|---|---|---|
| 3.0e-4 | 0.404 / 0.393 | 0.998 | 1.110 (1.100-1.112) | 1.093 | **11.9** | 12.1 | 0.98 |
| 9.5e-4 | 0.438 / 0.425 | 0.994 | 1.127 (1.120-1.137) | 1.100 | **11.2** | 11.6 | 0.97 |
| 3.0e-3 | 0.489 / 0.465 | 0.984 | 1.144 (1.131-1.173) | 1.109 | **10.4** | 10.9 | 0.95 |
| 7.6e-3 | 0.549 / 0.503 | 0.965 | 1.158 (1.139-1.202) | 1.112 | **9.5** | 10.3 | 0.93 |

The full 17-temperature table is in out/v2/q_direct.json. It is printed by `python3 analyze2.py out/v2 out/v2/F2_dt0.02.npy`.

The boson-formula column comes from `bos_formula.py`, using the fixed-shape boson entropy along the direct r(T), with damping held fixed at c = 12.7.

## What this shows

1. **Q from the full solution is 9.5-11.9 across the window.** That is 1.9 to 2.4 times the conformal 4.913, so it never comes close. *(checked)*
2. **The transport half of the formula holds almost exactly.** α = C_b(r) × λ to within 0.2% at the lowest T, and within 3.5% at the highest T. The bath's spectral shape sets the transport rate just as the formula assumes. *(checked)*
3. **The heat half holds to 2-4%.** (corrected 2026-11-25: +2.0 to +3.8%, `outputs/ysyk_summary.txt`) B from the full free energy is 1.11-1.16, against 1.09-1.11 from the paper's boson-only formula on the same thermal-mass path. *(checked)*
   - Withdrawn 2026-11-25: the damping c does weaken with T (12.71 to 12.21), but inserting c(T) into the formula overshoots the excess (direct is 1.6-15.6% below that version), so the drift of c alone does not explain it. Origin not identified. *(checked)*
4. **Net result: the paper's formula overestimates Q by 2% at low T and 7% at T = 7.6e-3.** The error grows with T and shrinks toward T → 0, *(checked numbers; cause not identified, see point 3)*
5. **The direct thermal mass r/(cT) is 3-10% above the paper's curve** (2.7-9.1% at g² = 10, 4.8-9.9% at g² = 20). This is because the direct model has a ν² term in the boson dispersion, while the paper uses a hard frequency cutoff (Ec = 1). The paper's own Ec = 0.3-3 spread is of similar size. *(likely)*

## Caveats

- **The fit form matters at higher T.** B is a second derivative of F, so it depends on the fit form. The table gives the spread over 8 fit forms. Even the smallest B, which gives the largest Q, leaves Q 6% below the formula at T = 7.6e-3.
- **One boson cutoff only (Λ = 50).** For the second coupling (g² = 20), see the next section.
- **No uniform coupling and no potential disorder.** For those, see ../uniform_coupling/RESULTS.md.
- **Bugs found and fixed during this run:**
  - The real-frequency window must be wide (±48). At ±16, a high-energy satellite from the ν² bosons wrapped around and lost 1.5% of the spectral weight.
  - The T = 0 constraint integral needs a log grid. A linear grid was off by 5×10⁻⁵, which halved the thermal mass at T = 3e-4. The reference value is now extrapolated from three low-T solves.
  - Temperatures are snapped so the imaginary-time step is identical at every T. Otherwise step-size jitter adds noise to F at the 10⁻⁸ level.

## Second coupling, g² = 20: does Q depend only on cT/Λ?

The paper's claim is that Q depends on temperature only through cT/Λ, and not on the coupling. To test it, we doubled the coupling:

- g² = 20, so the Landau damping is c = 25 and the coupling is λ = 1.01.
- T = 1.5×10⁻⁴ to 6×10⁻³. This covers the same cT/Λ range as the g² = 10 run.
- Everything else is unchanged, including the scripts. The fit windows are scaled by 10/g² so that they cover the same cT/Λ.

Results at common values of cT/Λ (from compare_g.py):

| cT/Λ | r/(cT): g²=10 / 20 | **Q direct: g²=10 / 20** | B/(γ_b λ): g²=10 / 20 | Q formula, same r: g²=10 / 20 | paper's curve |
|---|---|---|---|---|---|
| 7.6e-5 | 0.404 / 0.416 | **11.9 / 11.6** | 1.046 / 1.055 | 12.1 / 11.9 | 12.25 |
| 3.0e-4 | 0.446 / 0.453 | **11.1 / 11.1** | 1.065 / 1.059 | 11.5 / 11.4 | 11.66 |
| 1.2e-3 | 0.517 / 0.524 | **10.0 / 10.1** | 1.085 / 1.063 | 10.6 / 10.6 | 10.96 |
| 1.8e-3 | 0.547 / 0.553 | **9.6 / 9.7** | 1.091 / 1.064 | 10.3 / 10.2 | 10.74 |

**What this shows:**

- **Doubling the coupling changes Q by at most 2.2% at the same cT/Λ.** This is the universality the paper claims, confirmed in the full solution. *(checked)*
- **For g² = 20:**
  - The transport rate equals C_b(r) times λ to within 0.2% at the lowest T and 4.9% at the highest.
  - The direct Q is 2.8-6% below the formula at the same r.
  - Q_direct ranges from 11.6 to 9.2. *(checked)*
- **λ = 1 is already strong coupling.** The formula still holds to within a few percent there. *(checked)*

**Caveat:** the free energy for g² = 20 is noisier at the lowest temperatures, because some solves stopped at an iteration error of about 10⁻⁷. The B spread over the fit forms is ±5% at the highest T, compared with ±3% for g² = 10. The time-step check (0.01 against 0.02) was done for g² = 10 only.

## Files

- **Solvers:** ysyk_direct.py (Matsubara solver and free energy), ysyk_real.py (real-frequency solver and Kubo rate).
- **Run scripts:**
  - make_ref.py and phi0_extrap.py: the critical-point reference.
  - run_ladder.py: thermal mass, F and α at 17 temperatures.
  - run_F.py: dense F at 41 temperatures.
- **Analysis and checks:**
  - analyze2.py and bos_formula.py: B, Q and the comparison with the formula.
  - check_cont.py: the imaginary-axis versus real-axis check.
- **Outputs:**
  - out/v2: g² = 10, time step 0.02 (the main run).
  - out/v2_dt01: g² = 10, time step 0.01, F only.
  - out/g20: g² = 20.
  - out/compare_g.txt: the coupling comparison.
  - out/phi0_extrap.json: the critical-point reference.

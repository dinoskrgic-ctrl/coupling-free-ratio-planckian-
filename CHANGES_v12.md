# v12: what changed from v11 (2026-11-25)

## The claim, as v12 states it
- **Q = αγ_b/B is a coupling-free number for any local bath**, in the same family as the Wilson and Kadowaki-Woods ratios for Fermi liquids. *(exact)*
- **Conformal bath: 4.913, exact to all orders.** It is also an upper bound once other entropy is allowed. *(exact)*
- **Yukawa-SYK boson: about 9-12.** Confirmed by the full solution at two couplings. *(numerical)*
- **LSCO at p = 0.24: Q = 8.8-10.1, and at least 6.1 for every tight-binding band.** So its bath is not conformal. *(data, with the cross-crystal caveat)*
- **Closing line:** "Any theory of a local strange metal now has a coupling-free number to predict, and any strange metal a coupling-free number to measure."

## Structure
| Section | Content |
|---|---|
| I | Intro. Kept v11's problem statement. New paragraph on the Wilson and Kadowaki-Woods ratios: Fermi liquids solved the "unknown coupling" problem with ratios, and strange metals have none. |
| II | Electrons and a local critical bath. New II.B, "Eliashberg theory is exact for a local random coupling": the large-N equations, the three consequences we use, and one function α²F. Then transport (β, C_b), the log in C/T (b, η), and "Why the coupling cancels". The one-sided logic (only static scatterers raise Q) is stated here. |
| III | Two solvable baths. A: conformal, with the all-orders argument, the Chowdhury note in one paragraph, and the SYK check. B: the boson. **C (new): full Yukawa-SYK solution**, with the new Fig. 6. D: "What moves Q", covering slow baths, a reservoir, **uniform coupling (new lattice numbers)**, **potential disorder (paragraph, Rosch 1999)**, band and static scatterers, and how to tell the boson from slow baths. |
| IV | LSCO, shortened. Inputs table, drift figure, doping figure and α* figure moved to App. F. |
| V | Discussion: exact vs numerical, the d-wave scope sentence, novelty, the tests table, closing. |
| App B | Rewritten in plain steps. New: the 1/sin³ derivation of b = 3/2 (electrons 1/3, bath 1/6), and the Chowdhury split (Tr ln +4.03, Tr ΣG −4.03, Φ 2.026, b = 1.497). |
| App E (new) | The full Yukawa-SYK solution: model, numerics, pitfalls, and a table at 8 temperatures. |
| App G | "Baths outside the class", moved out of the main text. |

## References added
All five were checked before adding:
- Wilson, RMP 47, 773 (1975)
- Kadowaki & Woods, SSC 58, 507 (1986)
- Jacko, Fjærestad & Powell, Nature Phys. 5, 422 (2009)
- Rosch, PRL 82, 4280 (1999)
- Our lattice paper (in preparation), key SkrgicStojkovicYSYK

## Things for Dino to check
- **Title.** v12 uses "...a coupling-free probe of strange metals". A bolder option: "A coupling-free probe shows that the strange-metal bath of LSCO is not conformal".
- **Uniform-coupling paragraph (III.D).** It cites our in-preparation paper. Drop the citation if you'd rather not cite unpublished work.
- **Preview PDF.** It was compiled with a stand-in class, because revtex4-2 is not installed in the Linux VM. Compile on your Mac for the real layout. The two wide appendix tables are now table*.
- **The SachdevYe1993 citation** was dropped from the Eliashberg sentence. It is the SYK spin model, not Eliashberg exactness. It is still cited in the intro.

## Corrections from building the repro package (2026-11-25)
Every number in the paper is now printed by a script in `repro/` (see `repro/NUMBERS.md`). Nine numbers did not match the outputs and were corrected, and one claim was withdrawn:

| Where | Was | Now |
|---|---|---|
| III.C, App. E: B against the boson formula | 1.5-4% | 2-4% |
| III.C, App. E: origin of that excess | "likely" the drift of the damping c | Withdrawn. Inserting c(T) overshoots the excess (2-18%), so the origin is not identified. |
| App. E: time-step check | below 0.5% | at most 0.7% |
| App. E: thermal mass above the saddle | 3-9% | 3-10% |
| Table of two-band SYK runs, U = 0.5 | λ = 1.7958 | 1.7959 |
| Table I: β of 1−e^{−x/0.7} | 3.39 | 3.38 |
| App. B: cancellation of Tr ln and Tr ΣG | to 3×10⁻⁴ | to within 4×10⁻⁴ (largest window gives 4.0×10⁻⁴) |
| App. B: digamma slopes | 9.873 / 6.579 | 9.870 / 6.580 |
| App. C, fixed-amplitude table, first row | γT/E_L = 7.1×10⁻⁵ | 7.0×10⁻⁵ (grid point 7.015×10⁻⁵) |
| IV.A: band term lowers Q by | at most 10% | at most 11% (7.2-10.5%) |

None of these changes a conclusion. Your own edits to the abstract and introduction on the Mac (03:47 UTC) are kept; the fixes were applied on top of your version.

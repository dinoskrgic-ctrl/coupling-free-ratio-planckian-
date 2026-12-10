#!/usr/bin/env bash
# Paper v15 reproducibility: reruns every computed number and figure.
#   bash run_all.sh          fast path (a few minutes); two-band SYK re-fits the saved arrays in syk_two_band/out
#   FULL=1 bash run_all.sh   also re-solves the two-band SYK model from scratch (several CPU hours)
# Each script's output goes to outputs/<name>.txt; figures go to figures/ (the paper's own figure files are never overwritten).
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; cd "$ROOT/outputs"
PY="python3 -I -B"; export MPLBACKEND=Agg; S="$ROOT/scripts"; X="$ROOT/scripts/extra"
printf "script\tseconds\tstatus\n" > RUNTIMES.tsv
run() { local n="$1"; shift; local t0=$(date +%s); "$@" > "$n.txt" 2>&1; local st=$?; local t1=$(date +%s)
        printf "%s\t%d\t%s\n" "$n" $((t1-t0)) "$([ $st -eq 0 ] && echo ok || echo FAIL\($st\))" | tee -a RUNTIMES.tsv; }
python3 -I -c "import sys,numpy,scipy,matplotlib;print(sys.version);print('numpy',numpy.__version__,'scipy',scipy.__version__,'matplotlib',matplotlib.__version__)" > ENVIRONMENT.txt
# --- core: bath shapes, field saddle, band, data, drift
run shape_table_checks   $PY $X/shape_table_checks.py        # Table I spot checks; I_w divergence of x^2/(s^2+x^2)
run universal_thermal_mass $PY $S/universal_thermal_mass.py  # field saddle -> data/universal_curves.json (Tables V, VI; Fig. 4a)
run fit_michon2019_B     $PY $S/fit_michon2019_B.py -         # B for Eu-/Nd-LSCO (Sec. III)
run band_dos             $PY $S/band_dos.py                   # band factors 0.87-2.0; N0 K factors
run drift_test           $PY $S/drift_test_v6.py              # drift exponents n (Sec. III.D)
run v6_numbers           $PY $S/v6_numbers.py                 # every computed number of the LSCO audit
# --- robustness checks that produced numbers now in the text
run fixed_slow_baths     $PY $X/a1_fixed_baths.py             # min(1,x/s), 1-e^{-x/s}: beta, eta, Q; Varma point
run shape_discriminator  $PY $X/a2_shape_discriminator.py     # high-energy slope c' and its ln|eps| fall
run lsco_numbers         $PY $X/a3_lsco_numbers.py            # low-T Q = 9.8, slope change between windows
run vanhove_band         $PY $X/r1_vanhove_band.py            # band C/T log at x = 0.22, 0.24, 0.26 (writes bands.npy)
run nonflat_transport    $PY $X/r2_nonflat_transport.py       # conformal rate with non-flat DOS (factors 1.01 ... 0.72)
run floor_extend         $PY $X/r3_floor_extend.py            # floor at gamma T/E_L = 3e-2
run beta_errors          $PY $X/r4_beta_errors.py             # beta = 2.7-4.2 envelope
run q_doping             $PY $X/q_doping.py                   # Q(p) series (Sec. III.C)
# --- two-band SYK
if [[ "${FULL:-0}" == "1" ]]; then run syk_two_band bash "$ROOT/syk_two_band/run_syk.sh" --full
else run syk_two_band bash "$ROOT/syk_two_band/run_syk.sh" --quick; fi
# --- figures (written to ../figures)
run fig_main             $PY $S/make_figures_v6.py
run fig_syk              $PY $S/make_figS_syk_v6.py
run fig_doping           $PY $X/plot_doping.py
run fig_ruler            $PY $X/plot_ruler.py
run fig_lattice          $PY $S/make_fig_lattice.py
# --- v12 additions -------------------------------------------------------------
# Chowdhury split of the Luttinger-Ward free energy (App. B): refit the saved term-by-term arrays
if [[ "${FULL:-0}" == "1" ]]; then   # re-solve the two-band SYK model and store the three terms (about an hour per U)
  run chowdhury_split_solve bash -c "cd '$ROOT/chowdhury_split' && $PY split_free_energy.py 0.3 && $PY split_free_energy.py 0.17"
fi
run chowdhury_split      bash -c "cd '$ROOT/chowdhury_split' && $PY split_free_energy.py fit"
# Full large-N Yukawa-SYK solution (Sec. III.C, Fig. 6, App. E): B from F(T), alpha from the real-axis ladder, Q
YD="$ROOT/ysyk_direct"
if [[ "${FULL:-0}" == "1" ]]; then   # re-solve from scratch: about a day of CPU in total; 2-4 GB RAM per process
  # critical-point reference <phi^2>_0 (log grid, extrapolated T0 -> 0), then the 17/15-temperature ladder
  # (Matsubara + real axis, Kubo alpha), then the dense 41-temperature free energy
  run ysyk_solve_g10 bash -c "cd '$YD' && $PY make_ref.py out/v2/ref.json 10 0.02 && $PY run_ladder.py out/v2 10 0.02 4e-4 && $PY run_F.py out/v2/F2_dt0.02.npy 10 0.02 out/v2/ref.json"
  run ysyk_solve_g10_dt bash -c "cd '$YD' && $PY make_ref.py out/v2_dt01/ref.json 10 0.01 && $PY run_F.py out/v2_dt01/F2_dt0.01.npy 10 0.01 out/v2_dt01/ref.json"
  run ysyk_solve_g20 bash -c "cd '$YD' && $PY make_ref.py out/g20/ref.json 20 0.02 && $PY run_ladder.py out/g20 20 0.02 4e-4 0 1 1.5e-4 6e-3 15 && $PY run_F.py out/g20/F2_dt0.02.npy 20 0.02 out/g20/ref.json 0 1 1e-4 8e-3"
fi
run ysyk_analyze_g10     bash -c "cd '$YD' && $PY analyze2.py out/v2 out/v2/F2_dt0.02.npy 10"
run ysyk_analyze_g10_dt  bash -c "cd '$YD' && QOUT=q_direct_Fdt0.01.json $PY analyze2.py out/v2 out/v2_dt01/F2_dt0.01.npy 10"
run ysyk_analyze_g20     bash -c "cd '$YD' && $PY analyze2.py out/g20 out/g20/F2_dt0.02.npy 20"
run ysyk_bos_formula     bash -c "cd '$YD' && $PY bos_formula.py out/v2"
run ysyk_compare_g       bash -c "cd '$YD' && $PY compare_g.py"
run ysyk_summary         bash -c "cd '$YD' && $PY summary.py"
# Uniform + random coupling on the lattice (Sec. III.D): post-processing of 30 saved lattice saddles
UC="$ROOT/uniform_coupling"
if [[ "${FULL:-0}" == "1" ]]; then
  run uniform_points bash -c "cd '$UC' && while read f; do $PY q_point.py \"\$f\" out && $PY q_pk.py \"\$f\" out; done < files.txt"
fi
run uniform_frozen       bash -c "cd '$UC' && $PY q_frozen.py out"
run uniform_table        bash -c "cd '$UC' && $PY q_table.py out"
run uniform_summary      bash -c "cd '$UC' && $PY summary.py"
# Closed forms, Lorenz ratios, reservoir floor, Eq. (Qlab) prefactor, digamma check, saddle tables, SYK extrapolations
run v12_numbers_extra   $PY $S/v12_numbers_extra.py
# LSCO bounds that combine several inputs (Sec. IV.A, App. F): parabolic band, least favorable band, B threshold
run lsco_bounds          $PY $S/lsco_bounds.py
# Fig. 6
run fig_ysyk_direct      $PY $S/make_fig_ysyk_direct.py
# --- v13-v15 additions --------------------------------------------------------
V="$ROOT/scripts/v13_checks"; W="$ROOT/scripts/v14_v15"; F="$ROOT/figures"
run v13_conformal_ceiling $PY $V/conformal_ceiling.py      # elastic ceiling with rho0/rho (App. elastic): 4.913-5.129, pi^3/6 limit
run v13_ndlsco_admr_band  $PY $V/ndlsco_admr_band.py       # Nd-LSCO on the ADMR band (Sec. V.D)
if [[ "${FULL:-0}" == "1" ]]; then   # N3 band optics (Route 1): conformal rate on the LSCO band, optical mass -> lambda
  run v14_n3_band bash -c "cd '$ROOT/calcs_v14' && $PY n3_band_optics.py"
  run v14_n3_mass bash -c "cd '$ROOT/calcs_v14' && $PY n3_mass.py"
fi
run fig1_v15             $PY $W/make_fig1_v15.py "$F"      # Fig. 1: phase diagram sketch + lattice
run fig_map_v14          $PY $W/fig_map_v14.py "$F"        # Fig. map (beta, eta)
run fig_kw_v14           $PY $W/fig_kw_v14.py "$F"         # Fig. kw: Q across strange metals (writes kw_points_v14.json)
run fig3_data_v14        $PY $W/fig3_data_v14.py "$F"      # Fig. data: C/T and optical rate, Route 1 model curves
# Check every number of the paper against the outputs
run check_numbers        $PY "$ROOT/check_numbers.py"
echo "done: see outputs/RUNTIMES.tsv and outputs/check_numbers.txt"

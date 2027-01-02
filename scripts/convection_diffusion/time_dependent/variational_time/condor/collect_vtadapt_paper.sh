#!/usr/bin/env bash
# Figures and tables of the 2D part of the paper (variational_time_adaptive.tex) from the Condor
# runs of vtadapt.dag, from the build folder:
#   bash ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/collect_vtadapt_paper.sh
# Writes paper_figures/ with the file names of the paper's figures/ folder where a script exists,
# and the tables (.md) next to them. Runs that are missing are skipped. Needs numpy, scipy,
# matplotlib (conda environment CONDA_ENV, default myenv, if CONDA_SH exists).
R=${PARMOON_DIR:-../ParMooN-2026}
CONDA_SH=${CONDA_SH:-/opt/intel/oneapi/intelpython/python3.12/etc/profile.d/conda.sh}
if [ -f "$CONDA_SH" ]; then
  source "$CONDA_SH" && conda activate "${CONDA_ENV:-myenv}" || echo "conda environment not activated, using $(command -v python3)"
fi
S=$R/scripts/convection_diffusion/time_dependent/variational_time
O=paper_figures
mkdir -p $O
have() { for d in "$@"; do [ -s "$d/table.txt" ] || return 1; done; }
EQ=condor_runs/vtadapt_equal_cost
REV=condor_runs/vtadapt_revision

# example 20 with Q2 (vtsupg_ex1.sub): time steps
[ -d condor_runs/vtsupg_ex1 ] && python3 $S/ex1_plots.py condor_runs/vtsupg_ex1 $O/ex1 \
  && cp $O/ex1/time_steps.png $O/ex1_time_steps.png 2>/dev/null
# effectivity sweep with P1 (vtsupg_eff_p1.sub): effectivity_sweep.png, effectivity_sweep.md
if ls -d condor_runs/vtsupg_eff_p1/eff_sweep_*/ > /dev/null 2>&1; then
  python3 $S/ex1_plots.py condor_runs/vtsupg_eff_p1 $O/eff_p1 \
    && cp $O/eff_p1/effectivity_sweep.png $O/ && cp $O/eff_p1/effectivity.md $O/effectivity_sweep.md
fi
# rotating bodies (vtadapt.sub, vtadapt_eff.sub): time steps, Newton vs Anderson, snapshots, meshes
[ -d condor_runs/vtadapt ] && python3 $S/vtadapt_plots.py --root condor_runs/vtadapt \
  --eff-root condor_runs/vtadapt_eff --out $O/vtadapt
# studies A and B (vtadapt_studies.sub): time_study.png, space_study.png, studies.md
[ -d condor_runs/vtadapt_studies ] && python3 $S/studies_plots.py condor_runs/vtadapt_studies \
  && cp condor_runs/vtadapt_studies/time_study.png condor_runs/vtadapt_studies/space_study.png \
        condor_runs/vtadapt_studies/studies.md $O/ 2>/dev/null
# equal cost (vtadapt_equal_cost.sub): equal_cost.png / .md, with the level-8 series
if have $EQ/supg_dg1_3e-3; then
  python3 $S/equal_cost_plots.py $EQ $O \
    "SUPG dG(1):supg_dg1_3e-3,supg_dg1_1.5e-3,supg_dg1_7.5e-4" \
    "AFC S2-MR dG(1):afc_dg1_1.2e-2,afc_dg1_6e-3,afc_dg1_3e-3" \
    "SUPG dG(2):supg_dg2_6e-3,supg_dg2_3e-3,supg_dg2_1.5e-3,supg_dg2_7.5e-4,supg_dg2_3.75e-4" \
    "AFC S2-MR dG(2):afc_dg2_1.2e-2,afc_dg2_6e-3,afc_dg2_3e-3" \
    "SUPG dG(2), L8:supg_dg2_L8_1.5e-3,supg_dg2_L8_7.5e-4,supg_dg2_L8_3.75e-4,supg_dg2_L8_1.875e-4" \
    "AFC S2-MR dG(1), L8:afc_dg1_L8_3e-3,afc_dg1_L8_1.5e-3,afc_dg1_L8_7.5e-4"
fi
# SUPG against AFC with dG(1), level 7, TOL1 3e-3 (supg_afc.png)
have $EQ/supg_dg1_3e-3 $EQ/afc_dg1_3e-3 && python3 $S/ex20_afc_plots.py $EQ/supg_dg1_3e-3 $EQ/afc_dg1_3e-3 $O \
  && cp $O/ex20_supg_afc.png $O/supg_afc.png
# adaptive solutions and meshes, level 8, SUPG dG(2) TOL1 3.75e-4 and AFC S2-MR dG(1) TOL1 3e-3
# (fig:solT, fig:snap, fig:meshes; ex20_solutions_T, ex20_snapshots, ex20_cuts_T, ex20_meshes)
if have $EQ/supg_dg2_L8_3.75e-4 $EQ/afc_dg1_L8_3e-3; then
  python3 $S/ex20_solution_plots.py $O/solutions "SUPG dG(2), TOL1 3.75e-4:$EQ/supg_dg2_L8_3.75e-4" \
    "AFC S2-MR dG(1), TOL1 3e-3:$EQ/afc_dg1_L8_3e-3"
  for f in solutions_T snapshots cuts_T meshes; do cp $O/solutions/$f.png $O/ex20_$f.png 2>/dev/null; done
  cp $O/solutions/meshes.pdf $O/ex20_meshes.pdf 2>/dev/null   # the paper uses the vector version
fi
# speed-scaled tolerances (fig:speed, speed_scaled.png; vtsupg_ex20_space.sub)
SPACE=condor_runs/vtsupg_ex20_space
if have $SPACE/ad_B $SPACE/ad_B_p05 $SPACE/ad_B_p05_t15 $SPACE/fix128; then
  python3 $S/ex20_speed_plots.py $O/speed_scaled.png "fixed TOL (3e-3, 3e-4):$SPACE/ad_B" \
    "p = 0.5, TOL 3e-3, 3e-4:$SPACE/ad_B_p05" "p = 0.5, TOL 1.5e-3, 1.5e-4:$SPACE/ad_B_p05_t15" \
    "uniform h = 1/128:$SPACE/fix128" > /dev/null
fi
# identical mesh h = 1/128 (vtadapt_revision.sub): histories, cuts, errors per body, effectivity
if have $REV/fix_supg_dg1 $REV/fix_afc_dg1; then
  runs=()
  for r in fix_supg_dg1 fix_supg_dg2 fix_supg_dg2_d0.1 fix_afc_dg1 fix_afc_dg1_S2 fix_afc_dg1_F; do
    have $REV/$r && runs+=("$r:$REV/$r")
  done
  python3 $S/ex20_history_plots.py $O/ex20_revolutions.png "${runs[@]}"
  python3 $S/ex20_body_metrics.py $O/ex20_bodies.md "${runs[@]}"
  python3 $S/ex20_solution_plots.py $O/fixed "${runs[@]:0:4}" && cp $O/fixed/cuts_T.png $O/ex20_cuts_fixed.png
  st=()
  for r in fix_supg_dg1 fix_supg_dg1_t5e-4 fix_supg_dg1_t2.5e-4; do have $REV/$r && st+=("$r:$REV/$r"); done
  python3 $S/ex20_history_plots.py $O/ex20_staircase.png "${st[@]}"
fi
ls -d $REV/eff_*/ > /dev/null 2>&1 && python3 $S/ex20_eff_plots.py $O/effectivity_full.png $REV/eff_*/
echo "written: $O/ ($(ls $O | wc -l) entries)"

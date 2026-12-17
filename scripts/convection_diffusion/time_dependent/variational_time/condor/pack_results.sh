#!/bin/bash
# Packs the results of the paper runs into three tar files for the transfer to a local computer.
# Run from the build folder:  bash ../ParMooN-2026/scripts/convection_diffusion/time_dependent/variational_time/condor/pack_results.sh
#   results_data.tar.gz     text output of every run of the paper (tables, logs, inputs, final.nodal,
#                           snapshot lists): all tables and all line plots
#   results_vtk.tar.gz      2D VTK snapshots for fig:solT, fig:meshes and the errors per body
#                           (tab:samemesh); 3D regular-grid samples for fig:3d-split and fig:3d-mesh
#   results_meshes.tar.gz   the 3D gmsh meshes of the run of fig:3d-mesh (sch_dg2_1e-3)
# Optional (ParaView only, large): RESULTS_VTK3D=1 also packs results_vtk3d.tar.gz with the 3D VTK
# snapshots of sch_dg2_1e-3 and the split runs.
R=condor_runs
DIRS="$R/vtsupg_eff_p1 $R/vtadapt_revision $R/vtadapt_studies $R/vtadapt_equal_cost $R/vtadapt_delta
      $R/tcd3d $R/tcd3d_split"
ex() { for d in "$@"; do [ -e "$d" ] && echo "$d"; done; }

find $(ex $DIRS) \( -name table.txt -o -name run.log -o -name meta.txt -o -name input.dat \
  -o -name done -o -name final.nodal -o -name u.times -o -name '*.md' \) 2>/dev/null > .pack_data
tar -czf results_data.tar.gz -T .pack_data && echo "results_data.tar.gz   $(wc -l < .pack_data) files"

{
  for r in $R/vtadapt_equal_cost/supg_dg2_L8_3.75e-4 $R/vtadapt_equal_cost/afc_dg1_L8_3e-3 \
           $R/vtadapt_revision/fix_supg_dg1 $R/vtadapt_revision/fix_supg_dg2 \
           $R/vtadapt_revision/fix_supg_dg2_d0.1 $R/vtadapt_revision/fix_afc_dg1 \
           $R/vtadapt_revision/fix_afc_dg1_S2 $R/vtadapt_revision/fix_afc_dg1_F; do
    [ -d $r/vtk ] && find $r/vtk -name '*.vtk' -o -name '*.pvd' | grep -E 'vtk|pvd'
  done
  for r in $R/tcd3d_split/A $R/tcd3d_split/B $R/tcd3d_split/C $R/tcd3d/sch_dg2_1e-3; do
    [ -d $r/snaps ] && find $r/snaps \( -name '*.samples' -o -name 'u.times' \)
  done
} > .pack_vtk
tar -czf results_vtk.tar.gz -T .pack_vtk && echo "results_vtk.tar.gz    $(wc -l < .pack_vtk) files"

M=$R/tcd3d/sch_dg2_1e-3
ex $M/meshes $M/uni16.mesh > .pack_mesh
tar -czf results_meshes.tar.gz -T .pack_mesh && echo "results_meshes.tar.gz $(find $(cat .pack_mesh) -type f | wc -l) files"

if [ "${RESULTS_VTK3D:-0}" = 1 ]; then
  for r in $M $R/tcd3d_split/A; do [ -d $r/snaps ] && find $r/snaps -name '*.vtk' -o -name '*.pvd'; done > .pack_vtk3d
  tar -czf results_vtk3d.tar.gz -T .pack_vtk3d && echo "results_vtk3d.tar.gz  $(wc -l < .pack_vtk3d) files"
fi
rm -f .pack_data .pack_vtk .pack_mesh .pack_vtk3d
ls -lh results_*.tar.gz

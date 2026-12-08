# Shared Condor helper

`build_parmoon.sh` builds ParMooN in the build folder. It is the executable of the build jobs of
all studies:

- `navier_stokes/time_dependent/condor/build.sub`
- `convection_diffusion/time_dependent/variational_time/condor/build_vtadapt.sub`
- `convection_diffusion/time_dependent/variational_time/condor/build_tcd3d.sub`

The Condor files of each study are in the `condor/` folder of that study (see `../README.md`).

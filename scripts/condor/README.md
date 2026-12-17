# Shared Condor helper

`build_parmoon.sh` builds ParMooN in the build folder. It is the executable of the build jobs of
all studies:

- `navier_stokes/time_dependent/condor/build.sub`
- `convection_diffusion/time_dependent/variational_time/condor/build_vtadapt.sub`
- `convection_diffusion/time_dependent/variational_time/condor/build_tcd3d.sub`

The Condor files of each study are in the `condor/` folder of that study (see `../README.md`).

Also shared:

- `provenance.sh`: `write_build_info` (called by `build_parmoon.sh`, writes
  `parmoon_build_info.txt`), `write_job_meta` and `finish_job_meta` (called by the job scripts,
  write `meta.txt` into each output folder); see the end of
  `navier_stokes/time_dependent/condor/README.md`.

Build files that define `PM = $(PARMOON:../ParMooN-2026)` (`navier_stokes/time_dependent/condor/build.sub`,
`cross_channel.sub`) run from a repository in another place with
`condor_submit PARMOON=<path> <path>/scripts/...`.

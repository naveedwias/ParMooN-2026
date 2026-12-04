import itertools, os
base = dict(boundary_file="Default_UnitSquare", geo_file="TwoTriangles", problem_type=2,
            output_compute_errors="true", output_write_vtk="false", time_start=0.0, time_end=0.4,
            example=14, diffusion_coefficient=1e-4, translating_sigma=0.1, vtafc_scheme="dg1")
MR = dict(vtafc_limiting="spacetime", vtafc_relax="smooth1", vtafc_gamma_t=4.0, vtafc_mass="consistent", vtafc_relax_space="smooth")
V = {
 "galerkin_mc": dict(vtafc_stabilisation="none", vtafc_mass="consistent"),
 "galerkin_ml": dict(vtafc_stabilisation="none"),
 "bjk_s1": dict(vtafc_stabilisation="bjk"),
 "smuas_s1": dict(vtafc_stabilisation="smuas"),
 "bjk_s2_mc": dict(vtafc_stabilisation="bjk", vtafc_limiting="spacetime", vtafc_relax="smooth1", vtafc_gamma_t=4.0, vtafc_mass="consistent"),
 "bjk_s2mr": dict(vtafc_stabilisation="bjk", **MR),
 "mc_s2mr": dict(vtafc_stabilisation="mc", **MR),
 "kuzmin_s2mr": dict(vtafc_stabilisation="kuzmin", **MR),
 "smuas_s2mr": dict(vtafc_stabilisation="smuas", **MR),
 "low": dict(vtafc_stabilisation="smuas", vtafc_limiting="low", vtafc_mass="consistent", vtafc_relax="smooth1"),
}
jobs = []
for name, p in V.items():
    for n in (16, 32, 64, 128):
        q = dict(base); q.update(p)
        q.update(refinement_n_initial_steps={16:4,32:5,64:6,128:7}[n], time_step_length=repr(0.5/n),
                 outfile=f"{name}_{n}.out")
        with open(f"{name}_{n}.dat", "w") as f:
            f.write("[ db ]\n" + "".join(f"{k}: {v}\n" for k, v in q.items()))
        jobs.append((n, f"{name}_{n}"))
jobs.sort()
open("jobs.txt","w").write("\n".join(j for _, j in jobs) + "\n")

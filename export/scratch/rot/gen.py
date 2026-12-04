import math
base = dict(boundary_file="Default_UnitSquare", geo_file="TwoTriangles", problem_type=2,
            output_compute_errors="true", output_write_vtk="false", time_start=0.0,
            time_end=repr(2*math.pi), example=3, vtafc_scheme="dg1",
            vtafc_bounds_given="true", vtafc_bound_lo=0.0, vtafc_bound_hi=1.0, vtafc_verbose_steps=0)
MR = dict(vtafc_limiting="spacetime", vtafc_relax="smooth1", vtafc_gamma_t=4.0, vtafc_mass="consistent", vtafc_relax_space="smooth")
V = {
 "galerkin_mc": dict(vtafc_stabilisation="none", vtafc_mass="consistent"),
 "galerkin_ml": dict(vtafc_stabilisation="none"),
 "bjk_dg0": dict(vtafc_stabilisation="bjk", vtafc_scheme="dg0"),
 "bjk_s1": dict(vtafc_stabilisation="bjk"),
 "bjk_s2": dict(vtafc_stabilisation="bjk", vtafc_limiting="spacetime"),
 "bjk_s2r": dict(vtafc_stabilisation="bjk", vtafc_limiting="spacetime", vtafc_relax="smooth1", vtafc_gamma_t=4.0),
 "bjk_s2mr": dict(vtafc_stabilisation="bjk", **MR),
 "smuas_s2mr": dict(vtafc_stabilisation="smuas", **MR),
 "kuzmin_s2mr": dict(vtafc_stabilisation="kuzmin", **MR),
 "mc_s2mr": dict(vtafc_stabilisation="mc", **MR),
 "low": dict(vtafc_stabilisation="smuas", vtafc_limiting="low", vtafc_mass="consistent", vtafc_relax="smooth1"),
}
jobs=[]
for n, spr in ((64, 100), (128, 200)):
    for name, p in V.items():
        q = dict(base); q.update(p)
        q.update(refinement_n_initial_steps={64:6,128:7}[n], time_step_length=repr(2*math.pi/spr),
                 outfile=f"{name}_{n}.out", vtafc_nodal_output=f"{name}_{n}.nodal")
        with open(f"{name}_{n}.dat","w") as f:
            f.write("[ db ]\n" + "".join(f"{k}: {v}\n" for k, v in q.items()))
        jobs.append(f"{name}_{n}")
open("jobs.txt","w").write("\n".join(jobs)+"\n")

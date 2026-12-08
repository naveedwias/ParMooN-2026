#!/usr/bin/env python3
"""Tetrahedral mesh of the unit cube for the 3D inlet example (example 0 of Example_TimeCD3D) with
gmsh, written in medit format (.mesh) for TDomain (geo_file: <file>.mesh, 3D, no PRM file).

The faces x = 0 and x = 1 are split along the inlet {0} x (5/8, 6/8) x (5/8, 6/8) and the outlet
{1} x (3/8, 4/8) x (4/8, 5/8), so that the mesh resolves the change of the boundary condition.

Usage:
  gmsh_remesh.py <out.mesh> <h>                 uniform size h
  gmsh_remesh.py <out.mesh> <h> <size file>     size field: one line per tetrahedron of the old
                                                mesh, x1 y1 z1 ... x4 y4 z4 h1 h2 h3 h4 (the target
                                                size at its vertices), interpolated linearly; h
                                                bounds the size from above
Called by VariationalAdaptiveTimeLoop (3D, adaptive_mesh: true) at every mesh adaptation.
"""
import sys

import gmsh
import numpy as np

INLET = (5 / 8, 6 / 8, 5 / 8, 6 / 8)    # y0, y1, z0, z1 on x = 0
OUTLET = (3 / 8, 4 / 8, 4 / 8, 5 / 8)   # on x = 1


def main():
    out, hmax = sys.argv[1], float(sys.argv[2])
    size_file = sys.argv[3] if len(sys.argv) > 3 else None
    gmsh.initialize(readConfigFiles=False)   # ignore ~/.gmsh-options of other gmsh versions
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setNumber("General.NumThreads", 1)
    gmsh.model.add("cube")
    occ = gmsh.model.occ
    box = occ.addBox(0, 0, 0, 1, 1, 1)
    rects = []
    for x, (y0, y1, z0, z1) in ((0.0, INLET), (1.0, OUTLET)):
        p = [occ.addPoint(x, y0, z0), occ.addPoint(x, y1, z0), occ.addPoint(x, y1, z1),
             occ.addPoint(x, y0, z1)]
        lines = [occ.addLine(p[i], p[(i + 1) % 4]) for i in range(4)]
        rects.append(occ.addPlaneSurface([occ.addCurveLoop(lines)]))
    occ.fragment([(3, box)], [(2, r) for r in rects])
    occ.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.MeshSizeMax", hmax)
    gmsh.option.setNumber("Mesh.Algorithm3D", 10)   # HXT
    gmsh.option.setNumber("Mesh.Optimize", 1)
    if size_file:
        d = np.loadtxt(size_file, ndmin=2)
        # list data "SS": per tetrahedron the 4 x 3 coordinates (x1 x2 x3 x4 y1 .. z4), then values
        xyz = d[:, :12].reshape(-1, 4, 3).transpose(0, 2, 1).reshape(-1, 12)
        data = np.hstack([xyz, d[:, 12:16]]).ravel().tolist()
        v = gmsh.view.add("size")
        gmsh.view.addListData(v, "SS", len(d), data)
        f = gmsh.model.mesh.field.add("PostView")
        gmsh.model.mesh.field.setNumber(f, "ViewTag", v)
        gmsh.model.mesh.field.setAsBackgroundMesh(f)
    gmsh.model.mesh.generate(3)
    gmsh.model.mesh.optimize("Netgen")
    gmsh.write(out)
    n = len(gmsh.model.mesh.getElementsByType(4)[0])
    gmsh.finalize()
    print(f"gmsh_remesh: {n} tetrahedra -> {out}")


if __name__ == "__main__":
    main()

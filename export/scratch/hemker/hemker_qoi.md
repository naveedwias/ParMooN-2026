# Hemker problem, eps = 0.0001, layer-adapted polar mesh

smear_x4 = y(u = 0.1) - y(u = 0.9) on x = 4 (reference 0.0723 for eps = 1e-4); osc = max u_h - min u_h (1 for a solution in [0, 1]); * = nonlinear problem not solved

## n = 16 (4247 nodes, 8168 triangles)

| method | solver | it. | u_min | u_max | osc | smear_x4 | wall time |
|---|---|---|---|---|---|---|---|
| Galerkin | linear | - | -5.802e-01 | 1.369784 | 1.9500 | 0.1154 | 0.1 s |
| SUPG | linear | - | -1.788e-01 | 1.128972 | 1.3077 | 0.1245 | 0.2 s |
| BJK* | fixed_point | 3000 | -1.752e-03 | 1.000046 | 1.0018 | 0.1376 | 6.7 s |
| Kuzmin | fp_anderson_safe | 237 | -2.124e-34 | 1.000000 | 1.0000 | 0.1414 | 0.5 s |
| MC | fp_anderson_safe | 162 | -9.662e-13 | 1.000000 | 1.0000 | 0.1405 | 0.4 s |
| MUAS | fp_anderson_safe | 252 | -2.850e-34 | 1.000000 | 1.0000 | 0.1413 | 0.5 s |
| SMUAS | fp_anderson_safe | 503 | -1.115e-24 | 1.000000 | 1.0000 | 0.2183 | 2.5 s |
| BBK | fp_anderson_safe | 822 | -1.052e-11 | 1.000000 | 1.0000 | 0.1398 | 1.2 s |

## n = 32 (16751 nodes, 32848 triangles)

| method | solver | it. | u_min | u_max | osc | smear_x4 | wall time |
|---|---|---|---|---|---|---|---|
| Galerkin | linear | - | -3.436e-01 | 1.253427 | 1.5970 | 0.0917 | 0.4 s |
| SUPG | linear | - | -1.290e-01 | 1.090980 | 1.2200 | 0.1078 | 0.4 s |
| BJK* | fp_anderson_safe | 3000 | -5.816e-04 | 1.000032 | 1.0006 | 0.1149 | 111.0 s |
| Kuzmin | fp_anderson_safe | 292 | -2.308e-18 | 1.000000 | 1.0000 | 0.1336 | 1.8 s |
| MC | fp_anderson_safe | 256 | -8.317e-14 | 1.000000 | 1.0000 | 0.1190 | 1.6 s |
| MUAS | fp_anderson_safe | 320 | -2.605e-16 | 1.000000 | 1.0000 | 0.1325 | 2.2 s |
| SMUAS | fp_anderson_safe | 124 | -2.946e-16 | 1.000000 | 1.0000 | 0.1324 | 1.3 s |
| BBK | fp_anderson_safe | 818 | -4.290e-12 | 1.000000 | 1.0000 | 0.1162 | 4.2 s |

## n = 64 (65473 nodes, 129644 triangles)

| method | solver | it. | u_min | u_max | osc | smear_x4 | wall time |
|---|---|---|---|---|---|---|---|
| Galerkin | linear | - | -1.973e-01 | 1.141813 | 1.3391 | 0.0738 | 1.7 s |
| SUPG | linear | - | -5.516e-02 | 1.058408 | 1.1136 | 0.0836 | 2.3 s |
| BJK* | fp_anderson_safe | 3000 | -1.602e-07 | 1.000002 | 1.0000 | 0.0848 | 380.4 s |
| Kuzmin | fp_anderson_safe | 310 | -3.537e-13 | 1.000000 | 1.0000 | 0.1041 | 10.1 s |
| MC | fp_anderson_safe | 264 | -1.294e-12 | 1.000000 | 1.0000 | 0.1032 | 11.7 s |
| MUAS | fp_anderson_safe | 349 | -1.014e-13 | 1.000000 | 1.0000 | 0.1027 | 9.5 s |
| SMUAS | fp_anderson_safe | 103 | -2.222e-12 | 1.000000 | 1.0000 | 0.1147 | 4.9 s |
| BBK | fp_anderson_safe | 726 | -2.894e-11 | 1.000000 | 1.0000 | 0.0874 | 15.9 s |


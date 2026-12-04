# Time and space study (run_studies.sh)

## Study A: time error on example 20 (P1-SUPG h = 1/32, T = 1.6, eps = 1e-20)

| scheme | mode | TOL / n | steps | rejected | stage blocks | time error L2 | sum r_n |
| --- | --- | --- | --- | --- | --- | --- | --- |
| dG(1) | adaptive | 1e-06 | 3800 | 0 | 7600 | 4.086e-08 | 2.431e-03 |
| dG(1) | adaptive | 3e-06 | 2195 | 0 | 4390 | 2.123e-07 | 4.209e-03 |
| dG(1) | adaptive | 1e-05 | 1204 | 0 | 2408 | 1.293e-06 | 7.681e-03 |
| dG(1) | adaptive | 3e-05 | 697 | 0 | 1394 | 6.722e-06 | 1.329e-02 |
| dG(1) | adaptive | 0.0001 | 384 | 0 | 768 | 4.089e-05 | 2.422e-02 |
| dG(1) | adaptive | 0.0003 | 224 | 0 | 448 | 2.118e-04 | 4.175e-02 |
| dG(1) | adaptive | 0.001 | 125 | 0 | 250 | 1.264e-03 | 7.506e-02 |
| dG(1) | adaptive | 0.003 | 76 | 0 | 152 | 6.256e-03 | 1.221e-01 |
| dG(1) | adaptive | 0.01 | 47 | 0 | 94 | 3.367e-02 | 1.804e-01 |
| dG(1) | uniform | 25 | 25 | 0 | 50 | 1.686e-01 | 1.462e-01 |
| dG(1) | uniform | 50 | 50 | 0 | 100 | 1.230e-01 | 1.571e-01 |
| dG(1) | uniform | 100 | 100 | 0 | 200 | 8.146e-02 | 1.526e-01 |
| dG(1) | uniform | 200 | 200 | 0 | 400 | 3.053e-02 | 1.284e-01 |
| dG(1) | uniform | 400 | 400 | 0 | 800 | 6.139e-03 | 8.309e-02 |
| dG(1) | uniform | 800 | 800 | 0 | 1600 | 9.172e-04 | 4.506e-02 |
| dG(1) | uniform | 1600 | 1600 | 0 | 3200 | 1.197e-04 | 2.294e-02 |
| dG(2) | adaptive | 1e-06 | 436 | 0 | 1308 | 7.297e-09 | 2.208e-04 |
| dG(2) | adaptive | 3e-06 | 304 | 0 | 912 | 4.545e-08 | 4.583e-04 |
| dG(2) | adaptive | 1e-05 | 206 | 0 | 618 | 3.382e-07 | 1.020e-03 |
| dG(2) | adaptive | 3e-05 | 145 | 0 | 435 | 2.098e-06 | 2.113e-03 |
| dG(2) | adaptive | 0.0001 | 99 | 0 | 297 | 1.522e-05 | 4.640e-03 |
| dG(2) | adaptive | 0.0003 | 73 | 0 | 219 | 9.044e-05 | 9.134e-03 |
| dG(2) | adaptive | 0.001 | 55 | 0 | 165 | 5.866e-04 | 1.856e-02 |
| dG(2) | adaptive | 0.003 | 44 | 0 | 132 | 2.772e-03 | 3.376e-02 |
| dG(2) | adaptive | 0.01 | 35 | 0 | 105 | 1.287e-02 | 5.904e-02 |
| dG(2) | uniform | 25 | 25 | 0 | 75 | 1.287e-01 | 7.908e-02 |
| dG(2) | uniform | 50 | 50 | 0 | 150 | 8.557e-02 | 6.872e-02 |
| dG(2) | uniform | 100 | 100 | 0 | 300 | 1.943e-02 | 4.671e-02 |
| dG(2) | uniform | 200 | 200 | 0 | 600 | 1.949e-03 | 1.909e-02 |
| dG(2) | uniform | 400 | 400 | 0 | 1200 | 9.886e-05 | 5.648e-03 |
| dG(2) | uniform | 800 | 800 | 0 | 2400 | 3.427e-06 | 1.464e-03 |
| dG(2) | uniform | 1600 | 1600 | 0 | 4800 | 1.096e-07 | 3.688e-04 |
| cGP(2) | adaptive | 1e-06 | 461 | 0 | 922 | 2.846e-07 | 2.333e-04 |
| cGP(2) | adaptive | 3e-06 | 321 | 0 | 642 | 1.229e-06 | 4.845e-04 |
| cGP(2) | adaptive | 1e-05 | 217 | 0 | 434 | 6.092e-06 | 1.077e-03 |
| cGP(2) | adaptive | 3e-05 | 152 | 0 | 304 | 2.616e-05 | 2.235e-03 |
| cGP(2) | adaptive | 0.0001 | 104 | 0 | 208 | 1.283e-04 | 4.936e-03 |
| cGP(2) | adaptive | 0.0003 | 76 | 0 | 152 | 5.465e-04 | 9.741e-03 |
| cGP(2) | adaptive | 0.001 | 56 | 0 | 112 | 2.644e-03 | 1.985e-02 |
| cGP(2) | adaptive | 0.003 | 44 | 0 | 88 | 1.033e-02 | 3.610e-02 |
| cGP(2) | adaptive | 0.01 | 35 | 0 | 70 | 3.907e-02 | 6.299e-02 |
| cGP(2) | uniform | 25 | 25 | 0 | 50 | 2.526e-01 | 1.106e-01 |
| cGP(2) | uniform | 50 | 50 | 0 | 100 | 1.562e-01 | 9.510e-02 |
| cGP(2) | uniform | 100 | 100 | 0 | 200 | 5.934e-02 | 5.838e-02 |
| cGP(2) | uniform | 200 | 200 | 0 | 400 | 8.843e-03 | 2.264e-02 |
| cGP(2) | uniform | 400 | 400 | 0 | 800 | 7.551e-04 | 6.592e-03 |
| cGP(2) | uniform | 800 | 800 | 0 | 1600 | 5.100e-05 | 1.719e-03 |
| cGP(2) | uniform | 1600 | 1600 | 0 | 3200 | 3.252e-06 | 4.343e-04 |
| cGP(3) | adaptive | 1e-06 | 155 | 0 | 465 | 5.822e-08 | 6.090e-05 |
| cGP(3) | adaptive | 3e-06 | 120 | 0 | 360 | 2.980e-07 | 1.381e-04 |
| cGP(3) | adaptive | 1e-05 | 91 | 0 | 273 | 1.764e-06 | 3.323e-04 |
| cGP(3) | adaptive | 3e-05 | 72 | 0 | 216 | 8.808e-06 | 7.168e-04 |
| cGP(3) | adaptive | 0.0001 | 58 | 0 | 174 | 4.974e-05 | 1.632e-03 |
| cGP(3) | adaptive | 0.0003 | 48 | 0 | 144 | 2.326e-04 | 3.367e-03 |
| cGP(3) | adaptive | 0.001 | 41 | 0 | 123 | 1.189e-03 | 7.471e-03 |
| cGP(3) | adaptive | 0.003 | 36 | 0 | 108 | 4.648e-03 | 1.412e-02 |
| cGP(3) | adaptive | 0.01 | 31 | 0 | 93 | 2.298e-02 | 2.780e-02 |
| cGP(3) | uniform | 25 | 25 | 0 | 75 | 1.298e-01 | 6.035e-02 |
| cGP(3) | uniform | 50 | 50 | 0 | 150 | 8.299e-02 | 4.046e-02 |
| cGP(3) | uniform | 100 | 100 | 0 | 300 | 1.039e-02 | 1.480e-02 |
| cGP(3) | uniform | 200 | 200 | 0 | 600 | 5.166e-04 | 3.028e-03 |
| cGP(3) | uniform | 400 | 400 | 0 | 1200 | 1.130e-05 | 4.425e-04 |
| cGP(3) | uniform | 800 | 800 | 0 | 2400 | 1.927e-07 | 5.759e-05 |
| cGP(3) | uniform | 1600 | 1600 | 0 | 4800 | 3.076e-09 | 7.271e-06 |

## Study B: hump, eps = 1e-20 (layer of eps = 1e-4), cGP(2), TOLT 1e-5, T = 0.5

| run | nodes at T | steps | rejected | SUPG error | L2 error | wall [s] |
| --- | --- | --- | --- | --- | --- | --- |
| uniform, h = 1/16 | 289 | 27 | 0 | 7.808e-01 | 4.273e-02 | 1.2 |
| uniform, h = 1/32 | 1089 | 27 | 0 | 4.017e-01 | 1.775e-02 | 5.2 |
| uniform, h = 1/64 | 4225 | 27 | 0 | 1.710e-01 | 5.141e-03 | 22.3 |
| uniform, h = 1/128 | 16641 | 25 | 1 | 6.216e-02 | 1.123e-03 | 97.2 |
| uniform, h = 1/256 | 66049 | 25 | 0 | 2.187e-02 | 2.207e-04 | 459.7 |
| adaptive (John-Novo), remesh every step, TOL1 = 0.02 | 1765 | 251 | 72 | 7.078e-02 | 2.013e-03 | 117.6 |
| adaptive (John-Novo), remesh every step, TOL1 = 0.01 | 3243 | 257 | 67 | 4.396e-02 | 1.082e-03 | 166.7 |
| adaptive (John-Novo), remesh every step, TOL1 = 0.005 | 4666 | 217 | 41 | 3.067e-02 | 7.198e-04 | 214.0 |
| adaptive (John-Novo), remesh every step, TOL1 = 0.0025 | 8999 | 241 | 29 | 1.988e-02 | 3.886e-04 | 485.9 |
| adaptive (John-Novo), remesh every step, TOL1 = 0.00125 | 14723 | 212 | 16 | 1.278e-02 | 2.290e-04 | 748.1 |
| adaptive (John-Novo), remesh every 20 steps, TOL1 = 0.02 | 1933 | 110 | 11 | 6.843e-02 | 1.822e-03 | 29.0 |
| adaptive (John-Novo), remesh every 20 steps, TOL1 = 0.01 | 3758 | 119 | 10 | 4.273e-02 | 9.162e-04 | 58.0 |
| adaptive (John-Novo), remesh every 20 steps, TOL1 = 0.005 | 5833 | 131 | 13 | 2.847e-02 | 5.562e-04 | 104.4 |
| adaptive (John-Novo), remesh every 20 steps, TOL1 = 0.0025 | 10285 | 148 | 17 | 1.975e-02 | 3.300e-04 | 211.1 |
| adaptive (John-Novo), remesh every 20 steps, TOL1 = 0.00125 | 19196 | 155 | 16 | 1.223e-02 | 2.282e-04 | 361.7 |
| adaptive, remesh every step, Ritz start value, TOL1 = 0.02 | 1726 | 32 | 0 | 7.183e-02 | 2.070e-03 | 13.2 |
| adaptive, remesh every step, Ritz start value, TOL1 = 0.01 | 3272 | 31 | 1 | 4.386e-02 | 1.104e-03 | 19.1 |
| adaptive, remesh every step, Ritz start value, TOL1 = 0.005 | 4631 | 30 | 0 | 3.089e-02 | 7.164e-04 | 23.7 |
| adaptive, remesh every step, Ritz start value, TOL1 = 0.0025 | 8376 | 29 | 0 | 2.073e-02 | 3.935e-04 | 32.2 |
| adaptive, remesh every step, Ritz start value, TOL1 = 0.00125 | 14285 | 29 | 0 | 1.305e-02 | 2.271e-04 | 47.6 |


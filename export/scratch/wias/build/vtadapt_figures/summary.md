| run | status | steps | rej | dofs_T | max_dofs | L2(T) | L1(T) | far | min | max | mass % | iters | Anderson | Jac | not conv | wall s | CPU |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| anderson_B | done | 23 | 0 | 4929 | 4946 | 0.05888 | 0.01199 | 0.004 | -5.26e-11 | 0.9999 | +0.018 | 3001 | 3001 | 0 | 0 | 13 | Intel(R) Xeon(R) Processor @ 2.10GHz |
| anderson_h64 | done | 13 | 0 | 4225 | 4225 | 0.07942 | 0.02072 | 0.0124 | -7.25e-11 | 0.9963 | +0.032 | 1418 | 1418 | 0 | 0 | 4 | Intel(R) Xeon(R) Processor @ 2.10GHz |
| newton_B | done | 23 | 0 | 4929 | 4946 | 0.05888 | 0.01199 | 0.004 | -8.63e-32 | 0.9999 | +0.018 | 678 | 0 | 678 | 0 | 63 | Intel(R) Xeon(R) Processor @ 2.10GHz |
| newton_h64 | done | 13 | 0 | 4225 | 4225 | 0.07942 | 0.02072 | 0.0124 | -3.22e-09 | 0.9963 | +0.032 | 355 | 0 | 355 | 0 | 33 | Intel(R) Xeon(R) Processor @ 2.10GHz |
| supg_B | done | 22 | 1 | 3943 | 4565 | 0.06216 | 0.01436 | 0.023 | -0.0758 | 1.123 | -0.068 | 0 | 0 | 0 | 0 | 3 | Intel(R) Xeon(R) Processor @ 2.10GHz |
| supg_h64 | done | 13 | 0 | 4225 | 4225 | 0.07994 | 0.02286 | 0.0707 | -0.0907 | 1.142 | +0.001 | 0 | 0 | 0 | 0 | 1 | Intel(R) Xeon(R) Processor @ 2.10GHz |


L1, far: on a 600 x 600 grid (far: |e| at distance > 0.2 from the bodies); mass %: change of the integral of u_h from the first to the last accepted step.
newton_B - anderson_B at T: L1 1.38e-09, L2 5.49e-09, max 3.81e-07
newton_h64 - anderson_h64 at T: L1 1.97e-09, L2 6.28e-09, max 1.52e-07
| run | status | steps | rej | dofs_T | max_dofs | L2(T) | L1(T) | far | min | max | mass % | iters | Anderson | Jac | not conv | wall s | CPU |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| anderson_B | done | 108 | 0 | 5480 | 5559 | 0.08644 | 0.02348 | 0.0229 | 0 | 0.999 | -0.271 | 20159 | 20159 | 0 | 0 | 93 | Intel(R) Xeon(R) Processor @ 2.10GHz |
| newton_B | done | 108 | 0 | 5480 | 5559 | 0.08644 | 0.02348 | 0.0229 | 0 | 0.999 | -0.271 | 3136 | 0 | 3136 | 1 | 351 | Intel(R) Xeon(R) Processor @ 2.10GHz |
| supg_B | done | 99 | 1 | 3960 | 4565 | 0.09127 | 0.02934 | 0.0578 | -0.058 | 1.104 | -0.375 | 0 | 0 | 0 | 0 | 14 | Intel(R) Xeon(R) Processor @ 2.10GHz |


L1, far: on a 600 x 600 grid (far: |e| at distance > 0.2 from the bodies); mass %: change of the integral of u_h from the first to the last accepted step.
newton_B - anderson_B at T: L1 1.83e-07, L2 6.55e-07, max 1.7e-05
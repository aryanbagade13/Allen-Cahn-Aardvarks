# The Allen–Cahn equation in MATLAB

**Durham University · Computational Mathematics II · Group Aardvarks**

How accurately do forward Euler and semi-implicit Euler track a travelling wave? When does the discrete energy stop decreasing? We investigate both questions for the one-dimensional Allen–Cahn equation on $[-2,4]$ with $\varepsilon = 0.01$.

$$
u_t = \varepsilon^2 u_{xx} + u - u^3
$$

## Reproduce the results

Open the repository folder in MATLAB and run these commands in the Command Window.

```matlab
cd matlab
run_all
```

The code was tested in MATLAB R2026b and needs no input data. A successful run ends with `All checks passed.` Each run writes four PDF figures to `images/` and ten CSV files to `results/`, replacing any previous copies.

## Guide to the report

| Section | MATLAB code | Output |
| :--- | :--- | :--- |
| 1 · Finite differences | [Forward Euler](matlab/forward_euler.m) and [semi-implicit Euler](matlab/semi_implicit_euler.m) | Figure 1 · Forward Euler profiles and the maximum gap between the schemes |
| 2 · Travelling wave | `checkWave` in [run_all.m](matlab/run_all.m) | Wave speed and checks on the exact solution in the Command Window |
| 3 · Wave-front position | [allen_cahn_part3.m](matlab/allen_cahn_part3.m) | Figure 2 and Table 1 · Front position and error under grid refinement |
| 4 · Energy and stability | [allen_cahn_part4.m](matlab/allen_cahn_part4.m) | Figure 3 and Table 2 · Energy changes for different time steps and grid spacings |
| 5 · Uniform solution | [allen_cahn_part5.m](matlab/allen_cahn_part5.m) | Figure 4 and Table 3 · Time-stepping error after doubling the reaction rate |

## Results to check

**Wave position.** At $T = 10$, the exact front is at $x \approx 0.21213$. Both methods place it near $0.276$ on the original grid and near $0.2122$ on the finest grid. Compare the `xFE` and `xSI` columns in `results/task3_base.csv` with the last row of `results/task3_mesh.csv`.

**Energy dissipation.** At $\tau = 2$, forward Euler gives one energy increase and semi-implicit Euler gives none. At $\tau = 2.5$, both methods break down. The data in `results/task4_time.csv` include this last run, which is omitted from Figure 3 to keep the other curves readable.
